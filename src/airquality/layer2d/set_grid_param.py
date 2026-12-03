import dataclasses
from dataclasses import dataclass
from math import ceil

import geopandas as gpd
import numpy as np
import rasterio
from matplotlib.ticker import MaxNLocator
from pyproj import CRS
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject

from airquality.layer2d.terrain_wind import TerrainAdjuster
from tools.layer2d.cache import cached, file_identity, grid_identity
from tools.layer2d.forcing import KProvider, MeteoForcing, ModelForcing, wet_law
from tools.layer2d.grid import Grid
from tools.layer2d.meteo import DATASETS, check_dataset, deaccumulate, open_csv, open_netcdf
from tools.layer2d.remap import build_face_remap, remap_from_arrays, remap_to_arrays


@dataclass(frozen=True)
class Region:
    geometry: object
    crs: str
    lonlat_bounds: tuple
    name: str


def _north_up(grid):
    return from_origin(grid.x0, grid.y0 + grid.ny * grid.h, grid.h, grid.h)


def _rasterize(grid, geoms):
    return np.flipud(rasterize(geoms, out_shape=grid.shape, transform=_north_up(grid), fill=0, default_value=1)).astype(bool)


def load_region(path, prop, value, crs):
    gdf = gpd.read_file(path)
    if gdf.crs is None:
        raise ValueError(f"{path} has no CRS")
    if prop not in gdf.columns:
        raise ValueError(f"property {prop!r} not in {path}; available {sorted(c for c in gdf.columns if c != 'geometry')}")
    sel = gdf[gdf[prop].astype(str) == value]
    if len(sel) != 1:
        raise ValueError(f"{len(sel)} features have {prop} == {value!r} in {path}; exactly one is required")
    geom = sel.geometry.iloc[0]
    if geom.geom_type not in ("Polygon", "MultiPolygon") or not geom.is_valid or geom.is_empty:
        raise ValueError(f"feature {value!r} must be a valid, non-empty Polygon or MultiPolygon, got {geom.geom_type}")
    target = CRS.from_user_input(crs)
    if not target.is_projected or target.axis_info[0].unit_name not in ("metre", "meter"):
        raise ValueError(f"region.crs {crs} must be a projected CRS in metres")
    lon0, lat0, lon1, lat1 = sel.to_crs(4326).total_bounds
    zone = target.utm_zone
    if zone:
        cm = -183 + 6 * int(zone[:-1])
        if lon0 < cm - 6 or lon1 > cm + 6 or (zone[-1] == "N") != (lat0 >= 0):
            raise ValueError(f"footprint lon {lon0:.2f}..{lon1:.2f}, lat {lat0:.2f}..{lat1:.2f} is outside UTM zone {zone}")
    return Region(sel.to_crs(target).geometry.iloc[0], target.to_string(), (lon0, lat0, lon1, lat1), value)


def build_grid(region, grid_cfg, buffer_m, cache_dir=None):
    xmin, ymin, xmax, ymax = region.geometry.bounds
    h = grid_cfg.get("cell_size_m")
    if h is None:
        h = max((xmax - xmin + 2 * buffer_m) / grid_cfg["nx"], (ymax - ymin + 2 * buffer_m) / grid_cfg["ny"]) * (1 + 1e-12)
    g = Grid.from_extent(xmin, ymin, xmax, ymax, h, grid_cfg["mixing_depth_m"], buffer_m,
                         grid_cfg.get("nx"), grid_cfg.get("ny"), crs=region.crs)
    fields = {"roi": _rasterize(g, [region.geometry])}
    meta = {}
    if "dem" in grid_cfg:
        fields["dem"], meta["dem"] = align_terrain(g, grid_cfg["dem"], grid_cfg.get("dem_nodata"), grid_cfg.get("dem_vertical_datum"), cache_dir)
    if "forest" in grid_cfg:
        fields["forest"], meta["forest"] = align_land_cover(g, grid_cfg["forest"], grid_cfg["forest_mode"], grid_cfg.get("forest_classes"), cache_dir)
    if "population" in grid_cfg:
        fields["population"], meta["population"] = align_density(g, grid_cfg["population"], cache_dir)
    if "obstacle" in grid_cfg:
        obs = gpd.read_file(grid_cfg["obstacle"]).to_crs(region.crs)
        fields["solid"] = _rasterize(g, list(obs.geometry))
        meta["obstacle"] = {"path": str(grid_cfg["obstacle"]), "solid_cells": int(fields["solid"].sum())}
    return dataclasses.replace(g, **fields), meta


def _source_res_m(src):
    if src.crs.is_geographic:
        lat = np.deg2rad((src.bounds.top + src.bounds.bottom) / 2)
        return min(src.res[0] * 111320 * np.cos(lat), src.res[1] * 110540)
    return min(src.res)


def _warp(grid, path, resampling, nodata, shape=None, transform=None):
    dst = np.full(shape or grid.shape, np.nan)
    with rasterio.open(path) as src:
        reproject(rasterio.band(src, 1), dst, src_nodata=nodata if nodata is not None else src.nodata,
                  dst_transform=transform or _north_up(grid), dst_crs=grid.crs, dst_nodata=np.nan, resampling=resampling)
    return np.flipud(dst)


def align_terrain(grid, path, nodata=None, datum=None, cache_dir=None):
    with rasterio.open(path) as src:
        res, file_vcrs = _source_res_m(src), getattr(src.crs, "vertical_crs", None) if src.crs else None
    if datum and file_vcrs is not None and datum not in str(file_vcrs):
        raise ValueError(f"DEM vertical CRS {file_vcrs} conflicts with configured datum {datum!r}")
    method = "average" if grid.h > res else "bilinear"
    key = {"src": file_identity(path), "grid": grid_identity(grid), "method": method, "nodata": nodata}
    out = cached(cache_dir, "dem", key, lambda: {"dem": _warp(grid, path, getattr(Resampling, method), nodata)})
    dem = out["dem"]
    return dem, {"path": str(path), "resampling": method, "source_resolution_m": round(res, 1),
                 "vertical_datum": datum or "unspecified", "missing_fraction": float(np.isnan(dem).mean())}


def align_land_cover(grid, path, mode, classes=None, cache_dir=None):
    with rasterio.open(path) as src:
        res = _source_res_m(src)
    key = {"src": file_identity(path), "grid": grid_identity(grid), "mode": mode, "classes": classes}

    def compute():
        if mode == "fraction":
            return {"f": _warp(grid, path, Resampling.average if grid.h > res else Resampling.bilinear, None)}
        k = max(1, ceil(grid.h / res))
        fine = _warp(grid, path, Resampling.nearest, None, (grid.ny * k, grid.nx * k),
                        from_origin(grid.x0, grid.y0 + grid.ny * grid.h, grid.h / k, grid.h / k))
        member = np.where(np.isnan(fine), np.nan, np.isin(fine, classes))
        return {"f": np.nanmean(member.reshape(grid.ny, k, grid.nx, k), axis=(1, 3))}

    f = cached(cache_dir, "forest", key, compute)["f"]
    if np.nanmin(f) < 0 or np.nanmax(f) > 1:
        raise ValueError("forest fraction outside [0, 1]; check forest_mode and units")
    return f, {"path": str(path), "mode": mode, "classes": classes, "missing_fraction": float(np.isnan(f).mean())}


def align_density(grid, path, cache_dir=None):
    key = {"src": file_identity(path), "grid": grid_identity(grid), "method": "average"}
    d = cached(cache_dir, "population", key, lambda: {"d": _warp(grid, path, Resampling.average, None)})["d"]
    return np.nan_to_num(d, nan=0.0), {"path": str(path), "units": "people/km^2", "resampling": "average",
                                       "total_people": float(np.nansum(d) * grid.area / 1e6)}


def open_meteorology(fc):
    mapping = dict(fc["variables"])
    check_dataset(fc["dataset"], mapping, fc.get("wind_reference_height_m"), fc["wind_representation"], fc.get("native_resolution_deg"))
    if fc["format"] == "netcdf":
        met = open_netcdf(fc["path"], mapping, fc["dataset"], fc["max_gap_s"])
    else:
        c = fc["csv"]
        met = open_csv(fc["path"], mapping, {"time": c["time_column"], "lat": c["lat_column"], "lon": c["lon_column"]},
                       c.get("units", {}), fc["dataset"], fc["max_gap_s"])
    native = DATASETS[fc["dataset"]]["resolution_deg"] or fc.get("native_resolution_deg")
    met.metadata |= {"wind_reference_height_m": fc.get("wind_reference_height_m"), "wind_representation": fc["wind_representation"],
                     "native_resolution_deg": native, "input_spacing_deg": [float(np.diff(met.lon).mean()), float(np.diff(met.lat).mean())],
                     "time_interpolation": fc["time_interpolation"], "coverage_utc": [str(met.times[0]), str(met.times[-1])]}
    return met


def build_remap(grid, met, cache_dir=None):
    key = {"grid": grid_identity(grid), "lon": [met.lon[0], met.lon[-1], met.lon.size], "lat": [met.lat[0], met.lat[-1], met.lat.size],
           "method": "bilinear+rotation", "source": met.metadata.get("path")}
    return remap_from_arrays(cached(cache_dir, "remap", key, lambda: remap_to_arrays(build_face_remap(grid, met.lon, met.lat))))


def _field(value, grid, what, units):
    if isinstance(value, float):
        return value
    a = np.load(value)
    grid.check_shapes(**{what: a})
    if not np.all(np.isfinite(a)) or np.any(a < 0):
        raise ValueError(f"{what} from {value} must be finite and >= 0 {units}")
    return a


def load_k(kc, grid):
    if "value" in kc:
        return KProvider(kc["value"])
    path = kc["file"]
    if path.suffix == ".npy":
        return KProvider(_field(path, grid, "K", "m^2/s"))
    with np.load(path) as z:
        t, fields = z["t_s"].astype(float), z["K"].astype(float)
    if fields.shape[1:] != grid.shape or fields.shape[0] != t.size:
        raise ValueError(f"timed K {path} has shape {fields.shape}, expected ({t.size}, {grid.ny}, {grid.nx})")
    return KProvider(times=t, fields=fields, policy=kc["policy"])


def prepare_forcing(cfg, grid, met, remap):
    fc, rem = cfg["forcing"], cfg["removal"]
    start = np.datetime64(cfg["run"]["start_utc"], "ns")
    precip = None
    if "precipitation" in met.variables:
        pc = fc["precipitation"]
        depth, valid = deaccumulate(met.times, met.series("precipitation"), pc["accumulation"], tuple(pc["reset_hours_utc"]), pc["units"])
        dt = np.diff(met.times).astype("timedelta64[ns]").astype(np.int64) / 1e9
        precip = (depth, valid, np.concatenate([[dt[0]], dt]))
    limits = (fc["mixing_depth"]["min_m"], fc["mixing_depth"]["max_m"]) if "mixing_depth" in met.variables else None
    adjust = TerrainAdjuster(grid, limits, fc["terrain"]["min_depth_m"]) if fc["terrain"]["enabled"] else None
    wind = MeteoForcing(met, remap, start, fc["time_interpolation"], precip, adjust=adjust)
    aloft = _field(cfg["concentration"]["aloft"], grid, "aloft", "ug/m^3") if "aloft" in cfg["concentration"] else None
    vd = rem["dry_velocity_m_per_s"]
    if "dry_velocity_forest_m_per_s" in rem:
        f = np.nan_to_num(grid.forest, nan=0.0)
        vd = vd * (1 - f) + rem["dry_velocity_forest_m_per_s"] * f
    return ModelForcing(wind, load_k(fc["K"], grid), aloft, vd, wet_law(rem["wet_law"], rem), grid.mixing_depth, limits)


def load_initial_concentration(cc, grid):
    return np.broadcast_to(_field(cc["initial"], grid, "initial", "ug/m^3"), grid.shape).astype(float)


def prepare_contours(grid, n=8):
    if grid.dem is None or np.all(np.isnan(grid.dem)):
        return None
    levels = MaxNLocator(n).tick_values(np.nanmin(grid.dem), np.nanmax(grid.dem))
    return {"x": grid.x_centers, "y": grid.y_centers, "z": grid.dem, "levels": levels}
