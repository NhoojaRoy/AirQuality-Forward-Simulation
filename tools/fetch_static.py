import argparse
import tempfile
import urllib.request
from math import floor
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.merge import merge
from rasterio.transform import from_origin
from rasterio.windows import from_bounds
from rasterio.warp import Resampling, reproject

from tools.cds_pull import run_needs

WORLDCOVER = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{tile}_Map.tif"
WORLDPOP = "https://data.worldpop.org/GIS/Population/Global_2000_2020_1km/2020/{iso}/{iso_l}_ppp_2020_1km_Aggregated.tif"
COUNTRIES = ("NPL", "IND")
LANDCOVER_RES_DEG = 0.001
DISTRICTS = Path(__file__).resolve().parents[1] / "data" / "boundaries" / "npl_adm2.geojson"
OVERVIEW = 2


def _tiles(area):
    n, w, s, e = area
    lats = range(floor(s / 3) * 3, floor((n - 1e-9) / 3) * 3 + 1, 3)
    lons = range(floor(w / 3) * 3, floor((e - 1e-9) / 3) * 3 + 1, 3)
    return [f"N{la:02d}E{lo:03d}" for la in lats for lo in lons]


def _write(path, data, transform, nodata, **tags):
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", height=data.shape[0], width=data.shape[1], count=1, dtype=data.dtype,
                       crs="EPSG:4326", transform=transform, nodata=nodata, compress="deflate") as dst:
        dst.write(data, 1)
        dst.update_tags(**tags)
    return path


def landcover(area, out):
    n, w, s, e = area
    transform = from_origin(w, n, LANDCOVER_RES_DEG, LANDCOVER_RES_DEG)
    dst = np.zeros((round((n - s) / LANDCOVER_RES_DEG), round((e - w) / LANDCOVER_RES_DEG)), np.uint8)
    for tile in _tiles(area):
        with rasterio.open("/vsicurl/" + WORLDCOVER.format(tile=tile), overview_level=OVERVIEW) as src:
            part = np.zeros_like(dst)
            reproject(rasterio.band(src, 1), part, src_nodata=0, dst_transform=transform, dst_crs="EPSG:4326", dst_nodata=0,
                      resampling=Resampling.mode)
        dst = np.where(dst == 0, part, dst)
    return _write(out, dst, transform, 0, source="ESA WorldCover 10m 2021 v200", classes="10 tree cover, 20 shrub, 30 grass, "
                  "40 cropland, 50 built-up, 60 bare, 70 snow/ice, 80 water, 90 herbaceous wetland, 95 mangrove, 100 moss/lichen")


def _district_ids(districts, shape, transform):
    return rasterize([(geom, k + 1) for k, geom in enumerate(districts.geometry)], out_shape=shape, transform=transform, fill=0)


def census_factors(npl_path, census_csv):
    districts = gpd.read_file(DISTRICTS).to_crs(4326)
    census = pd.read_csv(census_csv).set_index("boundary_name")["population_2021"]
    names = districts.shapeName
    with rasterio.open(npl_path) as src:
        counts, transform = src.read(1), src.transform
    counts = np.where(counts < 0, 0.0, counts)
    ids = _district_ids(districts, counts.shape, transform)
    totals = np.bincount(ids.ravel(), weights=counts.ravel(), minlength=len(districts) + 1)
    factors = {}
    for k, name in enumerate(names):
        if (names == name).sum() == 1 and name in census.index and totals[k + 1] > 0:
            factors[k + 1] = (name, float(census[name] / totals[k + 1]), float(totals[k + 1]), int(census[name]))
    return districts, factors


def population(area, out, census_csv=None):
    n, w, s, e = area
    with tempfile.TemporaryDirectory(dir=out.parent.parent) as tmp:
        paths = [urllib.request.urlretrieve(WORLDPOP.format(iso=iso, iso_l=iso.lower()), Path(tmp) / f"{iso}.tif")[0] for iso in COUNTRIES]
        sources = [rasterio.open(p) for p in paths]
        try:
            counts, transform = merge(sources, bounds=(w, s, e, n), nodata=-99999.0, method="max")
        finally:
            for src in sources:
                src.close()
        districts, factors = census_factors(paths[0], census_csv) if census_csv else (None, {})
    counts = np.where(counts[0] < 0, 0.0, counts[0])
    used = {}
    if factors:
        ids = _district_ids(districts, counts.shape, transform)
        for k in np.unique(ids[ids > 0]):
            if k in factors:
                counts[ids == k] *= factors[k][1]
                used[factors[k][0]] = factors[k][1:]
    lat = transform.f + transform.e * (np.arange(counts.shape[0]) + 0.5)
    km2 = abs(transform.a * transform.e) * 111.32 * 110.574 * np.cos(np.radians(lat))[:, None]
    note = f"; Nepal districts scaled to census 2021 ({Path(census_csv).name})" if used else ""
    _write(out, (counts / km2).astype(np.float32), transform, -1.0, source=f"WorldPop 2020 1km UN-unadjusted (NPL+IND){note}",
           units="people/km^2")
    return out, used


def dem(area, src, out):
    n, w, s, e = area
    with rasterio.open(src) as r:
        win = from_bounds(w, s, e, n, r.transform)
        data = r.read(1, window=win, boundless=True, fill_value=r.nodata or 0)
        transform, nodata = r.window_transform(win), r.nodata
    return _write(out, data, transform, nodata, source=f"clipped from {Path(src).name}")


def main(argv=None):
    p = argparse.ArgumentParser(description="Clip ESA WorldCover land cover and WorldPop population density to a run's area.")
    p.add_argument("config", help="run TOML; the area is derived from its region and buffer")
    p.add_argument("--dem", help="also clip this local DEM to the area, written to data/dem/<label>_dem.tif")
    p.add_argument("--census", help="CSV (boundary_name, population_2021) to scale each Nepal district's WorldPop total to")
    a = p.parse_args(argv)
    area, _, _, label = run_needs(a.config)
    root = Path(__file__).resolve().parents[1] / "data"
    if a.dem:
        path = dem(area, a.dem, root / "dem" / f"{label}_dem.tif")
        print(f"wrote DEM: {path} ({path.stat().st_size / 1e3:.0f} kB)")
    path = landcover(area, root / "landcover" / f"worldcover2021_{label}.tif")
    print(f"wrote land cover: {path} ({path.stat().st_size / 1e3:.0f} kB), area N/W/S/E {list(area)}")
    path, used = population(area, root / "population" / f"worldpop2020_density_{label}.tif", a.census)
    print(f"wrote population: {path} ({path.stat().st_size / 1e3:.0f} kB)")
    for name, (factor, worldpop, census) in sorted(used.items()):
        print(f"  {name:18s} WorldPop {worldpop:>11,.0f} -> census {census:>10,}  (x{factor:.2f})")


if __name__ == "__main__":
    main()
