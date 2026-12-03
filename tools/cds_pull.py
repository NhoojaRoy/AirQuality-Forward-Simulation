import argparse
import os
import shutil
import tempfile
import tomllib
import zipfile
from datetime import datetime, timedelta, timezone
from math import ceil, cos, floor, radians
from pathlib import Path

import cdsapi
import geopandas as gpd
import pandas as pd
import xarray as xr

DATASET = "reanalysis-era5-single-levels"
VARIABLES = {"u100": "100m_u_component_of_wind", "v100": "100m_v_component_of_wind",
             "t2m": "2m_temperature", "tp": "total_precipitation"}
EXTRA = {"u10": "10m_u_component_of_wind", "v10": "10m_v_component_of_wind", "i10fg": "instantaneous_10m_wind_gust",
         "d2m": "2m_dewpoint_temperature", "skt": "skin_temperature", "sp": "surface_pressure", "msl": "mean_sea_level_pressure",
         "blh": "boundary_layer_height", "tcc": "total_cloud_cover", "ssrd": "surface_solar_radiation_downwards",
         "z": "geopotential"}
ALL = VARIABLES | EXTRA
RESOLUTION = 0.25
MARGIN = timedelta(hours=1)


def _utc(text):
    return datetime.fromisoformat(text.replace("Z", "+00:00")).astimezone(timezone.utc).replace(tzinfo=None)


def run_needs(config_path):
    path = Path(config_path).resolve()
    cfg = tomllib.loads(path.read_text())
    reg, run = cfg["region"], cfg["run"]
    gdf = gpd.read_file(path.parent / reg["geojson"])
    geom = gdf[gdf[reg["property"]].astype(str) == reg["value"]].to_crs(4326)
    if geom.empty:
        raise ValueError(f"{reg['property']} == {reg['value']!r} not found in {reg['geojson']}")
    w, s, e, n = geom.total_bounds
    buffer = reg.get("buffer_m", 0.0)
    dlat = buffer / 110_540 + RESOLUTION
    dlon = buffer / (111_320 * cos(radians((s + n) / 2))) + RESOLUTION
    area = (ceil((n + dlat) / RESOLUTION) * RESOLUTION, floor((w - dlon) / RESOLUTION) * RESOLUTION,
            floor((s - dlat) / RESOLUTION) * RESOLUTION, ceil((e + dlon) / RESOLUTION) * RESOLUTION)
    start = _utc(run["start_utc"])
    end = _utc(run["end_utc"]) if "end_utc" in run else start + timedelta(seconds=run["nsteps"] * run["time_step_s"])
    return area, start - MARGIN, end + MARGIN, run["label"]


def _month_requests(start, end):
    hours = pd.date_range(pd.Timestamp(start).floor("h"), pd.Timestamp(end).ceil("h"), freq="h")
    for (y, m), g in pd.Series(hours, index=hours).groupby([hours.year, hours.month]):
        yield y, m, sorted({f"{d:02d}" for d in g.index.day})


def _open_download(path, workdir):
    if not zipfile.is_zipfile(path):
        return xr.open_dataset(path).load()
    with zipfile.ZipFile(path) as z:
        z.extractall(workdir)
        parts = [xr.open_dataset(workdir / n).load() for n in z.namelist() if n.endswith(".nc")]
    return xr.merge(parts, compat="override", join="exact")


def pull(out, area, start, end, variables=tuple(VARIABLES), auth=None):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="cds_", dir=out.parent))
    url, key = auth or credentials()
    client = cdsapi.Client(url=url, key=key, quiet=True, progress=False)
    try:
        months = []
        for k, (y, m, days) in enumerate(_month_requests(start, end)):
            raw = work / f"raw_{k}"
            request = {"product_type": ["reanalysis"], "variable": [ALL[v] for v in variables],
                       "year": [str(y)], "month": [f"{m:02d}"], "day": days, "time": [f"{h:02d}:00" for h in range(24)],
                       "area": list(area), "data_format": "netcdf", "download_format": "unarchived"}
            client.retrieve(DATASET, request, str(raw))
            unpack = work / f"unpack_{k}"
            unpack.mkdir()
            months.append(_open_download(raw, unpack))
        ds = xr.concat(months, "valid_time") if len(months) > 1 else months[0]
        ds = ds.sortby("valid_time").sel(valid_time=slice(pd.Timestamp(start).floor("h"), pd.Timestamp(end).ceil("h")))
        ds = ds.drop_vars([c for c in ("expver", "number") if c in ds.coords])
        missing = [v for v in variables if v not in ds]
        if missing:
            raise ValueError(f"CDS response lacks {missing}; got {sorted(ds.data_vars)}")
        ds.attrs |= {"cds_dataset": DATASET, "cds_area_NWSE": list(area), "pulled_utc": f"{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ}"}
        ds.to_netcdf(out)
    finally:
        shutil.rmtree(work)
    return out, ds


KEY_FILE = Path(__file__).resolve().parents[1] / "cds_key" / ".cdsapirc"


def credentials():
    if os.environ.get("CDSAPI_URL") and os.environ.get("CDSAPI_KEY"):
        return os.environ["CDSAPI_URL"], os.environ["CDSAPI_KEY"]
    for rc in (KEY_FILE, Path.home() / ".cdsapirc"):
        if rc.exists():
            fields = dict(line.split(":", 1) for line in rc.read_text().splitlines() if ":" in line)
            fields = {k.strip(): v.strip() for k, v in fields.items()}
            if fields.get("url") and fields.get("key"):
                return fields["url"], fields["key"]
    raise SystemExit(f"No CDS credentials. Create {KEY_FILE} containing\n"
                     "  url: https://cds.climate.copernicus.eu/api\n  key: <your-key>\n"
                     "or export CDSAPI_URL and CDSAPI_KEY.")


def main(argv=None):
    p = argparse.ArgumentParser(description="Pull the ERA5 single-level fields a layer-2D run needs (100 m wind, 2 m temperature, "
                                            "total precipitation). Credentials: CDSAPI_URL/CDSAPI_KEY or ~/.cdsapirc.")
    p.add_argument("config", help="run TOML; area and time span are derived from it")
    p.add_argument("--out", help="output NetCDF (default data/era5/era5_<label>_<start>_<end>.nc)")
    p.add_argument("--all", action="store_true", help=f"also pull {', '.join(EXTRA)}")
    a = p.parse_args(argv)
    auth = credentials()
    area, start, end, label = run_needs(a.config)
    root = Path(__file__).resolve().parents[1]
    out = Path(a.out) if a.out else root / "data/era5" / f"era5_{label}_{start:%Y%m%dT%H}_{end:%Y%m%dT%H}.nc"
    path, ds = pull(out, area, start, end, tuple(ALL if a.all else VARIABLES), auth=auth)
    print(f"wrote {path} ({path.stat().st_size / 1e3:.0f} kB): {ds.sizes['valid_time']} hours "
          f"{str(ds.valid_time.values[0])[:16]} -> {str(ds.valid_time.values[-1])[:16]} UTC, "
          f"{ds.sizes['latitude']} x {ds.sizes['longitude']} points, area N/W/S/E {list(area)}, variables {sorted(ds.data_vars)}")
    print(f'set in the run config: [forcing] path = "{path}"')


if __name__ == "__main__":
    main()
