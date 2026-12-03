from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import xarray as xr

DATASETS = {
    "era5_single_levels": {"height": 100.0, "resolution_deg": 0.25, "representation": "height_above_model_surface",
                           "u": ("u100", "100u"), "v": ("v100", "100v")},
    "era5_land": {"height": 10.0, "resolution_deg": 0.1, "representation": "height_above_model_surface",
                  "u": ("u10", "10u"), "v": ("v10", "10v")},
    "layer_mean": {"height": None, "resolution_deg": None, "representation": "layer_mean", "u": None, "v": None},
}
UNITS = {"wind": {"m s**-1", "m/s", "m s-1", "m s^-1"}, "temperature": {"K"}, "precipitation": {"m", "mm"}, "length": {"m"},
         "geopotential": {"m**2 s**-2"}}
UNIT_OF = {"u": "wind", "v": "wind", "temperature": "temperature", "precipitation": "precipitation", "mixing_depth": "length", "orography": "geopotential"}
TIME_NAMES, LAT_NAMES, LON_NAMES = ("valid_time", "time"), ("latitude", "lat"), ("longitude", "lon")


@dataclass
class MetData:
    times: np.ndarray
    lon: np.ndarray
    lat: np.ndarray
    variables: dict
    metadata: dict = field(default_factory=dict)

    def slice(self, name, k):
        a = self.variables[name]
        s = np.asarray(a[k].values if isinstance(a, xr.DataArray) else a[k], float)
        if not np.all(np.isfinite(s)):
            raise ValueError(f"{name} has missing values at {self.times[k]} (fill or NaN); gaps are rejected")
        return s

    def series(self, name):
        a = self.variables[name]
        return np.asarray(a.values if isinstance(a, xr.DataArray) else a, float)


def check_dataset(dataset, mapping, height, representation, resolution_deg=None):
    if dataset not in DATASETS:
        raise ValueError(f"forcing.dataset must be one of {sorted(DATASETS)}, got {dataset!r}")
    d = DATASETS[dataset]
    if d["height"] is not None and height != d["height"]:
        raise ValueError(f"{dataset} winds are at {d['height']:g} m above the model surface; "
                         f"config says wind_reference_height_m={height}")
    if d["representation"] and representation != d["representation"]:
        raise ValueError(f"{dataset} wind representation is {d['representation']!r}, config says {representation!r}")
    for comp in ("u", "v"):
        if d[comp] and mapping[comp] not in d[comp]:
            raise ValueError(f"{dataset} {comp}-wind variable must be one of {d[comp]}, got {mapping[comp]!r}")
    if d["resolution_deg"] and resolution_deg is not None and not np.isclose(resolution_deg, d["resolution_deg"]):
        raise ValueError(f"{dataset} native grid is {d['resolution_deg']} deg, config says {resolution_deg}")


def _check_time_axis(times, max_gap_s):
    dt = np.diff(times).astype("timedelta64[ns]").astype(np.int64) / 1e9
    if times.size < 2:
        raise ValueError("forcing needs at least two time knots")
    if np.any(dt <= 0):
        k = int(np.argmax(dt <= 0))
        raise ValueError(f"forcing times not strictly increasing or duplicated near {times[k + 1]}")
    if dt.max() > max_gap_s:
        k = int(np.argmax(dt))
        raise ValueError(f"forcing gap of {dt[k]:g} s after {times[k]} exceeds max_gap_s={max_gap_s:g}")


def _normalize(da, time, lat, lon):
    da = da.rename({time: "time", lat: "lat", lon: "lon"}).transpose("time", "lat", "lon")
    da = da.assign_coords(lon=((da.lon + 180) % 360) - 180)
    if np.unique(da.lon).size != da.lon.size:
        raise ValueError("duplicate longitudes after normalizing to [-180, 180)")
    return da.sortby("lon").sortby("lat")


def _pick(names, available, what):
    hit = [n for n in names if n in available]
    if not hit:
        raise ValueError(f"no {what} coordinate among {names}; found {sorted(available)}")
    return hit[0]


def open_netcdf(path, mapping, dataset, max_gap_s):
    ds = xr.open_dataset(path, mask_and_scale=True, decode_times=True)
    names = set(ds.coords) | set(ds.dims)
    time, lat, lon = _pick(TIME_NAMES, names, "time"), _pick(LAT_NAMES, names, "latitude"), _pick(LON_NAMES, names, "longitude")
    variables = {}
    for key, var in mapping.items():
        if var not in ds:
            raise ValueError(f"variable {var!r} (forcing.variables.{key}) not in {path}")
        da = ds[var].squeeze(drop=True)
        units = da.attrs.get("units")
        if units not in UNITS[UNIT_OF[key]]:
            raise ValueError(f"{var} units {units!r} not accepted for {key}; expected one of {sorted(UNITS[UNIT_OF[key]])}")
        variables[key] = _normalize(da, time, lat, lon)
    ref = variables["u"]
    times = ref.time.values.astype("datetime64[ns]")
    _check_time_axis(times, max_gap_s)
    meta = {"dataset": dataset, "path": str(path), "format": "netcdf", "variables": dict(mapping),
            "units": {k: v.attrs.get("units") for k, v in variables.items()},
            "source_attrs": {k: str(v) for k, v in ds.attrs.items() if k in ("Conventions", "institution", "source", "history")}}
    return MetData(times, ref.lon.values.astype(float), ref.lat.values.astype(float), variables, meta)


def open_csv(path, mapping, columns, units, dataset, max_gap_s):
    df = pd.read_csv(path)
    need = {"time": columns["time"], "lat": columns["lat"], "lon": columns["lon"]} | {k: mapping[k] for k in mapping}
    missing = [c for c in need.values() if c not in df]
    if missing:
        raise ValueError(f"CSV {path} lacks columns {missing}")
    for key in mapping:
        if units.get(key) not in UNITS[UNIT_OF[key]]:
            raise ValueError(f"CSV units for {key} must be declared as one of {sorted(UNITS[UNIT_OF[key]])}")
    t = pd.to_datetime(df[need["time"]], utc=True).dt.tz_localize(None).values.astype("datetime64[ns]")
    lon = ((df[need["lon"]].to_numpy(float) + 180) % 360) - 180
    lat = df[need["lat"]].to_numpy(float)
    key = pd.DataFrame({"t": t, "lat": lat, "lon": lon})
    if key.duplicated().any():
        raise ValueError(f"CSV {path} has duplicate (time, lat, lon) rows; duplicates are rejected")
    ut, ulat, ulon = np.unique(t), np.unique(lat), np.unique(lon)
    if len(df) != ut.size * ulat.size * ulon.size:
        raise ValueError(f"CSV {path} is not a complete rectangular lattice: {len(df)} rows for "
                         f"{ut.size} times x {ulat.size} lats x {ulon.size} lons")
    _check_time_axis(ut, max_gap_s)
    order = np.lexsort((lon, lat, t))
    shape = (ut.size, ulat.size, ulon.size)
    variables = {k: df[c].to_numpy(float)[order].reshape(shape) for k, c in mapping.items()}
    meta = {"dataset": dataset, "path": str(path), "format": "csv", "variables": dict(mapping), "units": dict(units)}
    return MetData(ut, ulon, ulat, variables, meta)


def deaccumulate(times, acc, mode, reset_hours=(), units="m", tol=1e-7):
    acc = np.asarray(acc, float) * (1e-3 if units == "mm" else 1.0)
    if mode == "hourly_interval":
        depth = acc.copy()
        valid = np.ones(len(times), bool)
    elif mode == "since_reset":
        hours = (times.astype("datetime64[h]").astype(np.int64) % 24)
        prev_reset = np.zeros(len(times), bool)
        prev_reset[1:] = np.isin(hours[:-1], reset_hours)
        depth = np.empty_like(acc)
        depth[0] = acc[0]
        depth[1:] = np.where(prev_reset[1:, None, None], acc[1:], acc[1:] - acc[:-1])
        first_prev = (times[0] - np.timedelta64(1, "h")).astype("datetime64[h]").astype(np.int64) % 24
        valid = np.ones(len(times), bool)
        valid[0] = first_prev in reset_hours
    else:
        raise ValueError("precipitation accumulation must be 'hourly_interval' or 'since_reset'")
    if depth.min() < -tol:
        raise ValueError(f"de-accumulated precipitation {depth.min():.3e} m below -{tol:g}; check the reset convention")
    return np.maximum(depth, 0), valid
