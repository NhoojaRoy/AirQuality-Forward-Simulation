import argparse
import tomllib
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np


class ConfigError(ValueError):
    pass


def F(kind, required=False, units="", default=None, choices=None, exists=True):
    return {"kind": kind, "required": required, "units": units, "default": default, "choices": choices, "exists": exists}


SIDE = {
    "advection": F("choice", True, choices=("open", "closed", "periodic")),
    "inflow": F("num_or_path", units="ug/m^3"),
    "diffusion": F("choice", choices=("zero_gradient", "dirichlet", "flux", "none", "periodic")),
    "value": F("num_or_path", units="ug/m^3 (dirichlet) or ug/m^2/s outward (flux)"),
}
SCHEMA = {
    "run": {
        "label": F("str", True),
        "output_root": F("path", True, exists=False),
        "start_utc": F("datetime", True, "UTC ISO-8601"),
        "end_utc": F("datetime", units="UTC ISO-8601"),
        "nsteps": F("int", units="requested steps"),
        "time_step_s": F("float", True, "s"),
        "output_interval_s": F("float", True, "s"),
        "mode": F("choice", default="adaptive", choices=("strict", "adaptive")),
        "stability_safety": F("float", default=0.9),
        "batch_frames": F("int", default=5, units="frames"),
        "storage_dtype": F("choice", default="float32", choices=("float32", "float64")),
        "closure": F("choice", default="top_exchange", choices=("top_exchange", "divergence_free")),
        "divergence_tolerance_per_s": F("float", default=1e-9, units="1/s"),
        "max_ram_gb": F("float", default=4.0, units="GB"),
    },
    "region": {
        "geojson": F("path", True),
        "property": F("str", True),
        "value": F("str", True),
        "crs": F("str", True),
        "buffer_m": F("float", default=0.0, units="m"),
    },
    "grid": {
        "cell_size_m": F("float", units="m"),
        "nx": F("int"),
        "ny": F("int"),
        "mixing_depth_m": F("float", True, "m"),
        "dem": F("path"),
        "dem_nodata": F("float", units="m"),
        "dem_vertical_datum": F("str"),
        "forest": F("path"),
        "forest_mode": F("choice", default="fraction", choices=("fraction", "categorical")),
        "forest_classes": F("ints"),
        "population": F("path", units="people/km^2 raster"),
        "obstacle": F("path"),
        "obstacle_experiment": F("bool", default=False),
    },
    "forcing": {
        "dataset": F("choice", True, choices=("era5_single_levels", "era5_land", "layer_mean")),
        "path": F("path", True),
        "format": F("choice", True, choices=("netcdf", "csv")),
        "wind_reference_height_m": F("float", units="m above model surface"),
        "wind_representation": F("choice", True, choices=("height_above_model_surface", "layer_mean")),
        "native_resolution_deg": F("float", units="deg"),
        "time_interpolation": F("choice", default="linear", choices=("linear", "pchip")),
        "max_gap_s": F("float", default=3600.0, units="s"),
        "coverage": F("choice", default="error", choices=("error",)),
        "variables": {"u": F("str", True), "v": F("str", True), "temperature": F("str"), "precipitation": F("str"),
                      "mixing_depth": F("str"), "orography": F("str")},
        "terrain": {"enabled": F("bool", default=False), "min_depth_m": F("float", default=10.0, units="m")},
        "mixing_depth": {"min_m": F("float", default=50.0, units="m"), "max_m": F("float", default=3000.0, units="m")},
        "csv": {"time_column": F("str", True), "lat_column": F("str", True), "lon_column": F("str", True),
                "time_zone": F("choice", True, choices=("UTC",)), "units": F("table")},
        "precipitation": {"accumulation": F("choice", True, choices=("hourly_interval", "since_reset")),
                          "reset_hours_utc": F("ints", default=[]), "units": F("choice", True, choices=("m", "mm"))},
        "K": {"value": F("float", units="m^2/s"), "file": F("path"), "policy": F("choice", default="linear", choices=("linear", "previous"))},
    },
    "concentration": {
        "species": F("choice", True, choices=("PM2.5",)),
        "units": F("choice", True, choices=("ug/m3",)),
        "initial": F("num_or_path", True, "ug/m^3"),
        "aloft": F("num_or_path", units="ug/m^3"),
    },
    "boundary": {s: SIDE for s in ("west", "east", "south", "north")},
    "removal": {
        "dry_velocity_m_per_s": F("float", True, "m/s"),
        "dry_velocity_forest_m_per_s": F("float", units="m/s"),
        "wet_law": F("choice", True, choices=("none", "constant", "power_law")),
        "kwet_per_s": F("float", units="1/s"),
        "a_per_s": F("float", units="1/s at 1 mm/h"),
        "b": F("float"),
    },
    "viewer": {
        "plot_mask": F("choice", default="roi", choices=("roi", "none")),
        "color_limits": F("floats", units="ug/m^3"),
        "arrow_stride": F("int", default=4, units="cells"),
        "arrow_length": F("float", default=0.04, units="fraction of pane width for the run's fastest wind"),
        "arrow_width": F("float", default=0.0025, units="fraction of pane width"),
        "fps": F("float", default=10.0, units="frames/s"),
    },
    "Forest-Population": {
        "toggle_forest": F("bool", default=True),
        "toggle_population": F("bool", default=True),
        "box_population_impact": F("bool", default=True),
        "concentration_threshold_ug_m3": F("float", default=50.0, units="ug/m^3"),
        "min_population_density": F("float", default=100.0, units="people/km^2"),
        "zone_size_km": F("float", default=5.0, units="km"),
    },
    "report": {
        "histogram_bins": F("int", default=40),
        "observations": F("path"),
        "evaluation_windows": F("strs", default=[]),
    },
}
SOURCE = {
    "id": F("str", True),
    "kind": F("choice", True, choices=("point", "area", "boundary")),
    "lon": F("float", units="deg E"),
    "lat": F("float", units="deg N"),
    "side": F("choice", choices=("west", "east", "south", "north")),
    "span": F("ints", units="face indices [start, stop)"),
    "units": F("choice", True, choices=("ug/s", "ug/m2/s")),
    "rate": F("rate", True, "ug/s or ug/m^2/s"),
    "distribution": F("choice", default="uniform", choices=("uniform", "population")),
    "min_population_density": F("float", default=0.0, units="people/km^2"),
}
REQUIRED_SECTIONS = ("run", "region", "grid", "forcing", "concentration", "boundary", "removal")


def _err(where, msg):
    raise ConfigError(f"{where}: {msg}")


def _value(where, spec, v, base):
    kind, units = spec["kind"], f" [{spec['units']}]" if spec["units"] else ""
    num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)
    if kind == "str":
        return v if isinstance(v, str) else _err(where, f"expected string, got {v!r}")
    if kind == "float":
        if not num(v) or not np.isfinite(v):
            _err(where, f"expected finite number{units}, got {v!r}")
        return float(v)
    if kind == "int":
        return v if isinstance(v, int) and not isinstance(v, bool) else _err(where, f"expected integer{units}, got {v!r}")
    if kind == "bool":
        return v if isinstance(v, bool) else _err(where, f"expected true/false, got {v!r}")
    if kind == "choice":
        return v if v in spec["choices"] else _err(where, f"expected one of {spec['choices']}, got {v!r}")
    if kind == "floats":
        if not isinstance(v, list) or not all(num(x) for x in v):
            _err(where, f"expected list of numbers{units}")
        return [float(x) for x in v]
    if kind in ("ints", "strs"):
        t = int if kind == "ints" else str
        return v if isinstance(v, list) and all(type(x) is t for x in v) else _err(where, f"expected list of {t.__name__}{units}")
    if kind == "table":
        return dict(v) if isinstance(v, dict) else _err(where, "expected a table")
    if kind == "path":
        if not isinstance(v, str):
            _err(where, f"expected path string, got {v!r}")
        p = (base / v).resolve()
        if spec["exists"] and not p.exists():
            _err(where, f"file not found: {p}")
        return p
    if kind == "datetime":
        if not isinstance(v, str) or not (v.endswith("Z") or v.endswith("+00:00")):
            _err(where, f"expected UTC ISO-8601 string ending in Z, got {v!r}")
        return datetime.fromisoformat(v.replace("Z", "+00:00")).astimezone(timezone.utc).replace(tzinfo=None)
    if kind == "num_or_path":
        if num(v):
            if v < 0 and "flux" not in spec["units"]:
                _err(where, f"must be >= 0{units}")
            return float(v)
        return _value(where, F("path"), v, base)
    if kind == "rate":
        if num(v):
            return float(v) if v >= 0 else _err(where, f"must be >= 0{units}")
        if isinstance(v, str):
            return v
        if isinstance(v, dict) and set(v) <= {"table", "interpolation"} and "table" in v:
            interp = v.get("interpolation", "previous")
            if interp not in ("previous", "linear"):
                _err(where, "table interpolation must be 'previous' or 'linear'")
            return {"table": _value(where, F("path"), v["table"], base), "interpolation": interp}
        _err(where, f"expected number, expression string or {{table=..., interpolation=...}}{units}")
    raise AssertionError(kind)


def _section(where, schema, data, base):
    if not isinstance(data, dict):
        _err(where, "expected a table")
    unknown = sorted(set(data) - set(schema))
    if unknown:
        _err(where, f"unknown keys {unknown}; allowed {sorted(schema)}")
    out = {}
    for key, spec in schema.items():
        w = f"{where}.{key}"
        if "kind" not in spec:
            if key in data:
                out[key] = _section(w, spec, data[key], base)
            continue
        if key in data:
            out[key] = _value(w, spec, data[key], base)
        elif spec["required"]:
            _err(w, f"missing required key{' [' + spec['units'] + ']' if spec['units'] else ''}")
        elif spec["default"] is not None:
            out[key] = spec["default"]
    return out


def validate_config(raw, base=Path(".")):
    unknown = sorted(set(raw) - set(SCHEMA) - {"sources"})
    if unknown:
        raise ConfigError(f"unknown sections {unknown}")
    for s in REQUIRED_SECTIONS:
        if s not in raw:
            raise ConfigError(f"missing required section [{s}]")
    cfg = {s: _section(s, SCHEMA[s], raw.get(s, {}), base) for s in SCHEMA}
    run, grid, forcing = cfg["run"], cfg["grid"], cfg["forcing"]
    if ("end_utc" in run) == ("nsteps" in run):
        raise ConfigError("run: give exactly one of end_utc or nsteps")
    if "nsteps" in run:
        run["end_utc"] = run["start_utc"] + timedelta(seconds=run["nsteps"] * run["time_step_s"])
    run["duration_s"] = (run["end_utc"] - run["start_utc"]).total_seconds()
    for key in ("time_step_s", "output_interval_s", "duration_s"):
        if run[key] <= 0:
            raise ConfigError(f"run.{key} must be > 0 s")
    if not 0 < run["stability_safety"] <= 1:
        raise ConfigError("run.stability_safety must be in (0, 1]")
    if run["batch_frames"] < 1:
        raise ConfigError("run.batch_frames must be >= 1")
    if not grid["mixing_depth_m"] > 0:
        raise ConfigError("grid.mixing_depth_m must be > 0 m")
    if ("nx" in grid) != ("ny" in grid):
        raise ConfigError("grid: give both nx and ny, or neither")
    if "cell_size_m" not in grid and "nx" not in grid:
        raise ConfigError("grid: give cell_size_m [m], nx/ny, or both")
    if "obstacle" in grid and not grid["obstacle_experiment"]:
        raise ConfigError("grid.obstacle requires obstacle_experiment = true (declared obstacle experiment only)")
    if grid.get("forest_mode") == "categorical" and "forest" in grid and not grid.get("forest_classes"):
        raise ConfigError("grid.forest_classes is required for categorical land cover")
    forcing.setdefault("mixing_depth", _section("forcing.mixing_depth", SCHEMA["forcing"]["mixing_depth"], {}, base))
    if "mixing_depth" in forcing["variables"] and not 0 < forcing["mixing_depth"]["min_m"] < forcing["mixing_depth"]["max_m"]:
        raise ConfigError("forcing.mixing_depth: need 0 < min_m < max_m [m]")
    forcing.setdefault("terrain", _section("forcing.terrain", SCHEMA["forcing"]["terrain"], {}, base))
    if forcing["terrain"]["enabled"] and ("dem" not in grid or not {"mixing_depth", "orography"} <= set(forcing["variables"])):
        raise ConfigError("forcing.terrain.enabled needs grid.dem and forcing.variables mixing_depth (blh) and orography (z)")
    if "dry_velocity_forest_m_per_s" in cfg["removal"] and ("forest" not in grid or cfg["removal"]["dry_velocity_forest_m_per_s"] < 0):
        raise ConfigError("removal.dry_velocity_forest_m_per_s must be >= 0 m/s and needs grid.forest")
    if forcing["format"] == "csv" and "csv" not in forcing:
        raise ConfigError("forcing.csv table is required for CSV input")
    if ("precipitation" in forcing["variables"]) != ("precipitation" in forcing):
        raise ConfigError("forcing: precipitation variable and [forcing.precipitation] metadata must be given together")
    K = forcing.get("K", {})
    if ("value" in K) == ("file" in K):
        raise ConfigError("forcing.K: give exactly one of value [m^2/s] or file")
    if K.get("value", 0) < 0:
        raise ConfigError("forcing.K.value must be >= 0 m^2/s")
    if forcing["dataset"] in ("era5_single_levels", "era5_land") and "wind_reference_height_m" not in forcing:
        raise ConfigError("forcing.wind_reference_height_m is required [m above model surface]")
    if cfg["run"]["closure"] == "top_exchange" and "aloft" not in cfg["concentration"]:
        raise ConfigError("concentration.aloft [ug/m^3] is required for the top_exchange closure (explicit 0 is allowed)")
    rem = cfg["removal"]
    need = {"none": (), "constant": ("kwet_per_s",), "power_law": ("a_per_s", "b")}[rem["wet_law"]]
    extra = {"kwet_per_s", "a_per_s", "b"} & set(rem) - set(need)
    if any(k not in rem for k in need) or extra:
        raise ConfigError(f"removal: wet_law={rem['wet_law']!r} needs exactly {list(need)}")
    if rem["wet_law"] == "power_law" and "precipitation" not in forcing["variables"]:
        raise ConfigError("removal.wet_law='power_law' needs a precipitation forcing variable")
    if rem["dry_velocity_m_per_s"] < 0 or any(rem.get(k, 0) < 0 for k in need):
        raise ConfigError("removal coefficients must be >= 0 (use 0 to disable)")
    sources = raw.get("sources", [])
    if not isinstance(sources, list):
        raise ConfigError("sources must be an array of tables [[sources]]")
    cfg["sources"] = []
    for n, s in enumerate(sources):
        src = _section(f"sources[{n}]", SOURCE, s, base)
        weighted = src["kind"] == "area" and src["distribution"] == "population"
        if weighted and "population" not in grid:
            raise ConfigError(f"sources[{n}] ({src['id']}): distribution = 'population' needs grid.population")
        want = {"point": ({"lon", "lat"}, "ug/s"), "area": (set(), "ug/s" if weighted else "ug/m2/s"), "boundary": ({"side"}, "ug/s")}[src["kind"]]
        if not want[0] <= set(src) or src["units"] != want[1]:
            raise ConfigError(f"sources[{n}] ({src['id']}): kind {src['kind']!r} needs keys {sorted(want[0])} and units {want[1]!r}")
        cfg["sources"].append(src)
    if len({s["id"] for s in cfg["sources"]}) != len(cfg["sources"]):
        raise ConfigError("source ids must be unique")
    return cfg


def load_config(path):
    path = Path(path).resolve()
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    cfg = validate_config(raw, path.parent)
    cfg["_path"], cfg["_raw"] = path, raw
    return cfg


def main(argv=None):
    p = argparse.ArgumentParser(description="Validate a layer-2D PM2.5 run configuration.")
    p.add_argument("config")
    a = p.parse_args(argv)
    try:
        cfg = load_config(a.config)
    except ConfigError as e:
        raise SystemExit(f"invalid: {e}")
    print(f"valid: {cfg['run']['label']} {cfg['run']['start_utc']}Z -> {cfg['run']['end_utc']}Z, {len(cfg['sources'])} sources")


if __name__ == "__main__":
    main()
