import argparse
from dataclasses import dataclass, field
from pathlib import Path
from time import perf_counter

import numpy as np

from airquality.layer2d.config import load_config
from airquality.layer2d.engine import StabilityError, choose_dt, entrain, stability_numbers, step, tendencies, volume
from airquality.layer2d.output import open_run
from airquality.layer2d.set_grid_param import (build_grid, build_remap, load_initial_concentration, load_region,
                                               open_meteorology, prepare_contours, prepare_forcing)
from tools.layer2d.boundary import compile_boundaries
from tools.layer2d.grid import Grid
from tools.layer2d.sources import compile_sources, schedule

BUDGET_KEYS = ("boundary_advection", "boundary_diffusion", "top_exchange", "entrainment", "emissions", "boundary_injection",
               "dry_deposition", "wet_deposition", "clipped", "residual")
ASSUMPTIONS = (
    "Single well-mixed layer of depth H above local ground; C is the 0-H mean, a surface proxy.",
    "When H shrinks, detrained air is kept as a residual layer over each cell (not advected); when H grows it is re-entrained "
    "first, then air at the aloft background.",
    "Prescribed horizontal wind is a proxy for layer-mean wind; no vertical velocity is modelled.",
    "Top exchange is a diagnostic air-volume closure, not a measured vertical wind.",
    "Primary passive PM2.5 only; chemistry and secondary formation are outside this model.",
)


@dataclass
class RunResult:
    times: np.ndarray
    frames: np.ndarray
    budgets: list
    stability: list
    substeps: list
    dt_range: tuple
    totals: dict = field(default_factory=dict)
    assumptions: tuple = ASSUMPTIONS


def output_times(t_end, interval):
    if not (t_end > 0 and interval > 0):
        raise ValueError("t_end [s] and output_interval [s] must be positive")
    n = int(np.floor(t_end / interval + 1e-9))
    t = interval * np.arange(n + 1)
    return t if np.isclose(t[-1], t_end) else np.append(t, t_end)


def integrate(grid, c0, forcing, boundaries, sources, t_end, dt, output_interval, mode="adaptive", safety=0.9,
              closure="top_exchange", div_tol=1e-9, on_frame=None, keep_frames=True):
    if not 0 < safety <= 1:
        raise ValueError("stability safety must be in (0, 1]")
    if not dt > 0:
        raise ValueError("requested time_step_s must be positive")
    c = np.array(np.broadcast_to(np.asarray(c0, float), grid.shape))
    if np.any(c < 0) or not np.all(np.isfinite(c)):
        raise ValueError("initial concentration must be finite and >= 0 ug/m^3")
    times = output_times(t_end, output_interval)
    frames, budgets, stability, substeps = [c.copy()] if keep_frames else None, [], [], []
    if on_frame:
        on_frame(0, 0.0, c, {"substeps": 0, "engine_s": 0.0})
    t, dts = 0.0, []
    reservoir = (np.zeros(grid.shape), np.zeros(grid.shape))
    for idx, t_out in enumerate(times[1:], 1):
        t0 = perf_counter()
        acc = dict.fromkeys(BUDGET_KEYS, 0.0) | {"mass_start": float((c * volume(grid, forcing.mixing_depth_at(t)))[grid.active].sum())}
        worst = dict.fromkeys(("adv", "dif", "exhaust", "combined"), 0.0) | {"cell": None}
        n, lo, hi = 0, np.inf, 0.0
        while t < t_out:
            cap = min(t_out, forcing.next_discontinuity(t), sources.next_discontinuity(t) if sources else np.inf)
            frame = forcing.frame_at(t).validate(grid)
            tend = tendencies(grid, c, frame, boundaries, sources, t, closure, div_tol)
            h = choose_dt(grid, tend, dt, cap - t, safety, mode, t)
            for k, v in stability_numbers(grid, tend, h).items():
                if v.max() > worst[k]:
                    worst[k] = float(v.max())
                    if k == "combined":
                        worst["cell"] = [int(x) for x in np.unravel_index(np.argmax(v), v.shape)]
            c, b = step(grid, c, frame, boundaries, sources, t, h, closure, div_tol, tend)
            t = cap if np.isclose(t + h, cap, rtol=0, atol=1e-9 * max(1.0, cap)) else t + h
            c, b["entrainment"], reservoir = entrain(grid, c, frame.H, forcing.mixing_depth_at(t), frame.c_aloft, reservoir)
            for k in BUDGET_KEYS:
                acc[k] += b[k]
            dts.append(h)
            lo, hi, n = min(lo, h), max(hi, h), n + 1
        acc["mass_end"] = float((c * volume(grid, forcing.mixing_depth_at(t)))[grid.active].sum())
        acc["residual_layer_mass"] = float(reservoir[0][grid.active].sum() * grid.area)
        if keep_frames:
            frames.append(c.copy())
        budgets.append(acc)
        stability.append(worst)
        substeps.append(n)
        if on_frame:
            on_frame(idx, float(t_out), c, {"substeps": n, "dt_min_s": lo, "dt_max_s": hi, "stability": worst,
                                            "budget_ug": acc, "engine_s": perf_counter() - t0})
    totals = {k: sum(b[k] for b in budgets) for k in BUDGET_KEYS}
    totals |= {"mass_initial": budgets[0]["mass_start"], "mass_final": budgets[-1]["mass_end"],
               "residual_layer_final": budgets[-1]["residual_layer_mass"]}
    return RunResult(times, np.array(frames) if keep_frames else None, budgets, stability, substeps, (min(dts), max(dts)), totals)


@dataclass
class Setup:
    cfg: dict
    region: object
    grid: Grid
    met: object
    forcing: object
    boundaries: object
    sources: object
    c0: np.ndarray
    contours: dict | None
    metadata: dict
    timings: dict
    warnings: list


def _vector(v):
    return np.load(v) if isinstance(v, Path) else v


def boundary_spec(bc):
    return {side: {k: _vector(v) for k, v in cfg.items()} for side, cfg in bc.items()}


def population_weights(grid, min_density):
    w = np.where(grid.population >= min_density, grid.population, 0.0) * grid.active
    if w.sum() <= 0:
        raise ValueError(f"no cells with population density >= {min_density:g} people/km^2")
    return w / w.sum()


def source_specs(sources, duration, grid):
    specs = []
    for s in sources:
        try:
            fn, breaks = schedule(s["rate"], duration)
        except ValueError as e:
            raise ValueError(f"source {s['id']!r}: {e}") from None
        spec = {"id": s["id"], "kind": s["kind"], "rate": fn, "breaks": breaks}
        spec |= {k: s[k] for k in ("lon", "lat", "side") if k in s} | ({"span": tuple(s["span"])} if "span" in s else {})
        if s["kind"] == "area" and s["distribution"] == "population":
            spec["weights"] = population_weights(grid, s["min_population_density"])
        specs.append(spec)
    return specs


def initialize(cfg):
    timings, warnings = {}, []
    cache = cfg["run"]["output_root"] / "cache"
    t0 = perf_counter()
    region = load_region(cfg["region"]["geojson"], cfg["region"]["property"], cfg["region"]["value"], cfg["region"]["crs"])
    grid, gmeta = build_grid(region, cfg["grid"], cfg["region"]["buffer_m"], cache)
    timings["grid_and_terrain_s"] = perf_counter() - t0
    t0 = perf_counter()
    met = open_meteorology(cfg["forcing"])
    timings["meteorology_io_s"] = perf_counter() - t0
    t0 = perf_counter()
    remap = build_remap(grid, met, cache)
    timings["remap_s"] = perf_counter() - t0
    forcing = prepare_forcing(cfg, grid, met, remap)
    boundaries = compile_boundaries(grid, boundary_spec(cfg["boundary"]))
    sources = compile_sources(grid, source_specs(cfg["sources"], cfg["run"]["duration_s"], grid))
    c0 = load_initial_concentration(cfg["concentration"], grid)
    if "dem" in gmeta and gmeta["dem"]["missing_fraction"] > 0:
        warnings.append(f"DEM missing over {gmeta['dem']['missing_fraction']:.1%} of cells (outside DEM coverage); terrain diagnostics omit them")
    spacing_km = max(met.metadata["input_spacing_deg"]) * 111.0
    if spacing_km * 1000 > 5 * grid.h:
        warnings.append(f"forcing spacing ~{spacing_km:.0f} km is >5x the {grid.h:g} m grid; winds cannot resolve terrain below that scale")
    if cfg["forcing"]["terrain"]["enabled"]:
        warnings.append("winds steered by terrain: ERA5 wind adjusted to conserve mass below the lid (ERA5 orography + blh); "
                        "flow is scaled down where terrain rises above the lid")
    if grid.slope is not None and np.nanmax(grid.slope) > 0.3:
        warnings.append(f"max slope {np.nanmax(grid.slope):.2f} m/m; single-layer winds are a weak description over steep terrain")
    meta = {"grid": {"crs": grid.crs, "x0": grid.x0, "y0": grid.y0, "h": grid.h, "nx": grid.nx, "ny": grid.ny,
                     "mixing_depth_m": grid.mixing_depth, "mixing_depth": mixing_depth_label(cfg["forcing"], grid), "roi_cells": int(grid.roi.sum()), "active_cells": int(grid.active.sum())},
            "region": {"name": region.name, "lonlat_bounds": [float(b) for b in region.lonlat_bounds]},
            "terrain": gmeta, "forcing": met.metadata}
    return Setup(cfg, region, grid, met, forcing, boundaries, sources, c0, prepare_contours(grid), meta, timings, warnings)


def mixing_depth_label(fc, grid):
    if "mixing_depth" not in fc["variables"]:
        return f"fixed {grid.mixing_depth:g} m"
    return f"ERA5 {fc['variables']['mixing_depth']} clipped to [{fc['mixing_depth']['min_m']:g}, {fc['mixing_depth']['max_m']:g}] m"


def memory_estimate(s):
    n = s.grid.nx * s.grid.ny
    faces = s.grid.ny * (s.grid.nx + 1) + (s.grid.ny + 1) * s.grid.nx
    frames = len(output_times(s.cfg["run"]["duration_s"], s.cfg["run"]["output_interval_s"]))
    parts = {"state_and_work": 24 * n * 8 + 12 * faces * 8, "saved_frames": frames * n * 8,
             "forcing_knot_cache": 8 * (4 * faces + n) * 8, "met_slice": len(s.met.variables) * s.met.lon.size * s.met.lat.size * 8}
    return parts | {"total_bytes": sum(parts.values())}


def preflight(s):
    run = s.cfg["run"]
    T = run["duration_s"]
    lo, hi = s.forcing.coverage()
    if lo > 0 or hi < T:
        raise ValueError(f"forcing covers {lo:g}..{hi:g} s from start but the run needs 0..{T:g} s "
                         f"({run['start_utc']}Z to {run['end_utc']}Z)")
    knots = np.unique(np.concatenate([[0.0], s.forcing.wind.t[(s.forcing.wind.t > 0) & (s.forcing.wind.t < T)], [np.nextafter(T, 0)]]))
    worst = (np.inf, None)
    for t in knots:
        fr = s.forcing.frame_at(t).validate(s.grid)
        tend = tendencies(s.grid, s.c0, fr, s.boundaries, s.sources, t, run["closure"], run["divergence_tolerance_per_s"])
        r = tend.rate.max()
        allowed = run["stability_safety"] / r if r > 0 else np.inf
        if allowed < worst[0]:
            worst = (allowed, float(t))
    if run["mode"] == "strict" and run["time_step_s"] > worst[0]:
        raise StabilityError(f"preflight: requested dt={run['time_step_s']:g} s exceeds allowed dt={worst[0]:.6g} s "
                             f"at forcing knot t={worst[1]:g} s (strict mode)")
    mem = memory_estimate(s)
    if mem["total_bytes"] > run["max_ram_gb"] * 1e9:
        raise MemoryError(f"estimated memory {mem['total_bytes'] / 1e9:.2f} GB exceeds run.max_ram_gb={run['max_ram_gb']:g}")
    g = s.grid
    return {"coverage_s": [float(lo), float(hi)], "knots_checked": int(knots.size), "min_allowed_dt_s": float(worst[0]),
            "min_allowed_dt_at_s": worst[1], "memory": mem, "cells": g.nx * g.ny, "active_cells": int(g.active.sum()),
            "roi_cells": int(g.roi.sum()), "solid_cells": int((~g.active).sum()), "sources": [x.id for x in s.sources.items],
            "units": {"C": "ug/m^3", "wind": "m/s", "K": "m^2/s", "emission": "ug/s", "time": "s since start_utc"},
            "warnings": s.warnings}


def format_preflight(s, pre):
    lines = [f"run {s.cfg['run']['label']}: {s.cfg['run']['start_utc']}Z -> {s.cfg['run']['end_utc']}Z ({s.cfg['run']['mode']})",
             f"grid {s.grid.nx} x {s.grid.ny} @ {s.grid.h:g} m, H = {s.metadata['grid']['mixing_depth']}, {s.grid.crs}",
             f"cells: active {pre['active_cells']}, ROI {pre['roi_cells']} (reporting only, not walled), solid {pre['solid_cells']}",
             f"forcing: {s.met.metadata['dataset']} {s.met.metadata['path']}",
             f"  wind {s.met.metadata['wind_reference_height_m']} m, {s.met.metadata['wind_representation']}, "
             f"native {s.met.metadata['native_resolution_deg']} deg, time interpolation {s.met.metadata['time_interpolation']}",
             f"  coverage {pre['coverage_s'][0]:g}..{pre['coverage_s'][1]:g} s; {pre['knots_checked']} knots checked",
             f"stability: min allowed dt {pre['min_allowed_dt_s']:.4g} s at t={pre['min_allowed_dt_at_s']:g} s; requested {s.cfg['run']['time_step_s']:g} s",
             f"memory estimate {pre['memory']['total_bytes'] / 1e6:.1f} MB",
             f"setup timings: " + ", ".join(f"{k}={v:.2f}" for k, v in s.timings.items()),
             "assumptions:", *(f"  - {a}" for a in ASSUMPTIONS), "warnings:", *(f"  - {w}" for w in pre["warnings"] or ["none"])]
    return "\n".join(lines) + "\n"


def snapshot(s, t, c):
    fr = s.forcing.frame_at(t, "left" if t > 0 else "right")
    u, v = fr.u, fr.v
    wu, wv = 0.5 * (u[:, :-1] + u[:, 1:]), 0.5 * (v[:-1] + v[1:])
    data = {"C": c, "u_face": u, "v_face": v, "wind_u": wu, "wind_v": wv, "speed": np.hypot(wu, wv),
            "K": np.broadcast_to(fr.K, s.grid.shape), "H": np.broadcast_to(fr.H, s.grid.shape)}
    if fr.temperature is not None:
        data["temperature"] = fr.temperature
    if fr.precipitation_rate is not None:
        data["precipitation"] = fr.precipitation_rate * 3.6e6
    return data


def frame_diagnostics(s, t, c):
    _, _, rates = s.sources.rates_at(t)
    src = {x.id: {"rate_ug_s": rates[x.id], "local_C_ug_m3": float(c[x.cells].mean()) if x.cells else float(c[s.grid.active].mean())}
           for x in s.sources.items}
    inflow = {side: float(np.mean(d["inflow"])) for side, d in s.boundaries.face_data_at(t).items() if d["inflow"] is not None}
    return {"sources": src, "boundary_inflow_C_ug_m3": inflow}


def run_manifest(s, pre):
    sources = []
    xc, yc = s.grid.x_centers, s.grid.y_centers
    for x in s.sources.items:
        j, i = (x.cells[0], x.cells[1]) if x.cells else ([], [])
        sources.append({"id": x.id, "kind": x.kind, "x": [float(xc[k]) for k in i], "y": [float(yc[k]) for k in j]})
    return {"label": s.cfg["run"]["label"], "config": s.cfg["_raw"], "config_path": s.cfg["_path"],
            "normalized_config": {k: v for k, v in s.cfg.items() if not k.startswith("_")}, "metadata": s.metadata,
            "preflight": pre, "assumptions": ASSUMPTIONS, "region_wkt": s.region.geometry.wkt, "sources": sources,
            "grid": s.metadata["grid"], "simulation_date": s.cfg["run"]["start_utc"].strftime("%Y-%m-%d"),
            "modeled_utc": [f"{s.cfg['run']['start_utc']:%Y-%m-%dT%H:%M:%S}Z", f"{s.cfg['run']['end_utc']:%Y-%m-%dT%H:%M:%S}Z"],
            "viewer": s.cfg.get("viewer", {}), "report": s.cfg.get("report", {}), "forest_population": s.cfg["Forest-Population"]}


def run(config_path, report=True):
    cfg = load_config(config_path)
    s = initialize(cfg)
    pre = preflight(s)
    r = cfg["run"]
    out_dir = r["output_root"] / "runs" / r["label"]
    reports = r["output_root"] / "reports" / r["label"]
    reports.mkdir(parents=True, exist_ok=True)
    (reports / "preflight.txt").write_text(format_preflight(s, pre))
    times = output_times(r["duration_s"], r["output_interval_s"])
    probe = snapshot(s, 0.0, s.c0)
    fields = [f for f in ("C", "wind_u", "wind_v", "speed", "K", "H", "temperature", "precipitation") if f in probe]
    lon, lat = s.grid.lonlat
    static = {k: v for k, v in {"dem": s.grid.dem, "forest": s.grid.forest, "population": s.grid.population, "roi": s.grid.roi, "solid": s.grid.solid,
                                "lon": lon, "lat": lat}.items() if v is not None}
    writer = open_run(out_dir, s.grid, times, r["start_utc"], r["batch_frames"], r["storage_dtype"], fields, static, run_manifest(s, pre))

    def on_frame(k, t, c, diag):
        writer.write_frame(k, snapshot(s, t, c), diag | frame_diagnostics(s, t, c))

    t0 = perf_counter()
    try:
        result = integrate(s.grid, s.c0, s.forcing, s.boundaries, s.sources, r["duration_s"], r["time_step_s"], r["output_interval_s"],
                           r["mode"], r["stability_safety"], r["closure"], r["divergence_tolerance_per_s"], on_frame, keep_frames=False)
    except Exception as e:
        writer.fail(e)
        raise
    s.timings["engine_and_write_s"] = perf_counter() - t0
    s.timings["engine_s"] = s.timings["engine_and_write_s"] - writer.write_s
    manifest = writer.finalize({"timings": s.timings, "totals_ug": result.totals, "dt_range_s": result.dt_range,
                                "substeps_total": sum(result.substeps)})
    if report:
        from airquality.layer2d.report import build_report
        build_report(out_dir)
    return s, pre, result, out_dir, manifest


def main(argv=None):
    p = argparse.ArgumentParser(description="Run the layer-2D PM2.5 model from a TOML config.")
    p.add_argument("config")
    p.add_argument("--no-report", action="store_true")
    a = p.parse_args(argv)
    s, pre, r, out_dir, _ = run(a.config, report=not a.no_report)
    print(format_preflight(s, pre), end="")
    print(f"run folder: {out_dir}")
    print(f"frames={len(r.times)} substeps={sum(r.substeps)} dt=[{r.dt_range[0]:.1f}, {r.dt_range[1]:.1f}] s "
          f"max_combined={max(x['combined'] for x in r.stability):.3f}")
    print("budget [ug]: " + ", ".join(f"{k}={v:.4e}" for k, v in r.totals.items()))


if __name__ == "__main__":
    main()
