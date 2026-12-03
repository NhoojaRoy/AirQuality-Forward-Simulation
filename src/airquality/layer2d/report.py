import argparse
import json
from pathlib import Path
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Transformer

from airquality.layer2d.output import read_run
from tools.layer2d.style import apply_style

VARIABLES = {"C": ("PM$_{2.5}$", "µg/m$^3$"), "speed": ("Wind speed", "m/s"), "wind_u": ("Wind, grid-x component", "m/s"),
             "wind_v": ("Wind, grid-y component", "m/s"), "K": ("Eddy diffusivity K", "m$^2$/s"), "temperature": ("Temperature", "K"),
             "precipitation": ("Precipitation rate", "mm/h"), "dem": ("Elevation", "m"), "forest": ("Forest fraction", "1"),
             "H": ("Mixing depth H", "m"), "population": ("Population density", "people/km$^2$")}
FRACTIONS = (0.0, 0.25, 0.5, 0.75, 1.0)


def select_histogram_times(times, fractions=FRACTIONS):
    times = np.asarray(times, float)
    span, seen, out = times[-1] - times[0], {}, []
    for n, f in enumerate(fractions):
        target = times[0] + f * span
        k = int(np.argmin(np.abs(times - target)))
        out.append({"fraction": f, "target_s": float(target), "index": k, "actual_s": float(times[k]),
                    "offset_s": float(times[k] - target), "repeat_of": seen.get(k)})
        seen.setdefault(k, n)
    return out


def _paths(run_dir, manifest):
    root = Path(run_dir).resolve().parents[1]
    return root / "images" / manifest["simulation_date"], root / "reports" / manifest["label"]


def render_histograms(reader, out_dir, bins=40, mask="roi"):
    apply_style()
    out_dir.mkdir(parents=True, exist_ok=True)
    sel = select_histogram_times(reader.times[: reader.n])
    roi = reader.static("roi").astype(bool) if mask == "roi" and reader.static("roi") is not None else None
    info = {}
    for var, (label, units) in VARIABLES.items():
        static = var in reader.manifest["static_fields"]
        if var not in reader.fields and not static:
            continue
        panels = [reader.static(var) if static else reader.read_frame(s["index"])[var] for s in sel]
        vals = [np.asarray(p, float)[roi] if roi is not None else np.asarray(p, float).ravel() for p in panels]
        finite = np.concatenate([v[np.isfinite(v)] for v in vals])
        lo, hi = (finite.min(), finite.max()) if finite.size else (0.0, 1.0)
        edges = np.histogram_bin_edges(finite, bins, range=(lo - 0.5, hi + 0.5) if hi == lo else (lo, hi))
        unchanged = static or all(np.array_equal(vals[0], v, equal_nan=True) for v in vals[1:])
        fig, axes = plt.subplots(1, 5, figsize=(18, 3.6), sharey=True)
        for ax, s, v in zip(axes, sel, vals):
            ax.hist(v[np.isfinite(v)], edges)
            note = f"target {s['fraction']:.0%}" + (f", offset {s['offset_s']:+.0f} s" if s["offset_s"] else "")
            note += f"\nrepeat of panel {s['repeat_of'] + 1}" if s["repeat_of"] is not None else ""
            ax.set_title(f"{reader.times_utc[s['index']]}\n{note}", fontsize=9)
            ax.set_xlabel(units)
            missing = int((~np.isfinite(v)).sum())
            ax.text(0.98, 0.95, f"missing {missing}/{v.size}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
        axes[0].set_ylabel("cells")
        tag = " — static field" if static else (" — unchanged across panels" if unchanged else "")
        fig.suptitle(f"{label} [{units}], {'ROI cells' if roi is not None else 'all cells'}{tag}", fontsize=11)
        fig.tight_layout()
        path = out_dir / f"{reader.manifest['label']}_hist_{var}.png"
        fig.savefig(path, dpi=110)
        plt.close(fig)
        info[var] = {"path": str(path), "static": static, "unchanged": unchanged, "bin_edges": [float(edges[0]), float(edges[-1]), len(edges) - 1]}
    return {"selection": sel, "variables": info}


def compare_observations(reader, obs_path, background):
    obs = pd.read_csv(obs_path, parse_dates=["time_utc"])
    need = {"station_id", "lon", "lat", "time_utc", "pm25"}
    if not need <= set(obs.columns):
        raise ValueError(f"observations need columns {sorted(need)}")
    m = reader.manifest
    x, y = Transformer.from_crs("EPSG:4326", m["grid"]["crs"], always_xy=True).transform(obs.lon.to_numpy(), obs.lat.to_numpy())
    i = np.floor((x - m["grid"]["x0"]) / m["grid"]["h"]).astype(int)
    j = np.floor((y - m["grid"]["y0"]) / m["grid"]["h"]).astype(int)
    inside = (i >= 0) & (i < m["grid"]["nx"]) & (j >= 0) & (j < m["grid"]["ny"])
    frame_t = pd.to_datetime([t.rstrip("Z") for t in reader.times_utc[: reader.n]])
    k = frame_t.get_indexer(obs.time_utc.dt.tz_localize(None), method="nearest", tolerance=pd.Timedelta(minutes=30))
    ok = inside & (k >= 0)
    obs = obs[ok].assign(model=[float(reader.read_frame(kk)["C"][jj, ii]) for kk, jj, ii in zip(k[ok], j[ok], i[ok])])
    obs = obs.sort_values(["station_id", "time_utc"])
    obs["persistence"] = obs.groupby("station_id").pm25.shift(1)
    obs["background"] = background
    metrics = {}
    for name in ("model", "persistence", "background"):
        d = obs.dropna(subset=[name])
        e = d[name] - d.pm25
        metrics[name] = {"n": int(len(d)), "mae": float(e.abs().mean()), "rmse": float(np.sqrt((e**2).mean())), "bias": float(e.mean())}
    return {"observations": str(obs_path), "matched": int(ok.sum()), "unmatched": int((~ok).sum()), "metrics": metrics,
            "note": "Numerical results only; no acceptance thresholds were defined, so this is not a validation."}


def _batches(diags, size):
    engine = [d.get("engine_s", 0.0) for d in diags[1:]]
    sums = [sum(engine[i:i + size]) for i in range(0, len(engine), size)]
    return {"definition": f"{size} saved frames of integration", "samples": len(sums), "mean_runtime": float(np.mean(sums)) if sums else 0.0}


def write_summary(reader, out_dir, render_s=None, histograms=None, observations=None):
    out_dir.mkdir(parents=True, exist_ok=True)
    m, diags = reader.manifest, reader.diagnostics
    pre, t = m.get("preflight", {}), m.get("timings", {})
    stab = [(d["stability"]["combined"], d["stability"]["adv"], d["stability"]["dif"], d["stability"]["cell"], d["t_s"])
            for d in diags if "stability" in d]
    worst = max(stab, default=(0, 0, 0, None, None))
    xc, yc = reader.static("x_centers"), reader.static("y_centers")
    loc = None
    if worst[3]:
        jj, ii = worst[3]
        lon, lat = reader.static("lon")[jj, ii], reader.static("lat")[jj, ii]
        loc = {"cell": [jj, ii], "x_m": float(xc[ii]), "y_m": float(yc[jj]), "lon": float(lon), "lat": float(lat), "t_s": worst[4]}
    totals = m.get("totals_ug", {})
    metrics = {
        "label": m["label"], "status": m["status"], "simulation_date": m["simulation_date"], "modeled_utc": m["modeled_utc"],
        "grid": m["grid"], "frames": reader.n, "timings_s": {f"{k.removesuffix('_s')}_runtime": v for k, v in (t | {"write_s": m.get("write_s"), "render_s": render_s}).items()},
        "batch_engine": _batches(diags, m["batch_frames"]), "memory_estimate_bytes": pre.get("memory", {}).get("total_bytes"),
        "forcing": m["metadata"]["forcing"], "dt_range_s": m.get("dt_range_s"), "substeps_total": m.get("substeps_total"),
        "stability_max": {"combined": worst[0], "advective": max((s[1] for s in stab), default=0), "diffusive": max((s[2] for s in stab), default=0),
                          "combined_location": loc},
        "budget_ug": totals, "warnings": pre.get("warnings", []), "assumptions": m.get("assumptions", []),
        "histograms": histograms, "observations": observations,
    }
    (out_dir / "metrics.json").write_text(json.dumps(metrics, indent=1, default=str))
    g = m["grid"]
    lines = [
        f"Layer-2D PM2.5 diagnostics — {m['label']} ({m['status']})",
        f"simulation date {m['simulation_date']}; modeled UTC {m['modeled_utc'][0]} -> {m['modeled_utc'][1]}; {reader.n} saved frames",
        f"grid {g['nx']} x {g['ny']} @ {g['h']:g} m, H = {g.get('mixing_depth', f"{g['mixing_depth_m']:g} m")}, {g['crs']}; active {g['active_cells']}, ROI {g['roi_cells']}",
        "",
        "timing [s]",
        f"  setup: grid+terrain I/O {t.get('grid_and_terrain_s', 0):.3f}, meteorology I/O {t.get('meteorology_io_s', 0):.3f}, remap {t.get('remap_s', 0):.3f}",
        f"  engine total {t.get('engine_s', 0):.3f}; mean batch engine {metrics['batch_engine']['mean_runtime']:.3f} "
        f"({metrics['batch_engine']['definition']}, n={metrics['batch_engine']['samples']})",
        f"  write {m.get('write_s', 0):.3f}; render {render_s if render_s is not None else float('nan'):.3f}",
        f"memory estimate {(metrics['memory_estimate_bytes'] or 0) / 1e6:.1f} MB",
        "",
        f"forcing: {m['metadata']['forcing']['dataset']} {m['metadata']['forcing']['path']}",
        f"  wind {m['metadata']['forcing']['wind_reference_height_m']} m, {m['metadata']['forcing']['wind_representation']}, "
        f"native {m['metadata']['forcing']['native_resolution_deg']} deg, {m['metadata']['forcing']['time_interpolation']} in time",
        f"timestep range {m.get('dt_range_s')} s; substeps {m.get('substeps_total')}",
        f"stability max: combined {worst[0]:.3f} at {loc}; advective {metrics['stability_max']['advective']:.3f}; "
        f"diffusive {metrics['stability_max']['diffusive']:.3f}",
        "",
        "PM budget [ug] (positive = into domain; deposition = loss)",
        *(f"  {k:20s} {v: .6e}" for k, v in totals.items()),
        "",
        "histogram snapshots (nearest saved frame to 0/25/50/75/100% of duration)",
        *(f"  {s['fraction']:>4.0%}: frame {s['index']} at {reader.times_utc[s['index']]} (offset {s['offset_s']:+.0f} s)"
          + (f", repeat of panel {s['repeat_of'] + 1}" if s["repeat_of"] is not None else "") for s in (histograms or {}).get("selection", [])),
        "",
        "warnings / limitations",
        *(f"  - {w}" for w in metrics["warnings"] + metrics["assumptions"]),
    ]
    if observations:
        lines += ["", f"observations: {observations['matched']} matched, {observations['unmatched']} unmatched — {observations['note']}",
                  *(f"  {k:12s} n={v['n']} MAE={v['mae']:.2f} RMSE={v['rmse']:.2f} bias={v['bias']:+.2f}" for k, v in observations["metrics"].items())]
    (out_dir / "diagnostics_summary.txt").write_text("\n".join(lines) + "\n")
    return metrics


def build_report(run_dir):
    reader = read_run(run_dir)
    images, reports = _paths(run_dir, reader.manifest)
    cfg = reader.manifest.get("report", {})
    t0 = perf_counter()
    hist = render_histograms(reader, images, cfg.get("histogram_bins", 40), reader.manifest.get("viewer", {}).get("plot_mask", "roi"))
    render_s = perf_counter() - t0
    obs = None
    if cfg.get("observations"):
        aloft = reader.manifest["normalized_config"]["concentration"].get("aloft")
        obs = compare_observations(reader, cfg["observations"], aloft if isinstance(aloft, float) else np.nan)
    return write_summary(reader, reports, render_s, hist, obs)


def main(argv=None):
    p = argparse.ArgumentParser(description="Write diagnostics summary, metrics and histogram strips for a run folder.")
    p.add_argument("run_dir")
    m = build_report(p.parse_args(argv).run_dir)
    print(f"report for {m['label']}: status {m['status']}, {m['frames']} frames")


if __name__ == "__main__":
    main()
