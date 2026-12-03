import argparse
import copy
import dataclasses
import hashlib
import json
import tomllib
from datetime import datetime, timedelta, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from airquality.layer2d.config import F, ConfigError, _section, validate_config
from airquality.layer2d.run import initialize, integrate, preflight
from tools.layer2d.cache import file_identity
from tools.layer2d.forcing import KProvider
from tools.layer2d.style import apply_style

PROTOCOL = {
    "label": F("str", True),
    "base_config": F("path", True),
    "observations": F("path", True),
    "time_column": F("choice", True, choices=("time_utc", "time_local")),
    "station_time_zone": F("str", True),
    "units": F("choice", True, choices=("ug/m3",)),
    "forcing_path": F("path"),
    "spinup_hours": F("float", default=6.0, units="h"),
    "calibration_dates": F("strs", True, "UTC dates YYYY-MM-DD"),
    "heldout_dates": F("strs", True, "UTC dates YYYY-MM-DD"),
    "heldout_stations": F("strs", default=[]),
    "thresholds": {"rule": F("choice", True, choices=("beat_baselines",)), "peak_tolerance_h": F("float", True, "h"),
                   "peak_statistic": F("choice", True, choices=("median",)), "decided_utc": F("datetime", True, "UTC ISO-8601")},
    "sensitivity": {"K_m2_s": F("floats", True, "m^2/s"), "mixing_depth_m": F("floats", True, "m"),
                    "aloft_ug_m3": F("floats", True, "ug/m^3"), "emission_scale": F("floats", True),
                    "joint_mixing_emission": F("bool", default=True)},
}
NOT_IDENTIFIABLE = ("Mixing (K, H), deposition, emissions and inflow can compensate one another in a concentration fit; a "
                    "parameter whose sweep barely changes the error is not identified by these observations, whatever value is selected.")
WEAK_RANGE = 0.10


class ProtocolError(ValueError):
    pass


def load_protocol(path):
    path = Path(path).resolve()
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    if set(raw) != {"evaluation"}:
        raise ProtocolError("evaluation file must contain exactly one [evaluation] table")
    p = _section("evaluation", PROTOCOL, raw["evaluation"], path.parent)
    cal, held = set(p["calibration_dates"]), set(p["heldout_dates"])
    if not cal or not held:
        raise ProtocolError("evaluation needs at least one calibration date and one held-out date")
    if cal & held:
        raise ProtocolError(f"calibration and held-out dates overlap: {sorted(cal & held)}; never tune and score on the same event")
    for d in cal | held:
        datetime.strptime(d, "%Y-%m-%d")
    if p["thresholds"]["decided_utc"] > datetime.now(timezone.utc).replace(tzinfo=None):
        raise ProtocolError("thresholds.decided_utc is in the future")
    for key in ("K_m2_s", "mixing_depth_m", "aloft_ug_m3", "emission_scale"):
        if any(v < 0 for v in p["sensitivity"][key]) or not p["sensitivity"][key]:
            raise ProtocolError(f"sensitivity.{key} needs non-negative values")
    with open(p["base_config"], "rb") as f:
        p["_base_raw"] = tomllib.load(f)
    p["_path"] = path
    return p


def load_observations(p):
    df = pd.read_csv(p["observations"])
    need = {"station_id", "lon", "lat", p["time_column"], "pm25"}
    if not need <= set(df.columns):
        raise ProtocolError(f"observations need columns {sorted(need)}")
    t = pd.to_datetime(df[p["time_column"]])
    if p["time_column"] == "time_local":
        if t.dt.tz is not None:
            raise ProtocolError("time_local values must not carry an offset; set station_time_zone instead")
        t = t.dt.tz_localize(p["station_time_zone"], ambiguous="raise", nonexistent="raise")
    elif t.dt.tz is None:
        raise ProtocolError("time_utc values must end in Z or +00:00")
    df["time"] = t.dt.tz_convert("UTC").dt.tz_localize(None)
    if df.duplicated(["station_id", "time"]).any():
        raise ProtocolError("duplicate (station_id, time) observations")
    bad = ~np.isfinite(df.pm25) | (df.pm25 < 0)
    coords = df.groupby("station_id")[["lon", "lat"]].nunique()
    if (coords > 1).any(axis=None):
        raise ProtocolError(f"stations with changing coordinates: {sorted(coords[(coords > 1).any(axis=1)].index)}")
    return df[~bad][["station_id", "lon", "lat", "time", "pm25"]].sort_values(["station_id", "time"]), int(bad.sum())


def protocol_hash(p):
    key = {"thresholds": p["thresholds"], "calibration": sorted(p["calibration_dates"]), "heldout": sorted(p["heldout_dates"]),
           "heldout_stations": sorted(p["heldout_stations"]), "observations": file_identity(p["observations"]),
           "base_config": file_identity(p["base_config"])}
    return hashlib.sha256(json.dumps(key, sort_keys=True, default=str).encode()).hexdigest()


def check_lock(p, report_dir):
    lock = report_dir / "evaluation_protocol.lock"
    h = protocol_hash(p)
    if lock.exists():
        old = json.loads(lock.read_text())
        if old["hash"] != h:
            raise ProtocolError(f"protocol changed after held-out scoring on {old['scored_utc']} (lock {lock}); "
                                "thresholds, splits and observations are frozen — start a new evaluation label")
    return lock, h


def window_setup(p, date, mixing_depth):
    start = datetime.strptime(date, "%Y-%m-%d") - timedelta(hours=p["spinup_hours"])
    raw = copy.deepcopy(p["_base_raw"])
    raw["run"] |= {"start_utc": f"{start:%Y-%m-%dT%H:%M:%S}Z", "end_utc": f"{start + timedelta(hours=p['spinup_hours'] + 24):%Y-%m-%dT%H:%M:%S}Z",
                   "output_interval_s": 3600.0, "mode": "adaptive"}
    raw["run"].pop("nsteps", None)
    raw["grid"]["mixing_depth_m"] = mixing_depth
    if p.get("forcing_path"):
        raw["forcing"]["path"] = str(p["forcing_path"])
    cfg = validate_config(raw, p["base_config"].parent)
    cfg["_path"], cfg["_raw"] = p["base_config"], raw
    s = initialize(cfg)
    preflight(s)
    return s


def simulate(s, stations, K, aloft, emission_scale, spinup_h):
    s.forcing.K, s.forcing.c_aloft = KProvider(K), aloft
    items = tuple(dataclasses.replace(x, rate=lambda t, x=x: emission_scale * x.value_at(t)) for x in s.sources.items)
    sources = dataclasses.replace(s.sources, items=items)
    cells = {sid: s.grid.lonlat_to_cell(lon, lat) for sid, lon, lat in stations.itertuples(index=False)}
    start = np.datetime64(s.cfg["run"]["start_utc"], "s")
    rows = []

    def on_frame(k, t, c, diag):
        when = pd.Timestamp(start + np.timedelta64(int(round(t)), "s"))
        rows.extend({"station_id": sid, "time": when, "model": float(c[j, i])} for sid, (j, i) in cells.items())

    r = s.cfg["run"]
    integrate(s.grid, s.c0, s.forcing, s.boundaries, sources, r["duration_s"], r["time_step_s"], 3600.0, r["mode"],
              r["stability_safety"], r["closure"], r["divergence_tolerance_per_s"], on_frame, keep_frames=False)
    out = pd.DataFrame(rows)
    day0 = pd.Timestamp(start) + pd.Timedelta(hours=spinup_h)
    return out[(out.time >= day0) & (out.time < day0 + pd.Timedelta(hours=24))]


def peak_errors(df, col):
    d = df.assign(day=df.time.dt.floor("D"))
    out = []
    for _, g in d.groupby(["station_id", "day"]):
        g = g.dropna(subset=["pm25", col])
        if len(g) >= 12:
            out.append(abs((g.time[g[col].idxmax()] - g.time[g.pm25.idxmax()]) / pd.Timedelta(hours=1)))
    return np.array(out)


def score(df, background):
    df = df.sort_values(["station_id", "time"]).copy()
    prev = df.groupby("station_id").time.shift(1)
    df["persistence"] = np.where(df.time - prev == pd.Timedelta(hours=1), df.groupby("station_id").pm25.shift(1), np.nan)
    df["background"] = background
    out = {}
    for name in ("model", "persistence", "background"):
        d = df.dropna(subset=[name, "pm25"])
        e = d[name] - d.pm25
        pk = peak_errors(df, name)
        out[name] = {"n": int(len(d)), "mae": float(e.abs().mean()), "rmse": float(np.sqrt((e ** 2).mean())), "bias": float(e.mean()),
                     "peak_median_h": float(np.median(pk)) if pk.size else None, "peak_days": int(pk.size)}
    return out, df


def verdict(m, th):
    peak = m["model"]["peak_median_h"]
    checks = {"mae_below_persistence": m["model"]["mae"] < m["persistence"]["mae"],
              "mae_below_background": m["model"]["mae"] < m["background"]["mae"],
              "peak_timing": peak is not None and peak <= th["peak_tolerance_h"]}
    return {"pass": all(checks.values()), "checks": checks}


def matched(obs, model, dates, stations=None):
    days = pd.to_datetime(dates)
    o = obs[obs.time.dt.floor("D").isin(days)]
    if stations is not None:
        o = o[o.station_id.isin(stations)]
    return o.merge(model, on=["station_id", "time"], how="left")


def evaluate(protocol_path, write=True):
    p = load_protocol(protocol_path)
    obs, dropped = load_observations(p)
    base = validate_config(copy.deepcopy(p["_base_raw"]), p["base_config"].parent)
    root = base["run"]["output_root"]
    report_dir, image_dir = root / "reports" / p["label"], root / "images" / sorted(p["heldout_dates"])[0]
    lock, h = check_lock(p, report_dir)
    stations = obs.groupby("station_id")[["lon", "lat"]].first().reset_index()
    sens = p["sensitivity"]
    K0, H0 = base["forcing"]["K"].get("value", 50.0), base["grid"]["mixing_depth_m"]
    A0, E0 = base["concentration"].get("aloft", 0.0), 1.0
    setups, runs = {}, {}

    def setup_for(date, H):
        if (date, H) not in setups:
            setups[(date, H)] = window_setup(p, date, H)
        return setups[(date, H)]

    def model_for(date, K, H, A, E):
        key = (date, K, H, A, E)
        if key not in runs:
            runs[key] = simulate(setup_for(date, H), stations, K, A, E, p["spinup_hours"])
        return runs[key]

    s_probe = setup_for(p["calibration_dates"][0], H0)
    inside, outside = [], []
    for sid, lon, lat in stations.itertuples(index=False):
        try:
            j, i = s_probe.grid.lonlat_to_cell(lon, lat)
            inside.append({"station_id": sid, "roi": bool(s_probe.grid.roi[j, i])})
        except ValueError:
            outside.append(sid)
    stations = stations[~stations.station_id.isin(outside)]
    obs = obs[~obs.station_id.isin(outside)]
    cal_stations = [x for x in stations.station_id if x not in p["heldout_stations"]]
    cal_obs = obs[obs.time.dt.floor("D").isin(pd.to_datetime(p["calibration_dates"])) & obs.station_id.isin(cal_stations)]
    background = float(cal_obs.pm25.mean())

    def cal_score(K, H, A, E):
        m = pd.concat([model_for(d, K, H, A, E) for d in p["calibration_dates"]])
        return score(matched(obs, m, p["calibration_dates"], cal_stations), background)[0]

    sweep = {}
    for name, values in (("K_m2_s", sens["K_m2_s"]), ("mixing_depth_m", sens["mixing_depth_m"]),
                         ("aloft_ug_m3", sens["aloft_ug_m3"]), ("emission_scale", sens["emission_scale"])):
        rows = []
        for v in values:
            args = {"K_m2_s": K0, "mixing_depth_m": H0, "aloft_ug_m3": A0, "emission_scale": E0} | {name: v}
            m = cal_score(args["K_m2_s"], args["mixing_depth_m"], args["aloft_ug_m3"], args["emission_scale"])
            mean_c = float(pd.concat([model_for(d, args["K_m2_s"], args["mixing_depth_m"], args["aloft_ug_m3"], args["emission_scale"])
                                      for d in p["calibration_dates"]]).model.mean())
            rows.append({"value": v, "mae": m["model"]["mae"], "rmse": m["model"]["rmse"], "bias": m["model"]["bias"], "mean_model_C": mean_c})
        sweep[name] = rows
    best = {k: min(rows, key=lambda r: r["mae"])["value"] for k, rows in sweep.items()}
    joint = None
    if sens["joint_mixing_emission"]:
        grid = [{"mixing_depth_m": H, "emission_scale": E, "mae": cal_score(best["K_m2_s"], H, best["aloft_ug_m3"], E)["model"]["mae"]}
                for H in sens["mixing_depth_m"] for E in sens["emission_scale"]]
        top = min(g["mae"] for g in grid)
        joint = {"grid": grid, "near_best": [g for g in grid if g["mae"] <= 1.05 * top]}
        jb = min(grid, key=lambda g: g["mae"])
        best |= {"mixing_depth_m": jb["mixing_depth_m"], "emission_scale": jb["emission_scale"]}
    identifiability = {}
    for name, rows in sweep.items():
        maes = [q["mae"] for q in rows]
        spread = (max(maes) - min(maes)) / min(maes) if len(maes) > 1 else 0.0
        identifiability[name] = {"mae_spread_fraction": spread, "identified": spread >= WEAK_RANGE}
    calibrated = cal_score(best["K_m2_s"], best["mixing_depth_m"], best["aloft_ug_m3"], best["emission_scale"])
    held_model = pd.concat([model_for(d, best["K_m2_s"], best["mixing_depth_m"], best["aloft_ug_m3"], best["emission_scale"])
                            for d in p["heldout_dates"]])
    held_df = matched(obs, held_model, p["heldout_dates"])
    held, held_series = score(held_df, background)
    expected = len(p["heldout_dates"]) * 24 * len(stations)
    result = {
        "label": p["label"], "protocol_hash": h,
        "thresholds": p["thresholds"], "calibration_dates": p["calibration_dates"], "heldout_dates": p["heldout_dates"],
        "heldout_stations": p["heldout_stations"], "stations": {"inside_grid": inside, "outside_grid": outside},
        "observations_dropped_invalid": dropped, "background_ug_m3": background,
        "coverage": {"heldout_matched": int(held_df.model.notna().sum()), "heldout_expected_station_hours": expected,
                     "fraction": float(held_df.model.notna().sum() / expected) if expected else 0.0},
        "sensitivity_calibration": sweep, "identifiability": identifiability, "joint_mixing_emission": joint, "selected_parameters": best,
        "calibration_metrics": calibrated, "heldout_metrics": held, "verdict": verdict(held, p["thresholds"]),
        "limitations": [NOT_IDENTIFIABLE, "Primary passive PM2.5 only; secondary formation is not modelled.",
                        "Single-layer model with prescribed winds; terrain-forced flows are only as good as the supplied winds."],
    }
    if write:
        report_dir.mkdir(parents=True, exist_ok=True)
        (report_dir / "evaluation_metrics.json").write_text(json.dumps(result, indent=1, default=str))
        (report_dir / "evaluation_summary.txt").write_text(summary_text(result))
        render_evaluation(result, held_series, image_dir)
        if not lock.exists():
            lock.write_text(json.dumps({"hash": h, "scored_utc": f"{datetime.now(timezone.utc).replace(tzinfo=None):%Y-%m-%dT%H:%M:%S}Z", "protocol": str(p["_path"])}))
    return result


def summary_text(r):
    v, hm, cm = r["verdict"], r["heldout_metrics"], r["calibration_metrics"]
    fmt = lambda m: f"n={m['n']:5d}  MAE={m['mae']:7.3f}  RMSE={m['rmse']:7.3f}  bias={m['bias']:+7.3f}  peak median |dt|={m['peak_median_h']} h ({m['peak_days']} station-days)"
    lines = [f"Layer-2D PM2.5 evaluation — {r['label']}",
             f"protocol hash {r['protocol_hash'][:16]}…, thresholds fixed {r['thresholds']['decided_utc']}Z: rule {r['thresholds']['rule']}, "
             f"peak tolerance {r['thresholds']['peak_tolerance_h']} h ({r['thresholds']['peak_statistic']})",
             f"calibration dates {r['calibration_dates']}; held-out dates {r['heldout_dates']}; held-out-only stations {r['heldout_stations'] or 'none'}",
             f"stations inside grid {len(r['stations']['inside_grid'])}, outside (excluded) {r['stations']['outside_grid'] or 'none'}; "
             f"invalid observations dropped {r['observations_dropped_invalid']}",
             f"held-out coverage {r['coverage']['heldout_matched']}/{r['coverage']['heldout_expected_station_hours']} station-hours "
             f"({r['coverage']['fraction']:.0%}); background baseline {r['background_ug_m3']:.2f} ug/m^3 (calibration mean)",
             "", f"VERDICT (held-out): {'PASS' if v['pass'] else 'FAIL'}  " + ", ".join(f"{k}={ok}" for k, ok in v["checks"].items()),
             "", "held-out", *(f"  {k:12s} {fmt(m)}" for k, m in hm.items()),
             "calibration (selected parameters)", *(f"  {k:12s} {fmt(m)}" for k, m in cm.items()),
             f"selected parameters {r['selected_parameters']}", "", "sensitivity on calibration dates (one at a time from base)"]
    for name, rows in r["sensitivity_calibration"].items():
        idf = r["identifiability"][name]
        tag = "identified" if idf["identified"] else f"NOT IDENTIFIED (MAE spread {idf['mae_spread_fraction']:.1%} < {WEAK_RANGE:.0%})"
        lines += [f"  {name} [{tag}]: " + "; ".join(f"{x['value']:g} -> MAE {x['mae']:.3f}, mean C {x['mean_model_C']:.2f}" for x in rows)]
    if r["joint_mixing_emission"]:
        nb = r["joint_mixing_emission"]["near_best"]
        lines += [f"  H x emission combinations within 5% of best MAE: {len(nb)} — " + ", ".join(f"H={g['mixing_depth_m']:g}/E={g['emission_scale']:g}" for g in nb)]
    lines += ["", "limitations", *(f"  - {x}" for x in r["limitations"])]
    return "\n".join(lines) + "\n"


def render_evaluation(r, series, image_dir):
    apply_style()
    image_dir.mkdir(parents=True, exist_ok=True)
    ids = sorted(series.station_id.unique())
    fig, axes = plt.subplots(len(ids), 1, figsize=(12, 2.6 * len(ids)), sharex=True, squeeze=False)
    for ax, sid in zip(axes[:, 0], ids):
        d = series[series.station_id == sid]
        ax.plot(d.time, d.pm25, "k.", ms=4, label="observed")
        ax.plot(d.time, d.model, label="model")
        ax.plot(d.time, d.persistence, label="persistence")
        ax.plot(d.time, d.background, label="background")
        ax.set_ylabel(f"{sid}\nµg/m$^3$")
    axes[0, 0].legend(ncol=4, fontsize=8, loc="upper left")
    axes[0, 0].set_title(f"Held-out PM$_{{2.5}}$ — {r['label']} — {'PASS' if r['verdict']['pass'] else 'FAIL'}")
    fig.tight_layout()
    fig.savefig(image_dir / f"{r['label']}_heldout_timeseries.png", dpi=110)
    plt.close(fig)
    sw = r["sensitivity_calibration"]
    fig, axes = plt.subplots(2, len(sw), figsize=(4 * len(sw), 6), squeeze=False)
    for col, (name, rows) in enumerate(sw.items()):
        x = [q["value"] for q in rows]
        axes[0, col].plot(x, [q["mae"] for q in rows], "o-")
        axes[1, col].plot(x, [q["mean_model_C"] for q in rows], "o-", color="C1")
        axes[1, col].set_xlabel(name)
    axes[0, 0].set_ylabel("calibration MAE [µg/m$^3$]")
    axes[1, 0].set_ylabel("mean modelled C [µg/m$^3$]")
    fig.suptitle(f"One-at-a-time sensitivity on calibration dates — {r['label']}")
    fig.tight_layout()
    fig.savefig(image_dir / f"{r['label']}_sensitivity.png", dpi=110)
    plt.close(fig)
    if r["joint_mixing_emission"]:
        g = pd.DataFrame(r["joint_mixing_emission"]["grid"]).pivot(index="mixing_depth_m", columns="emission_scale", values="mae")
        fig, ax = plt.subplots(figsize=(6, 4.5))
        im = ax.imshow(g.values, origin="lower", cmap="viridis_r", aspect="auto")
        ax.set(xticks=range(g.shape[1]), xticklabels=[f"{v:g}" for v in g.columns], yticks=range(g.shape[0]),
               yticklabels=[f"{v:g}" for v in g.index], xlabel="emission scale", ylabel="mixing depth H [m]", title="Calibration MAE: H x emission")
        ax.grid(False)
        fig.colorbar(im, label="MAE [µg/m$^3$]")
        fig.tight_layout()
        fig.savefig(image_dir / f"{r['label']}_H_emission.png", dpi=110)
        plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Evaluate the layer-2D model against observations under a frozen protocol.")
    ap.add_argument("protocol")
    a = ap.parse_args(argv)
    try:
        r = evaluate(a.protocol)
    except (ProtocolError, ConfigError) as e:
        raise SystemExit(f"evaluation refused: {e}")
    print(summary_text(r), end="")


if __name__ == "__main__":
    main()
