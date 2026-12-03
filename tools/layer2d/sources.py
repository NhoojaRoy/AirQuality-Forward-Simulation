from dataclasses import dataclass
from math import inf

import numpy as np
import pandas as pd

from tools.layer2d.expressions import compile_expression

SIDES = ("west", "east", "south", "north")


@dataclass(frozen=True)
class Source:
    id: str
    kind: str
    rate: object
    cells: tuple
    breaks: tuple = ()
    weights: np.ndarray | None = None

    def value_at(self, t):
        r = self.rate(t) if callable(self.rate) else self.rate
        r = np.asarray(r, float)
        if not np.all(np.isfinite(r)) or np.any(r < 0):
            raise ValueError(f"source {self.id!r}: rate must be finite and >= 0 at t={t} s")
        return r


@dataclass(frozen=True)
class Sources:
    items: tuple
    shape: tuple
    area: float
    active: np.ndarray

    def rates_at(self, t):
        cell, inj, per = np.zeros(self.shape), np.zeros(self.shape), {}
        for s in self.items:
            r = s.value_at(t)
            if s.kind == "point":
                cell[s.cells] += r
                per[s.id] = float(r)
            elif s.kind == "area":
                field = r * s.weights if s.weights is not None else np.broadcast_to(r, self.shape) * self.area * self.active
                cell += field
                per[s.id] = float(field.sum())
            else:
                inj[s.cells] += r / len(s.cells[0])
                per[s.id] = float(r)
        return cell, inj, per

    def next_discontinuity(self, t):
        later = [b for s in self.items for b in s.breaks if b > t]
        return min(later, default=inf)


def compile_sources(grid, specs):
    items, seen = [], set()
    for spec in specs:
        cfg = dict(spec)
        sid, kind, rate = cfg.pop("id"), cfg.pop("kind"), cfg.pop("rate")
        breaks = tuple(sorted(cfg.pop("breaks", ())))
        weights = cfg.pop("weights", None)
        if sid in seen:
            raise ValueError(f"duplicate source id {sid!r}")
        seen.add(sid)
        if kind == "point":
            if "lon" in cfg:
                j, i = grid.lonlat_to_cell(cfg.pop("lon"), cfg.pop("lat"))
            else:
                j, i = grid.xy_to_cell(cfg.pop("x"), cfg.pop("y"))
            if not grid.active[j, i]:
                raise ValueError(f"source {sid!r} falls in a solid cell ({j}, {i})")
            cells = (np.array([j]), np.array([i]))
        elif kind == "area":
            if np.ndim(rate) and not callable(rate):
                grid.check_shapes(**{f"source {sid}": rate})
            cells = ()
        elif kind == "boundary":
            side = cfg.pop("side")
            if side not in SIDES:
                raise ValueError(f"source {sid!r}: side must be one of {SIDES}")
            n = grid.ny if side in ("west", "east") else grid.nx
            start, stop = cfg.pop("span", (0, n))
            if not 0 <= start < stop <= n:
                raise ValueError(f"source {sid!r}: span ({start}, {stop}) outside 0..{n} faces on {side}")
            k = np.arange(start, stop)
            edge = {"west": 0, "east": grid.nx - 1, "south": 0, "north": grid.ny - 1}[side]
            j, i = (k, np.full_like(k, edge)) if side in ("west", "east") else (np.full_like(k, edge), k)
            keep = grid.active[j, i]
            if not keep.any():
                raise ValueError(f"source {sid!r}: all selected {side} faces border solid cells")
            cells = (j[keep], i[keep])
        else:
            raise ValueError(f"source {sid!r}: kind must be 'point', 'area' or 'boundary'")
        if cfg:
            raise ValueError(f"source {sid!r}: unknown keys {sorted(cfg)}")
        src = Source(sid, kind, rate, cells, breaks, weights)
        src.value_at(0.0)
        items.append(src)
    return Sources(tuple(items), grid.shape, grid.area, grid.active)


def schedule(rate, duration, samples=2001):
    if isinstance(rate, (int, float)):
        return float(rate), ()
    if isinstance(rate, str):
        fn, breaks = compile_expression(rate), ()
    else:
        tab = pd.read_csv(rate["table"])
        if list(tab.columns[:2]) != ["elapsed_s", "rate"]:
            raise ValueError(f"source table {rate['table']} needs columns elapsed_s, rate")
        tt, rr = tab["elapsed_s"].to_numpy(float), tab["rate"].to_numpy(float)
        if np.any(np.diff(tt) <= 0) or tt[0] > 0 or tt[-1] < duration:
            raise ValueError(f"source table {rate['table']} must be strictly increasing and cover 0..{duration:g} s")
        if rate["interpolation"] == "previous":
            fn = lambda t: rr[np.clip(np.searchsorted(tt, t, side="right") - 1, 0, tt.size - 1)]
            breaks = tuple(tt[(tt > 0) & (tt < duration)])
        else:
            fn, breaks = (lambda t: np.interp(t, tt, rr)), ()
    vals = np.asarray(fn(np.linspace(0, duration, samples)), float)
    if not np.all(np.isfinite(vals)) or vals.min() < 0:
        raise ValueError("source rate must be finite and >= 0 over the whole run")
    return fn, breaks
