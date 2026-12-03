from collections import OrderedDict
from dataclasses import dataclass
from math import inf

import numpy as np
from scipy.interpolate import PchipInterpolator


@dataclass(frozen=True)
class ForcingFrame:
    u: np.ndarray
    v: np.ndarray
    K: float | np.ndarray
    c_aloft: float | np.ndarray | None
    H: float | np.ndarray = 1.0
    vd: float | np.ndarray = 0.0
    kwet: float | np.ndarray = 0.0
    temperature: np.ndarray | None = None
    precipitation_rate: np.ndarray | None = None

    def validate(self, grid):
        grid.check_shapes(u=self.u, v=self.v)
        if not np.all(np.isfinite(self.H)) or np.any(np.asarray(self.H) <= 0):
            raise ValueError("forcing H must be finite and > 0 [m]")
        for name, units in (("K", "m^2/s"), ("vd", "m/s"), ("kwet", "1/s"), ("c_aloft", "ug/m^3"), ("H", "m")):
            a = getattr(self, name)
            if a is None:
                continue
            if np.ndim(a):
                grid.check_shapes(**{name: a})
            if not np.all(np.isfinite(a)) or np.any(np.asarray(a) < 0):
                raise ValueError(f"forcing {name} must be finite and >= 0 [{units}]")
        if not (np.all(np.isfinite(self.u)) and np.all(np.isfinite(self.v))):
            raise ValueError("forcing u/v contain non-finite values [m/s]")
        return self


class MeteoForcing:
    def __init__(self, met, remap, start, interpolation="linear", precipitation=None, cache_size=8, adjust=None):
        if interpolation not in ("linear", "pchip"):
            raise ValueError("time interpolation must be 'linear' or 'pchip'")
        self.met, self.remap, self.interpolation, self.cache_size, self.adjust = met, remap, interpolation, cache_size, adjust
        self.start = np.datetime64(start, "ns")
        self.t = (met.times - self.start).astype("timedelta64[ns]").astype(np.int64) / 1e9
        self.precipitation = precipitation
        self.has_temperature = "temperature" in met.variables
        self.has_mixing_depth = "mixing_depth" in met.variables
        self._cache = OrderedDict()

    def _knot(self, k):
        if k in self._cache:
            self._cache.move_to_end(k)
            return self._cache[k]
        r = self.remap
        ue, vn = self.met.slice("u", k), self.met.slice("v", k)
        u, v = r.normal_components(r.u_weights(ue), r.u_weights(vn), r.v_weights(ue), r.v_weights(vn))
        out = {"u": u, "v": v}
        for name in ("temperature", "mixing_depth", "orography"):
            if name in self.met.variables:
                out[name] = r.c_weights(self.met.slice(name, k))
        if self.adjust:
            out["u"], out["v"] = self.adjust(u, v, out)
        self._cache[k] = out
        if len(self._cache) > self.cache_size:
            self._cache.popitem(last=False)
        return out

    def _bracket(self, t):
        lo, hi = self.coverage()
        if not lo <= t <= hi:
            raise ValueError(f"t={t:g} s ({self.start + np.timedelta64(int(t * 1e9), 'ns')}) outside forcing coverage "
                             f"[{lo:g}, {hi:g}] s")
        return min(int(np.searchsorted(self.t, t, side="right")) - 1, self.t.size - 2)

    def _interp(self, name, t):
        k = self._bracket(t)
        if self.interpolation == "linear":
            w = (t - self.t[k]) / (self.t[k + 1] - self.t[k])
            return (1 - w) * self._knot(k)[name] + w * self._knot(k + 1)[name]
        idx = range(max(k - 1, 0), min(k + 3, self.t.size))
        return PchipInterpolator(self.t[list(idx)], np.stack([self._knot(i)[name] for i in idx]), axis=0, extrapolate=False)(t)

    def wind_at(self, t):
        return self._interp("u", t), self._interp("v", t)

    def temperature_at(self, t):
        return self._interp("temperature", t) if self.has_temperature else None

    def mixing_depth_at(self, t):
        return self._interp("mixing_depth", t) if self.has_mixing_depth else None

    def precipitation_at(self, t, side="right"):
        if self.precipitation is None:
            return None
        depth, valid, dur = self.precipitation
        k = int(np.searchsorted(self.t, t, side=side))
        if k >= self.t.size or not valid[k]:
            raise ValueError(f"no valid precipitation interval covers t={t:g} s")
        return self.remap.c_weights(depth[k]) / dur[k]

    def next_discontinuity(self, t):
        if self.precipitation is None:
            return inf
        later = self.t[self.t > t]
        return later[0] if later.size else inf

    def coverage(self):
        return self.t[0], self.t[-1]


class KProvider:
    def __init__(self, value=None, times=None, fields=None, policy="linear"):
        if policy not in ("linear", "previous"):
            raise ValueError("timed K policy must be 'linear' or 'previous'")
        self.value, self.times, self.fields, self.policy = value, times, fields, policy
        arrays = [value] if times is None else list(fields)
        for a in arrays:
            if not np.all(np.isfinite(a)) or np.any(np.asarray(a) < 0):
                raise ValueError("K must be finite and >= 0 m^2/s")

    def at(self, t):
        if self.times is None:
            return self.value
        if not self.times[0] <= t <= self.times[-1]:
            raise ValueError(f"t={t:g} s outside timed K coverage [{self.times[0]:g}, {self.times[-1]:g}] s")
        k = min(int(np.searchsorted(self.times, t, side="right")) - 1, self.times.size - 2)
        if self.policy == "previous":
            return self.fields[k + 1] if t == self.times[k + 1] else self.fields[k]
        w = (t - self.times[k]) / (self.times[k + 1] - self.times[k])
        return (1 - w) * self.fields[k] + w * self.fields[k + 1]

    def next_discontinuity(self, t):
        if self.times is None or self.policy == "linear":
            return inf
        later = self.times[self.times > t]
        return later[0] if later.size else inf


def wet_law(law, coefficients):
    if law == "none":
        return lambda p: 0.0
    if law == "constant":
        return lambda p: coefficients["kwet_per_s"]
    if law == "power_law":
        a, b = coefficients["a_per_s"], coefficients["b"]
        def fn(p):
            if p is None:
                raise ValueError("power_law wet removal needs precipitation forcing")
            return a * np.power(np.maximum(p, 0) * 3.6e6, b)
        return fn
    raise ValueError("removal.wet_law must be 'none', 'constant' or 'power_law'")


class ModelForcing:
    def __init__(self, wind, K, c_aloft, vd=0.0, wet=lambda p: 0.0, H=1.0, H_limits=None):
        self.wind, self.K, self.c_aloft, self.vd, self.wet, self.H, self.H_limits = wind, K, c_aloft, vd, wet, H, H_limits

    def mixing_depth_at(self, t):
        h = self.wind.mixing_depth_at(t) if self.H_limits else None
        return self.H if h is None else np.clip(h, *self.H_limits)

    def frame_at(self, t, side="right"):
        u, v = self.wind.wind_at(t)
        p = self.wind.precipitation_at(t, side)
        return ForcingFrame(u, v, self.K.at(t), self.c_aloft, self.mixing_depth_at(t), self.vd, self.wet(p), self.wind.temperature_at(t), p)

    def next_discontinuity(self, t):
        return min(self.wind.next_discontinuity(t), self.K.next_discontinuity(t))

    def coverage(self):
        return self.wind.coverage()
