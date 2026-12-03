from dataclasses import dataclass, field
from math import ceil

import numpy as np

from tools.layer2d.boundary import apply_face_rules, face_depths, face_masks

NEG_RTOL = 1e-12
BOUNDARY_FACES = {"west": ("x", np.s_[:, 0], 1), "east": ("x", np.s_[:, -1], -1),
                  "south": ("y", np.s_[0], 1), "north": ("y", np.s_[-1], -1)}


class StabilityError(RuntimeError):
    pass


@dataclass
class Tendency:
    qx: np.ndarray
    qy: np.ndarray
    adv_x: np.ndarray
    adv_y: np.ndarray
    dif_x: np.ndarray
    dif_y: np.ndarray
    top: np.ndarray
    q_top_out: np.ndarray
    rate_adv: np.ndarray
    rate_dif: np.ndarray
    rate_exhaust: np.ndarray
    emissions: np.ndarray
    injection: np.ndarray
    source_rates: dict = field(default_factory=dict)

    @property
    def rate(self):
        return self.rate_adv + self.rate_dif + self.rate_exhaust


def _harmonic(a, b):
    s = a + b
    return np.divide(2 * a * b, s, out=np.zeros_like(s), where=s > 0)


def advective_fluxes(grid, bnd, data, c, qx, qy):
    fx, fy = np.zeros_like(qx), np.zeros_like(qy)
    fx[:, 1:-1] = np.where(qx[:, 1:-1] >= 0, qx[:, 1:-1] * c[:, :-1], qx[:, 1:-1] * c[:, 1:])
    fy[1:-1] = np.where(qy[1:-1] >= 0, qy[1:-1] * c[:-1], qy[1:-1] * c[1:])
    for name, (axis, idx, sign) in BOUNDARY_FACES.items():
        q, f = (qx, fx) if axis == "x" else (qy, fy)
        s = bnd[name]
        if s.advection == "periodic":
            if sign > 0:
                lo, hi = (c[:, -1], c[:, 0]) if axis == "x" else (c[-1], c[0])
                f[idx] = np.where(q[idx] >= 0, q[idx] * lo, q[idx] * hi)
            else:
                f[idx] = f[BOUNDARY_FACES[{"east": "west", "north": "south"}[name]][1]]
        elif s.advection == "open":
            inside = c[idx]
            inflow = q[idx] * sign >= 0
            f[idx] = q[idx] * np.where(inflow, data[name]["inflow"], inside)
    return fx, fy


def volume(grid, H):
    return grid.area * np.broadcast_to(np.asarray(H, float), grid.shape)


def diffusive_fluxes(grid, bnd, data, c, K, H):
    ou, ov = face_masks(grid, bnd)
    k = np.broadcast_to(np.asarray(K, float), grid.shape)
    H = np.broadcast_to(np.asarray(H, float), grid.shape)
    hu, hv = face_depths(H, grid.shape)
    gx, gy = np.zeros(ou.shape), np.zeros(ov.shape)
    gx[:, 1:-1] = _harmonic(k[:, :-1], k[:, 1:]) * hu[:, 1:-1]
    gy[1:-1] = _harmonic(k[:-1], k[1:]) * hv[1:-1]
    fx, fy = np.zeros(ou.shape), np.zeros(ov.shape)
    fx[:, 1:-1] = gx[:, 1:-1] * (c[:, :-1] - c[:, 1:])
    fy[1:-1] = gy[1:-1] * (c[:-1] - c[1:])
    out_flux = np.zeros(grid.shape)
    for name, (axis, idx, sign) in BOUNDARY_FACES.items():
        g, f = (gx, fx) if axis == "x" else (gy, fy)
        s = bnd[name]
        if s.diffusion == "periodic" and sign > 0:
            lo, hi, klo, khi = (c[:, -1], c[:, 0], k[:, -1], k[:, 0]) if axis == "x" else (c[-1], c[0], k[-1], k[0])
            hlo, hhi = (H[:, -1], H[:, 0]) if axis == "x" else (H[-1], H[0])
            g[idx] = _harmonic(klo, khi) * 0.5 * (hlo + hhi)
            f[idx] = g[idx] * (lo - hi)
            other = BOUNDARY_FACES[{"west": "east", "south": "north"}[name]][1]
            g[other], f[other] = g[idx], f[idx]
        elif s.diffusion == "dirichlet":
            g[idx] = 2 * k[idx] * H[idx]
            f[idx] = g[idx] * (data[name]["value"] - c[idx]) * sign
        elif s.diffusion == "flux":
            f[idx] = -sign * data[name]["value"] * grid.h * H[idx]
            out_flux[idx] += np.maximum(data[name]["value"], 0) * grid.h * H[idx]
    gx *= ou
    gy *= ov
    fx *= ou
    fy *= ov
    g_self = gx[:, :-1] + gx[:, 1:] + gy[:-1] + gy[1:]
    return fx, fy, g_self, out_flux * grid.active


def divergence(qx, qy):
    return qx[:, 1:] - qx[:, :-1] + qy[1:] - qy[:-1]


def vertical_exchange(grid, qx, qy, c, c_aloft, H, closure="top_exchange", div_tol=1e-9):
    d = divergence(qx, qy) * grid.active
    if closure == "divergence_free":
        worst = (np.abs(d) / volume(grid, H)).max()
        if worst > div_tol:
            raise ValueError(f"discrete divergence {worst:.3e} 1/s exceeds divergence_free tolerance {div_tol:.3e} 1/s")
        z = np.zeros(grid.shape)
        return z, z
    if closure != "top_exchange":
        raise ValueError("closure must be 'top_exchange' or 'divergence_free'")
    if c_aloft is None:
        raise ValueError("top_exchange closure requires a configured c_aloft background [ug/m^3]")
    q_in, q_out = np.maximum(d, 0), np.maximum(-d, 0)
    return q_in * c_aloft - q_out * c, q_out


def stability_numbers(grid, tend, dt):
    return {name: dt * getattr(tend, f"rate_{name}") for name in ("adv", "dif", "exhaust")} | {"combined": dt * tend.rate}


def tendencies(grid, c, frame, bnd, sources, t, closure="top_exchange", div_tol=1e-9):
    data = bnd.face_data_at(t)
    qx, qy = apply_face_rules(grid, bnd, frame.u, frame.v, frame.H)
    ax, ay = advective_fluxes(grid, bnd, data, c, qx, qy)
    dx, dy, g_self, out_flux = diffusive_fluxes(grid, bnd, data, c, frame.K, frame.H)
    top, q_top_out = vertical_exchange(grid, qx, qy, c, frame.c_aloft, frame.H, closure, div_tol)
    a_out = (np.maximum(qx[:, 1:], 0) + np.maximum(-qx[:, :-1], 0)
             + np.maximum(qy[1:], 0) + np.maximum(-qy[:-1], 0) + q_top_out)
    vol = volume(grid, frame.H)
    mass = c * vol
    exhaust = np.divide(out_flux, mass, out=np.where(out_flux > 0, np.inf, 0.0), where=mass > 0)
    emissions, injection, per = sources.rates_at(t) if sources else (np.zeros(grid.shape),) * 2 + ({},)
    act = grid.active
    return Tendency(qx, qy, ax, ay, dx, dy, top * act, q_top_out, a_out * act / vol,
                    g_self * act / vol, exhaust * act, emissions, injection, per)


def choose_dt(grid, tend, requested, remaining, safety, mode, t):
    if remaining <= 0:
        raise ValueError(f"non-positive step remaining at t={t} s")
    r = tend.rate
    worst = np.unravel_index(np.argmax(r), r.shape)
    allowed = safety / r[worst] if r[worst] > 0 else np.inf
    want = min(requested, remaining)
    if mode == "strict":
        if want > allowed:
            x, y = grid.x_centers[worst[1]], grid.y_centers[worst[0]]
            raise StabilityError(
                f"t={t:g} s: requested dt={want:g} s exceeds allowed dt={allowed:.6g} s "
                f"at cell (j={worst[0]}, i={worst[1]}), (x={x:.1f}, y={y:.1f}) m"
            )
        return want
    if mode != "adaptive":
        raise ValueError("mode must be 'strict' or 'adaptive'")
    dt_max = min(requested, allowed)
    dt = remaining / ceil(remaining / dt_max - 1e-9) if dt_max > 0 else 0.0
    if not dt > 0:
        raise StabilityError(f"t={t} s: no positive stable step (allowed={allowed}) at cell {worst}")
    return dt


def deposit(grid, c, vd, kwet, dt, H):
    kd = np.broadcast_to(np.asarray(vd, float) / np.asarray(H, float), grid.shape)
    kw = np.broadcast_to(np.asarray(kwet, float), grid.shape)
    k = (kd + kw) * grid.active
    new = c * np.exp(-k * dt)
    loss = (c - new) * volume(grid, H)
    frac = np.divide(kd, k, out=np.zeros(grid.shape), where=k > 0)
    return new, loss * frac, loss * (1 - frac)


def _side_totals(grid, bnd, fx, fy, dt):
    out = {}
    for name, (axis, idx, sign) in BOUNDARY_FACES.items():
        f = fx if axis == "x" else fy
        out[name] = 0.0 if bnd[name].advection == "periodic" else sign * float(f[idx].sum()) * dt
    return out


def step(grid, c, frame, bnd, sources, t, dt, closure="top_exchange", div_tol=1e-9, tend=None):
    tend = tend or tendencies(grid, c, frame, bnd, sources, t, closure, div_tol)
    fx, fy = tend.adv_x + tend.dif_x, tend.adv_y + tend.dif_y
    net = fx[:, :-1] - fx[:, 1:] + fy[:-1] - fy[1:]
    act = grid.active
    vol = volume(grid, frame.H)
    m0 = c * vol
    m1 = m0 + dt * (net + tend.top + tend.emissions + tend.injection) * act
    c1 = m1 / vol
    tol = NEG_RTOL * max(1.0, float(np.abs(c).max()))
    if not np.all(np.isfinite(c1)):
        raise FloatingPointError(f"non-finite concentration after step at t={t} s")
    if c1.min() < -tol:
        j, i = np.unravel_index(np.argmin(c1), c1.shape)
        raise StabilityError(f"t={t} s: concentration {c1[j, i]:.3e} ug/m^3 below -{tol:.1e} at cell (j={j}, i={i})")
    clipped = float((np.where(c1 < 0, -c1, 0) * vol).sum())
    c1 = np.maximum(c1, 0)
    c2, dry, wet = deposit(grid, c1, frame.vd, frame.kwet, dt, frame.H)
    adv = _side_totals(grid, bnd, tend.adv_x, tend.adv_y, dt)
    dif = _side_totals(grid, bnd, tend.dif_x, tend.dif_y, dt)
    budget = {
        "mass_before": float(m0[act].sum()),
        "mass_after": float((c2 * vol)[act].sum()),
        "boundary_advection": sum(adv.values()),
        "boundary_diffusion": sum(dif.values()),
        "top_exchange": float(tend.top.sum() * dt),
        "emissions": float(tend.emissions[act].sum() * dt),
        "boundary_injection": float(tend.injection[act].sum() * dt),
        "dry_deposition": float(dry.sum()),
        "wet_deposition": float(wet.sum()),
        "clipped": clipped,
        "advection_by_side": adv,
        "diffusion_by_side": dif,
    }
    budget["residual"] = budget["mass_after"] - budget["mass_before"] - (
        budget["boundary_advection"] + budget["boundary_diffusion"] + budget["top_exchange"] + budget["emissions"]
        + budget["boundary_injection"] - budget["dry_deposition"] - budget["wet_deposition"] + clipped
    )
    return c2, budget


def entrain(grid, c, H0, H1, c_aloft, reservoir):
    shape = grid.shape
    h0, h1 = np.broadcast_to(np.asarray(H0, float), shape), np.broadcast_to(np.asarray(H1, float), shape)
    ca = np.broadcast_to(np.asarray(0.0 if c_aloft is None else c_aloft, float), shape)
    R, D = reservoir
    act = grid.active
    m0 = c * h0
    down, up = np.maximum(h0 - h1, 0) * act, np.maximum(h1 - h0, 0) * act
    take = np.minimum(up, D)
    from_res = np.divide(R * take, D, out=np.zeros(shape), where=D > 0)
    m1 = m0 - c * down + from_res + ca * (up - take)
    R, D = R + c * down - from_res, D + down - take
    return m1 / h1, float((m1 - m0)[act].sum() * grid.area), (R, D)
