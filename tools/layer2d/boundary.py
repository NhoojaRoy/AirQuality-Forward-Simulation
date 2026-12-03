from dataclasses import dataclass

import numpy as np

SIDES = ("west", "east", "south", "north")
PAIRS = {"west": "east", "east": "west", "south": "north", "north": "south"}
DIFFUSION = {"open": ("zero_gradient", "dirichlet", "flux"), "closed": ("none",), "periodic": ("periodic",)}
DEFAULT_DIFFUSION = {"open": "zero_gradient", "closed": "none", "periodic": "periodic"}


@dataclass(frozen=True)
class Side:
    name: str
    advection: str
    diffusion: str
    inflow: object = None
    value: object = None
    n: int = 0

    def resolve(self, what, t):
        raw = getattr(self, what)
        a = raw(t) if callable(raw) else raw
        a = np.broadcast_to(np.asarray(a, float), (self.n,)) if np.ndim(a) == 0 else np.asarray(a, float)
        if a.shape != (self.n,):
            raise ValueError(f"{self.name} boundary {what} has {a.size} entries, expected {self.n}")
        if not np.all(np.isfinite(a)):
            raise ValueError(f"{self.name} boundary {what} contains non-finite values at t={t} s")
        if (what == "inflow" or self.diffusion == "dirichlet") and np.any(a < 0):
            raise ValueError(f"{self.name} boundary {what} concentration must be >= 0 ug/m^3 at t={t} s")
        return a


@dataclass(frozen=True)
class Boundaries:
    sides: dict

    def __getitem__(self, name):
        return self.sides[name]

    def face_data_at(self, t):
        out = {}
        for name, s in self.sides.items():
            out[name] = {
                "inflow": s.resolve("inflow", t) if s.advection == "open" else None,
                "value": s.resolve("value", t) if s.diffusion in ("dirichlet", "flux") else None,
            }
        return out


def compile_boundaries(grid, spec):
    if set(spec) != set(SIDES):
        raise ValueError(f"boundary spec needs exactly the sides {SIDES}, got {sorted(spec)}")
    sides = {}
    for name in SIDES:
        cfg = dict(spec[name])
        adv = cfg.pop("advection", None)
        if adv not in DIFFUSION:
            raise ValueError(f"{name}.advection must be one of {tuple(DIFFUSION)}, got {adv!r}")
        dif = cfg.pop("diffusion", DEFAULT_DIFFUSION[adv])
        if dif not in DIFFUSION[adv]:
            raise ValueError(f"{name}: diffusion {dif!r} is incompatible with advection {adv!r}; allowed {DIFFUSION[adv]}")
        inflow, value = cfg.pop("inflow", None), cfg.pop("value", None)
        if cfg:
            raise ValueError(f"{name}: unknown boundary keys {sorted(cfg)}")
        if adv == "open" and inflow is None:
            raise ValueError(f"{name}: open advection needs 'inflow' concentration [ug/m^3]")
        if adv != "open" and inflow is not None:
            raise ValueError(f"{name}: 'inflow' only applies to open advection")
        if (dif in ("dirichlet", "flux")) != (value is not None):
            raise ValueError(f"{name}: 'value' is required for dirichlet [ug/m^3] or flux [ug/m^2/s outward] diffusion only")
        n = grid.ny if name in ("west", "east") else grid.nx
        sides[name] = Side(name, adv, dif, inflow, value, n)
    for name in ("west", "south"):
        if (sides[name].advection == "periodic") != (sides[PAIRS[name]].advection == "periodic"):
            raise ValueError(f"periodic boundaries must be paired: {name}/{PAIRS[name]}")
    b = Boundaries(sides)
    b.face_data_at(0.0)
    return b


def face_masks(grid, bnd):
    ou, ov = (m.copy() for m in grid.open_faces)
    if bnd["west"].advection == "periodic":
        ou[:, 0] = ou[:, -1] = ou[:, 0] & ou[:, -1]
    if bnd["south"].advection == "periodic":
        ov[0] = ov[-1] = ov[0] & ov[-1]
    for name, m, idx in (("west", ou, np.s_[:, 0]), ("east", ou, np.s_[:, -1]), ("south", ov, np.s_[0]), ("north", ov, np.s_[-1])):
        if bnd[name].advection == "closed":
            m[idx] = False
    return ou, ov


def face_depths(H, shape):
    h = np.broadcast_to(np.asarray(H, float), shape)
    hu = np.concatenate([h[:, :1], 0.5 * (h[:, :-1] + h[:, 1:]), h[:, -1:]], axis=1)
    hv = np.concatenate([h[:1], 0.5 * (h[:-1] + h[1:]), h[-1:]], axis=0)
    return hu, hv


def apply_face_rules(grid, bnd, u, v, H):
    ou, ov = face_masks(grid, bnd)
    qx, qy = np.array(u, float), np.array(v, float)
    for name, axis, first, last in (("west", qx, np.s_[:, 0], np.s_[:, -1]), ("south", qy, np.s_[0], np.s_[-1])):
        if bnd[name].advection == "periodic":
            if not np.allclose(axis[first], axis[last], rtol=1e-12, atol=1e-12):
                raise ValueError(f"periodic seam {name}/{PAIRS[name]}: face winds differ across the seam")
            axis[last] = axis[first]
    hu, hv = face_depths(H, grid.shape)
    qx *= hu * grid.h * ou
    qy *= hv * grid.h * ov
    return qx, qy
