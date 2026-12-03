from dataclasses import dataclass

import numpy as np
from pyproj import Transformer


@dataclass(frozen=True)
class Bilinear:
    j: np.ndarray
    i: np.ndarray
    wy: np.ndarray
    wx: np.ndarray
    shape: tuple

    def __call__(self, field):
        f = np.asarray(field)
        j, i, wy, wx = self.j, self.i, self.wy, self.wx
        out = ((1 - wy) * ((1 - wx) * f[..., j, i] + wx * f[..., j, i + 1])
               + wy * ((1 - wx) * f[..., j + 1, i] + wx * f[..., j + 1, i + 1]))
        return out.reshape(f.shape[:-2] + self.shape)


def _axis_weights(axis, x, name):
    if axis.size < 2 or np.any(np.diff(axis) <= 0):
        raise ValueError(f"{name} axis must be strictly increasing with >= 2 points")
    bad = (x < axis[0]) | (x > axis[-1])
    if bad.any():
        raise ValueError(f"{bad.sum()} target points fall outside the {name} coverage "
                         f"[{axis[0]:.4f}, {axis[-1]:.4f}] (range {x.min():.4f}..{x.max():.4f}); extrapolation is disabled")
    k = np.clip(np.searchsorted(axis, x, side="right") - 1, 0, axis.size - 2)
    return k, (x - axis[k]) / (axis[k + 1] - axis[k])


def bilinear_weights(lon_axis, lat_axis, lon, lat):
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    i, wx = _axis_weights(np.asarray(lon_axis, float), lon.ravel(), "longitude")
    j, wy = _axis_weights(np.asarray(lat_axis, float), lat.ravel(), "latitude")
    return Bilinear(j, i, wy, wx, lon.shape)


def east_north_basis(crs, x, y, step=1e-4):
    to_ll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    to_xy = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    lon, lat = to_ll.transform(x, y)
    xe, ye = to_xy.transform(lon + step, lat)
    xn, yn = to_xy.transform(lon, lat + step)
    e = np.stack([xe - x, ye - y])
    n = np.stack([xn - x, yn - y])
    return lon, lat, e / np.hypot(*e), n / np.hypot(*n)


@dataclass(frozen=True)
class FaceRemap:
    u_weights: Bilinear
    v_weights: Bilinear
    c_weights: Bilinear
    u_basis: tuple
    v_basis: tuple

    def normal_components(self, ue_u, vn_u, ue_v, vn_v):
        (ex_u, nx_u), (ey_v, ny_v) = self.u_basis, self.v_basis
        return ue_u * ex_u + vn_u * nx_u, ue_v * ey_v + vn_v * ny_v


def build_face_remap(grid, lon_axis, lat_axis):
    faces = grid.face_coordinates()
    lon_u, lat_u, e_u, n_u = east_north_basis(grid.crs, *faces["u"])
    lon_v, lat_v, e_v, n_v = east_north_basis(grid.crs, *faces["v"])
    lon_c, lat_c = grid.lonlat
    return FaceRemap(
        bilinear_weights(lon_axis, lat_axis, lon_u, lat_u),
        bilinear_weights(lon_axis, lat_axis, lon_v, lat_v),
        bilinear_weights(lon_axis, lat_axis, lon_c, lat_c),
        (e_u[0], n_u[0]),
        (e_v[1], n_v[1]),
    )


def remap_to_arrays(r):
    out = {}
    for name in ("u", "v", "c"):
        b = getattr(r, f"{name}_weights")
        out |= {f"{name}_j": b.j, f"{name}_i": b.i, f"{name}_wy": b.wy, f"{name}_wx": b.wx, f"{name}_shape": np.array(b.shape)}
    return out | {"u_basis": np.stack(r.u_basis), "v_basis": np.stack(r.v_basis)}


def remap_from_arrays(a):
    w = {n: Bilinear(a[f"{n}_j"], a[f"{n}_i"], a[f"{n}_wy"], a[f"{n}_wx"], tuple(a[f"{n}_shape"])) for n in ("u", "v", "c")}
    return FaceRemap(w["u"], w["v"], w["c"], tuple(a["u_basis"]), tuple(a["v_basis"]))
