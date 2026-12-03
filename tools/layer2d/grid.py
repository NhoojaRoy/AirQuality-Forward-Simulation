from dataclasses import dataclass
from functools import cached_property
from math import ceil, floor

import numpy as np


def _readonly(a, dtype):
    a = np.array(a, dtype=dtype)
    a.flags.writeable = False
    return a


@dataclass(frozen=True)
class Grid:
    x0: float
    y0: float
    h: float
    nx: int
    ny: int
    mixing_depth: float
    crs: str | None = None
    dem: np.ndarray | None = None
    forest: np.ndarray | None = None
    population: np.ndarray | None = None
    roi: np.ndarray | None = None
    solid: np.ndarray | None = None

    def __post_init__(self):
        if not (self.h > 0 and self.mixing_depth > 0):
            raise ValueError("cell size h [m] and mixing_depth [m] must be positive")
        if self.nx < 1 or self.ny < 1:
            raise ValueError("nx and ny must be >= 1")
        for name, dtype in (("dem", float), ("forest", float), ("population", float), ("roi", bool), ("solid", bool)):
            a = getattr(self, name)
            if a is not None:
                self.check_shapes(**{name: a})
                object.__setattr__(self, name, _readonly(a, dtype))

    @classmethod
    def from_extent(cls, xmin, ymin, xmax, ymax, cell_size, mixing_depth, buffer=0.0, nx=None, ny=None, **kw):
        h = float(cell_size)
        lo_x, lo_y, hi_x, hi_y = xmin - buffer, ymin - buffer, xmax + buffer, ymax + buffer
        if (nx is None) != (ny is None):
            raise ValueError("give both nx and ny, or neither")
        if nx is None:
            x0, y0 = floor(lo_x / h) * h, floor(lo_y / h) * h
            nx, ny = ceil(round((hi_x - x0) / h, 9)), ceil(round((hi_y - y0) / h, 9))
        else:
            if nx * h < hi_x - lo_x or ny * h < hi_y - lo_y:
                raise ValueError(
                    f"nx={nx}, ny={ny} at {h} m square cells cover {nx * h} x {ny * h} m, "
                    f"less than the buffered extent {hi_x - lo_x} x {hi_y - lo_y} m"
                )
            x0, y0 = (lo_x + hi_x - nx * h) / 2, (lo_y + hi_y - ny * h) / 2
        return cls(x0=x0, y0=y0, h=h, nx=int(nx), ny=int(ny), mixing_depth=float(mixing_depth), **kw)

    @property
    def shape(self):
        return self.ny, self.nx

    @property
    def area(self):
        return self.h * self.h

    @property
    def volume(self):
        return self.area * self.mixing_depth

    @property
    def x_edges(self):
        return self.x0 + self.h * np.arange(self.nx + 1)

    @property
    def y_edges(self):
        return self.y0 + self.h * np.arange(self.ny + 1)

    @property
    def x_centers(self):
        return self.x0 + self.h * (np.arange(self.nx) + 0.5)

    @property
    def y_centers(self):
        return self.y0 + self.h * (np.arange(self.ny) + 0.5)

    @cached_property
    def active(self):
        return np.ones(self.shape, bool) if self.solid is None else ~self.solid

    @cached_property
    def open_faces(self):
        a = self.active
        ou = np.ones((self.ny, self.nx + 1), bool)
        ov = np.ones((self.ny + 1, self.nx), bool)
        ou[:, :-1] &= a
        ou[:, 1:] &= a
        ov[:-1] &= a
        ov[1:] &= a
        return ou, ov

    @cached_property
    def slope(self):
        if self.dem is None:
            return None
        gy, gx = np.gradient(self.dem, self.h)
        return np.hypot(gx, gy)

    @cached_property
    def lonlat(self):
        from pyproj import Transformer

        if self.crs is None:
            raise ValueError("grid has no CRS; lon/lat unavailable")
        x, y = self.cell_centers()
        return Transformer.from_crs(self.crs, "EPSG:4326", always_xy=True).transform(x, y)

    def cell_centers(self):
        return np.meshgrid(self.x_centers, self.y_centers)

    def face_coordinates(self):
        return {"u": np.meshgrid(self.x_edges, self.y_centers), "v": np.meshgrid(self.x_centers, self.y_edges)}

    def xy_to_cell(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        i = np.floor((x - self.x0) / self.h).astype(int)
        j = np.floor((y - self.y0) / self.h).astype(int)
        bad = (i < 0) | (i >= self.nx) | (j < 0) | (j >= self.ny)
        if bad.any():
            raise ValueError(f"points outside grid (x, y) = {list(zip(x[bad].tolist(), y[bad].tolist())) if x.ndim else (float(x), float(y))}")
        return j, i

    def lonlat_to_cell(self, lon, lat):
        from pyproj import Transformer

        if self.crs is None:
            raise ValueError("grid has no CRS; cannot locate lon/lat")
        return self.xy_to_cell(*Transformer.from_crs("EPSG:4326", self.crs, always_xy=True).transform(lon, lat))

    def locate_face(self, x, y, orientation):
        fx, fy = (x - self.x0) / self.h, (y - self.y0) / self.h
        if orientation == "u":
            j, i, nj, ni = floor(fy), round(fx), self.ny, self.nx + 1
        elif orientation == "v":
            j, i, nj, ni = round(fy), floor(fx), self.ny + 1, self.nx
        else:
            raise ValueError("orientation must be 'u' (west/east faces) or 'v' (south/north faces)")
        if not (0 <= j < nj and 0 <= i < ni):
            raise ValueError(f"({x}, {y}) has no {orientation} face on this grid")
        return j, i

    def check_shapes(self, **fields):
        expected = {"u": (self.ny, self.nx + 1), "v": (self.ny + 1, self.nx)}
        for name, a in fields.items():
            want = expected.get(name, self.shape)
            if np.shape(a) != want:
                raise ValueError(f"{name} has shape {np.shape(a)}, expected {want}")
