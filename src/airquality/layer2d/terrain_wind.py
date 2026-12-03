import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from tools.layer2d.boundary import face_depths

G = 9.80665


class TerrainAdjuster:
    def __init__(self, grid, H_limits, min_depth=10.0):
        if grid.dem is None:
            raise ValueError("terrain adjustment needs grid.dem")
        dem = np.asarray(grid.dem, float)
        self.dem = np.where(np.isfinite(dem), dem, np.nanmin(dem))
        self.grid, self.H_limits, self.min_depth = grid, H_limits, min_depth
        ny, nx = grid.shape
        idx = np.arange(ny * nx).reshape(ny, nx)
        ghost = -1
        pad_x = np.concatenate([np.full((ny, 1), ghost), idx, np.full((ny, 1), ghost)], axis=1)
        pad_y = np.concatenate([np.full((1, nx), ghost), idx, np.full((1, nx), ghost)], axis=0)
        self.faces_x = (pad_x[:, :-1], pad_x[:, 1:])
        self.faces_y = (pad_y[:-1], pad_y[1:])

    def depth(self, H, orography):
        lid = orography / G + np.clip(H, *self.H_limits)
        return np.maximum(lid - self.dem, self.min_depth)

    def _laplacian(self, weights):
        n = self.grid.nx * self.grid.ny
        rows, cols, vals = [], [], []
        for (a, b), w in zip((self.faces_x, self.faces_y), weights):
            a, b, w = a.ravel(), b.ravel(), w.ravel()
            both = (a >= 0) & (b >= 0)
            for p, q in ((a, b), (b, a)):
                inside = p >= 0
                rows += [p[inside], p[both]]
                cols += [p[inside], q[both]]
                vals += [-w[inside], w[both]]
        return coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsc()

    def __call__(self, u, v, knot):
        h, shape = self.grid.h, self.grid.shape
        D = self.depth(knot["mixing_depth"], knot["orography"])
        du, dv = (np.minimum(*pair) for pair in (_neighbours_x(D), _neighbours_y(D)))
        div = (du[:, 1:] * u[:, 1:] - du[:, :-1] * u[:, :-1] + dv[1:] * v[1:] - dv[:-1] * v[:-1]) / h
        phi = spsolve(self._laplacian((du / h**2, dv / h**2)), div.ravel()).reshape(shape)
        px = np.concatenate([np.zeros((shape[0], 1)), phi, np.zeros((shape[0], 1))], axis=1)
        py = np.concatenate([np.zeros((1, shape[1])), phi, np.zeros((1, shape[1]))], axis=0)
        ua, va = u - np.diff(px, axis=1) / h, v - np.diff(py, axis=0) / h
        hu, hv = face_depths(np.clip(knot["mixing_depth"], *self.H_limits), shape)
        return ua * np.minimum(1.0, du / hu), va * np.minimum(1.0, dv / hv)


def _neighbours_x(D):
    edge = np.concatenate([D[:, :1], D, D[:, -1:]], axis=1)
    return edge[:, :-1], edge[:, 1:]


def _neighbours_y(D):
    edge = np.concatenate([D[:1], D, D[-1:]], axis=0)
    return edge[:-1], edge[1:]
