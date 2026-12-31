# Distributed under the Boost Software License, Version 1.0.
"""Assemble the mapped Rodin H1 forms, sharing one factor across harmonic fields."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import triangle

tensor = np.loadtxt("Element.txt").reshape(18, 36)
barycentric = np.vstack((np.eye(3), (np.eye(3) + np.roll(np.eye(3), -1, axis=0)) / 2))


def derivative(d):
    return np.hstack(
        (
            (4 * barycentric - 1) * d,
            4 * (barycentric * np.roll(d, -1) + np.roll(barycentric, -1, axis=1) * d),
        )
    )


dx = derivative(np.array([-1, 1, 0])).T.copy()
dy = derivative(np.array([-1, 0, 1])).T.copy()
gauss, weights = np.polynomial.legendre.leggauss(4)
g = (gauss + 1) / 2
N = np.stack(((1 - g) * (1 - 2 * g), 4 * g * (1 - g), g * (2 * g - 1)))
D = np.stack((4 * g - 3, 4 - 8 * g, 4 * g - 1))
weights /= 2


class Trace:
    """Ordered quadratic panels, water to the right, outward normal to the left."""

    def __init__(self, x, ids):
        self.ids = ids
        self.i = np.stack((ids[:-1:2], ids[1::2], ids[2::2]), axis=1)
        r, z = x[self.i].T.swapaxes(1, 2)
        self.r, self.z = r @ N, z @ N
        dr, dz = r @ D, z @ D
        self.ds = np.hypot(dr, dz)
        self.tr, self.tz = dr / self.ds, dz / self.ds
        self.area = np.pi * weights * 2 * self.r * self.ds

    def load(self, f, size, basis=N):
        return np.bincount(self.i.ravel(), ((self.area * f) @ basis.T).ravel(), minlength=size)

    def slope(self, u):
        return (u[self.i] @ D) / self.ds


class Tank:
    """The boundary includes every vertex once. Boundary midpoints may be curved."""

    def __init__(self, corners, midpoints, options="", seeds=None):
        n = len(corners)
        seg = np.column_stack((np.arange(n), (np.arange(n) + 1) % n))
        if seeds is not None:
            corners = np.vstack((corners, seeds))
        m = triangle.triangulate(dict(vertices=corners, segments=seg), "pYQq29" + options)
        vertices, cells = m["vertices"], m["triangles"]
        if len(m["segments"]) != n:
            raise ValueError("split boundary")
        # Number edges by their unordered vertex pair. Preserve the polygon ordering.
        a = np.r_[cells.ravel(), seg[:, 0]]
        b = np.r_[np.roll(cells, -1, axis=1).ravel(), seg[:, 1]]
        count = len(vertices)
        key = np.minimum(a, b).astype(np.int64) * count + np.maximum(a, b)
        unique, inv = np.unique(key, return_inverse=True)
        mid = (vertices[unique // count] + vertices[unique % count]) / 2
        mid[inv[-n:]] = midpoints
        self.x = np.vstack((vertices, mid))
        self.size = len(self.x)
        self.boundary = np.r_[np.column_stack((np.arange(n), count + inv[-n:])).ravel(), 0]
        cell = np.column_stack((cells, count + inv[:-n].reshape(-1, 3)))
        r, z = self.x[cell].T.swapaxes(1, 2)
        rx, ry, zx, zy = r @ dx, r @ dy, z @ dx, z @ dy
        det = rx * zy - ry * zx
        if not det.min() > 0:
            import sys

            print("folded", self.x[cell[np.argmin(det.min(axis=1))]], file=sys.stderr)
            raise ValueError(f"folded mapping {det.min()}")
        metric = np.stack((ry * ry + zy * zy, -rx * ry - zx * zy, rx * rx + zx * zx), axis=2)
        metric *= (2 * np.pi * r / det)[:, :, None]
        local = metric.reshape(-1, 18) @ tensor
        self.K = coo_matrix(
            (local.ravel(), (np.repeat(cell, 6), np.tile(cell, (1, 6)).ravel())),
            shape=(self.size, self.size),
        ).tocsc()
        self.residual = 0.0

    def trace(self, start, end):
        return Trace(self.x, self.boundary[2 * start : 2 * end + 1])

    def constrain(self, fixed):
        self.fixed = fixed
        free = np.ones(self.size, bool)
        free[fixed] = False
        self.free = np.flatnonzero(free)
        self.lu = splu(
            self.K[self.free][:, self.free],
            permc_spec="MMD_AT_PLUS_A",
            diag_pivot_thresh=0,
            options={"SymmetricMode": True},
        )

    def solve(self, value, rhs=0.0):
        result = np.zeros(self.size)
        result[self.fixed] = value
        load = rhs - self.K @ result
        result[self.free] = self.lu.solve(load[self.free])
        err = (self.K @ result - rhs)[self.free]
        self.residual = max(self.residual, np.linalg.norm(err) / max(1.0, np.linalg.norm(load)))
        if not self.residual < 1.0e-7 or not np.isfinite(result).all():
            raise ArithmeticError("harmonic residual")
        return result


def polygon(*parts, options="", seeds=None):
    """Each part lists the vertices alternating with their quadratic midpoints."""
    points = np.vstack([p[:-1] for p in parts])
    tank = Tank(points[::2], points[1::2], options, seeds)
    edges = np.cumsum([0] + [len(p) // 2 for p in parts])
    return tank, [tank.trace(a, b) for a, b in zip(edges, edges[1:])]


def line(a, b, count):
    return np.linspace(a, b, 2 * count + 1)
