# Distributed under the Boost Software License, Version 1.0.
"""Rodin P2 triangles swept through linear azimuthal intervals."""

import numpy as np
from scipy.sparse import coo_matrix, block_diag, diags, csr_matrix
from scipy.sparse.linalg import splu
from Meridian import polygon, dx, dy, tensor, Trace


def factor(matrix):
    return splu(
        matrix.tocsc(),
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options={"SymmetricMode": True},
    )


class Volume:
    """An isoparametric section map. Angular differences are at fixed reference coordinates."""

    def __init__(self, sections, method="harmonic", full=False):
        self.m = m = len(sections)
        self.step = np.pi / (m - 1)
        self.weights = np.ones(m) / (m - 1)
        self.weights[[0, -1]] *= 0.5
        points = np.array([np.vstack([part[:-1] for part in sec]) for sec in sections])
        self.uniform = np.array_equal(points, np.broadcast_to(points[0], points.shape))
        self.modal = self.uniform and not full
        reference = sections[0] if self.uniform else [np.mean(p, axis=0) for p in zip(*sections)]
        if method == "front" and not self.uniform:
            reference = sections[0]
            method = "harmonic"
        if method == "rear" and not self.uniform:
            reference = sections[-1]
            method = "harmonic"
        tank, parts = polygon(*reference)
        self.n = n = tank.size
        self.cell = cell = tank.cell
        self.axis = parts[-1].ids
        self.x = x = np.broadcast_to(tank.x, (m, n, 2)).copy()
        self.residual = 0.0
        self.ratio = 1.0
        K = [tank.K] * m
        if not self.uniform:
            boundary = tank.boundary[:-1]
            count = tank.count
            b = len(boundary) // 2
            # Extend boundary displacements on the common linear triangulation.
            edges = tank.unique
            i, j = edges // count, edges % count
            length = np.linalg.norm(tank.x[i] - tank.x[j], axis=1)
            if method == "harmonic":
                a, c, e = tank.x[cell[:, :3]].transpose(1, 0, 2)
                u, v = c - a, e - a
                d = np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
                sides = tank.x[cell[:, [1, 2, 0]]] - tank.x[cell[:, [2, 0, 1]]]
                local = sides @ sides.transpose(0, 2, 1) / (2 * d[:, None, None])
                lap = coo_matrix(
                    (local.ravel(), (cell[:, :3].repeat(3), np.tile(cell[:, :3], 3).ravel())),
                    shape=(count, count),
                ).tocsr()
            else:
                weight = length ** (-float(method))
                lap = coo_matrix(
                    (
                        np.r_[weight, weight, -weight, -weight],
                        (np.r_[i, j, i, j], np.r_[i, j, j, i]),
                    ),
                    shape=(count, count),
                ).tocsr()
            diff = (points[:, ::2] - tank.x[:b]).transpose(1, 0, 2).reshape(b, -1)
            interior = factor(lap[b:, b:]).solve(-lap[b:, :b] @ diff)
            x[:, b:count] += interior.reshape(-1, m, 2).transpose(1, 0, 2)
            x[:, :b] = points[:, ::2]
            x[:, count:] = (x[:, i] + x[:, j]) / 2
            x[:, boundary] = points
            K = []
            for k, section in enumerate(x):
                r, z = section[cell].transpose(2, 0, 1)
                rx, ry, zx, zy = r @ dx, r @ dy, z @ dx, z @ dy
                det = rx * zy - ry * zx
                if det.min() <= 0 or r.min() < -1e-12:
                    raise ValueError(
                        f"folded section {k} det={det.min()} r={r.min()} cell={section[cell[det.min(axis=1).argmin()]]}"
                    )
                if k == 0:
                    first = det
                self.ratio = min(self.ratio, (det / first).min(), (first / det).min())
                metric = np.stack((ry**2 + zy**2, -rx * ry - zx * zy, rx**2 + zx**2), axis=2)
                metric *= (2 * np.pi * r / det)[:, :, None]
                local = metric.reshape(-1, 18) @ tensor
                K.append(
                    coo_matrix(
                        (local.ravel(), (cell.repeat(6), np.tile(cell, 6).ravel())), shape=(n, n)
                    ).tocsr()
                )
        self.K = K
        self.parts = (
            [[Trace(x[k], p.ids) for p in parts] for k in range(m)]
            if not self.uniform
            else [parts] * m
        )
        # Integrate the square of (phi_angle - X_angle.grad(phi)) / r.
        # Positive degree-two rule at the three side midpoints in each triangle.
        if self.uniform:
            r, z = tank.x[cell].transpose(2, 0, 1)
            det = (r @ dx) * (z @ dy) - (r @ dy) * (z @ dx)
            mass = np.pi / 3 * det[:, 3:] / np.maximum(r[:, 3:], 1e-30)
            mass[r[:, 3:] == 0] = 0
            self.mass = np.bincount(cell[:, 3:].ravel(), mass.ravel(), minlength=n)
            if self.modal:
                return
            from scipy.sparse import kron

            jump = diags([-np.ones(m - 1), np.ones(m - 1)], [0, 1], shape=(m - 1, m))
            angular = kron(jump.T @ jump, diags(self.mass)) / ((m - 1) * self.step**2)
        else:
            rows = []
            for k in range(m - 1):
                avg = (x[k] + x[k + 1]) / 2
                r, z = avg[cell].transpose(2, 0, 1)
                rx, ry, zx, zy = [v @ d[:, 3:] for v, d in [(r, dx), (r, dy), (z, dx), (z, dy)]]
                det = rx * zy - ry * zx
                if det.min() <= 0:
                    raise ValueError("folded between sections")
                delta = (x[k + 1] - x[k])[cell[:, 3:]]
                dr, dz = delta.transpose(2, 0, 1)
                a = ((zy * dr - ry * dz) / det)[..., None]
                b = ((rx * dz - zx * dr) / det)[..., None]
                correction = -0.5 * (a * dx[:, 3:].T + b * dy[:, 3:].T)
                identity = np.eye(6)[3:]
                values = np.concatenate((correction - identity, correction + identity), axis=2)
                mass = np.pi / 3 * det / np.maximum(r[:, 3:], 1e-30)
                mass[r[:, 3:] == 0] = 0
                values *= np.sqrt(mass[:, :, None] / (m - 1)) / self.step
                cols = np.column_stack((cell + n * k, cell + n * (k + 1)))
                rows.append(
                    csr_matrix(
                        (
                            values.ravel(),
                            cols.repeat(3, axis=0).ravel(),
                            np.arange(values.size // 12 + 1) * 12,
                        ),
                        shape=(len(cell) * 3, n * m),
                    )
                )
            from scipy.sparse import vstack

            grad = vstack(rows)
            angular = grad.T @ grad
        self.matrix = (block_diag([w * t for w, t in zip(self.weights, K)]) + angular).tocsr()
        index = np.arange(n * m).reshape(m, n)
        index[:, self.axis] = self.axis
        self.index = index.ravel()
        self.merge = csr_matrix(
            (np.ones(n * m), (self.index, np.arange(n * m))), shape=(m * n, m * n)
        )
        self.reduced = (self.merge @ self.matrix @ self.merge.T).tocsr()

    def apply(self, u):
        if self.modal:
            y = (self.K[0] @ u.T).T
            jump = np.diff(u, axis=0) * self.mass / ((self.m - 1) * self.step**2)
            y[:-1] -= jump / self.weights[:-1, None]
            y[1:] += jump / self.weights[1:, None]
            return y
        return (self.matrix @ u.ravel()).reshape(u.shape) / self.weights[:, None]

    def solve(self, fixed, values, load, extra=None):
        n, m = self.n, self.m
        u = np.zeros((m, n))
        u[:, fixed] = values
        if extra is not None:
            rows, cols, data = extra
            u[rows, cols] = data
            assert not self.modal
        rhs = load - self.apply(u)
        if self.modal:
            # Weighted cosine eigenvectors of the P1 angular stiffness with lumped mass.
            # A constant load has only the zero mode. Check against all rows after lifting.
            free = np.ones(n, bool)
            free[fixed] = False
            if np.all(rhs == rhs[0]):
                u[:, free] = factor(self.K[0][free][:, free]).solve(rhs[0, free])
            else:
                for ell in range(m):
                    v = np.cos(ell * self.step * np.arange(m))
                    use = free.copy()
                    if ell:
                        use[self.axis] = False
                    lam = (2 * np.sin(ell * self.step / 2) / self.step) ** 2
                    h = self.K[0] + diags(lam * self.mass)
                    b = (self.weights * v) @ rhs[:, use] / (self.weights @ v**2)
                    u[:, use] += v[:, None] * factor(h.tocsr()[use][:, use]).solve(b)
            check = self.apply(u) - load
            edge = self.weights @ check[:, self.axis]
            check[:, self.axis] = edge
            error = np.linalg.norm(check[:, free])
        else:
            free = np.zeros((m, n), bool)
            free.ravel()[self.index] = True
            free[:, fixed] = False
            if extra is not None:
                free[rows, cols] = False
            ids = np.flatnonzero(free)
            b = self.merge @ (self.weights[:, None] * rhs).ravel()
            answer = np.zeros(m * n)
            answer[ids] = factor(self.reduced[ids][:, ids]).solve(b[ids])
            u += answer[self.index].reshape(m, n)
            check = self.merge @ (self.weights[:, None] * (self.apply(u) - load)).ravel()
            error = np.linalg.norm(check[ids])
        self.residual = max(self.residual, error / max(1.0, np.linalg.norm(rhs)))
        if not error < 1e-7 * max(1.0, np.linalg.norm(rhs)):
            raise ArithmeticError(f"harmonic residual {error}")
        return u
