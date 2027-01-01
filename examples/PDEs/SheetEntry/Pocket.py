# Distributed under the Boost Software License, Version 1.0.
"""An atmospheric patch can open inside contact while the rim stays wet."""

import numpy as np


class Pocket:
    """Fixed wall angles up to a collar at the moving cut. Store trace and normal gap."""

    def __init__(self, m, h, margin, smooth):
        self.smooth = smooth
        self.h = h
        self.margin = margin
        self.theta = np.arange(0, np.pi / 2, h / 2)
        self.active = np.zeros((m, len(self.theta)), bool)
        self.value = np.zeros((*self.active.shape, 2))
        self.worst = 0.0
        self.collisions = 0

    def collar(self, angle, gap):
        count = 2 * int((min(angle) - self.margin * max(gap)) / self.h)
        if count <= 0 or np.any(self.active[:, count - 1 :]):
            raise ValueError(f"pocket reaches moving collar theta={max(0, count) * self.h / 2}")
        return self.theta[: count + 1]

    def boundary(self, wall):
        j, i = np.nonzero(self.active)
        self.j, self.i = j, i
        return j, wall.ids[i], self.value[j, i, 1]

    def velocity(self, solver, vol, theta, phi, flux, W, wa):
        # At fixed spherical coordinates N points from the wall into water.
        j, i = self.j, self.i
        if len(i) == 0:
            return None
        b = vol.parts[0][0]
        if i.min() < 2:
            raise ValueError("the dry patch reaches the pole")
        g = self.value[:, :, 0]
        phiB = phi[:, b.ids]
        angle = theta[j, i]
        r = 1 + g[j, i]
        st, ct = np.sin(angle), np.cos(angle)
        dga = solver.derivative(g)[j, i] / (r * st)
        dfa = solver.derivative(phiB)[j, i] / (r * st)
        dgt = (g[j, i + 1] - g[j, i - 1]) / (self.h * r)
        dft = (phiB[j, i + 1] - phiB[j, i - 1]) / (self.h * r)
        area = np.array([p[0].load(1.0, vol.n)[b.ids] for p in vol.parts])
        if self.smooth:
            # Recover flux against linear hats, mixing face centres and vertices.
            def average(v):
                return v[j, i] + 0.5 * (v[j, i - 1] + v[j, i + 1])

            Q = average(flux[:, b.ids]) / average(area) * np.sqrt(1 + dgt**2)
            self.phi = phiB
        else:
            Q = flux[j, b.ids[i]] / area[j, i] * np.sqrt(1 + dgt**2)
        # Relative normal flux of water moving past the fixed meridian plane.
        gt = -Q + dga * wa[j]
        wt = W[j, 0] * ct + W[j, 1] * st
        wn = W[j, 0] * st - W[j, 1] * ct
        un = (gt + wn + dgt * (dft - wt) + dga * (dfa - wa[j])) / (1 + dgt**2 + dga**2)
        ut = dft - dgt * un
        ua = dfa - dga * un
        speed2 = un**2 + ut**2 + ua**2
        gas = -0.5 * speed2 - solver.G * vol.x[j, b.ids[i], 1]
        rate = gas + un * (wn + gt) + ut * wt + ua * wa[j]
        self.rate = np.column_stack((gt, rate))
        return j, b.ids[i], gas

    def expose(self, frame):
        p = frame["pressure"]
        phi = frame["trace"]
        allowed = frame["collar"] // 2
        new = False
        for j in np.flatnonzero(p[:, :-1].min(axis=1) < 0.0):
            for lo, hi in np.flatnonzero(np.diff(np.r_[False, p[j, :-1] < 0, False])).reshape(
                -1, 2
            ):
                if hi - lo < 3 and not self.active[j, max(0, 2 * lo - 2) : 2 * hi + 3].any():
                    continue
                if lo == 0 or hi >= allowed:
                    raise ValueError(
                        f"negative band leaves patch chart {j} panels {lo}..{hi}, collar {allowed}"
                    )
                # Keep the endpoints in contact, free the interior P2 nodes.
                lower = 2 * lo + 1
                upper = 2 * hi
                if self.smooth:
                    lower -= int(self.active[j, lower - 2])
                    upper += int(upper + 1 < self.active.shape[1] and self.active[j, upper + 1])
                ids = np.arange(lower, upper)
                ids = ids[~self.active[j, ids]]
                if ids.size:
                    self.value[j, ids, 1] = phi[j, ids]
                    self.active[j, ids] = True
                    new = True
        return new

    def step(self, old, dt, full):
        j, i = self.j, self.i
        if not len(i):
            return
        self.value[j, i] = old[j, i] + dt * self.rate
        if full and self.smooth:
            count = self.phi.shape[1]
            active = self.active[:, :count]
            valid = (i >= 2) & (i + 2 < count)
            a, b = j[valid], i[valid]
            y = self.value[:, :count].copy()
            y[:, :, 1] = np.where(active, y[:, :, 1], self.phi)
            # Do not change the trace at the moving contact ends.
            inside = active[a, b - 2] & active[a, b + 2] & active[a, b - 1] & active[a, b + 1]
            a, b = a[inside], b[inside]
            self.value[a, b] -= (self.smooth / 16) * np.diff(y, n=4, axis=1)[a, b - 2]
        overlap = self.value[j, i, 0] < 0.0
        self.worst = min(self.worst, np.min(self.value[j, i, 0]))
        if self.worst < -1e-4:
            raise ArithmeticError(f"pocket intrusion {self.worst}")
        self.value[j[overlap], i[overlap], 0] = 0.0
        if full:
            if self.smooth:
                overlap &= ~(
                    self.active[j, i - 1]
                    & self.active[j, np.minimum(i + 1, self.active.shape[1] - 1)]
                )
            self.active[j[overlap], i[overlap]] = False
            self.collisions += overlap.sum()
        if self.linear:
            # One independent normal displacement per vertex. Keep the sphere curvature.
            odd = (i % 2) == 1
            a, b = j[odd], i[odd]
            self.value[a, b, 0] = 0.5 * (self.value[a, b - 1, 0] + self.value[a, b + 1, 0])
            if full:
                self.active[a, b] = (self.value[a, b, 0] > 0.0) | self.active[a, b]
