# Distributed under the Boost Software License, Version 1.0.
"""An atmospheric boundary extending to the last element before the cut."""

import numpy as np
from Pocket import Pocket


class Moving(Pocket):
    def __init__(self, m, count, smooth):
        self.theta = np.linspace(0, 1, 2 * count + 1)
        self.active = np.zeros((m, len(self.theta)), bool)
        self.value = np.zeros((*self.active.shape, 2))
        self.worst = 0.0
        self.collisions = 0
        self.smooth = smooth

    def collar(self, angle, gap):
        return angle[:, None] * self.theta[None, :]

    def expose(self, frame):
        # The only excluded DOF is the joint with the cut itself.
        frame["collar"] = len(self.theta) + 1
        pressure = frame["pressure"]
        frame["pressure"] = np.column_stack((pressure, np.zeros(len(pressure))))
        opened = super().expose(frame)
        frame["pressure"] = pressure
        if self.open:
            edge = self.active[:, -2] & ~self.active[:, -1]
            self.value[edge, -1, 1] = frame["trace"][edge, -1]
            self.active[edge, -1] = True
            return opened or edge.any()
        if self.active[:, -1].any():
            raise ValueError("outlet edge released")
        return opened

    def velocity(self, solver, vol, theta, phi, flux, W, wa):
        j, i = self.j, self.i
        if not len(i):
            return
        if i.min() < 2:
            raise ValueError("patch reaches the pole")
        wall = vol.parts[0][0]
        self.phi = phi[:, wall.ids]
        g = self.value[:, :, 0]
        angle = theta[j, i]
        r = 1 + g[j, i]
        st, ct = np.sin(angle), np.cos(angle)
        k = np.minimum(i + 1, theta.shape[1] - 1)
        d = theta[j, k] - theta[j, i - 1]
        gt = (g[j, k] - g[j, i - 1]) / d
        ft = (self.phi[j, k] - self.phi[j, i - 1]) / d
        self.transport = self.theta[i, None] * np.column_stack((gt, ft))
        chart = solver.derivative(theta)[j, i]
        ga = (solver.derivative(g)[j, i] - gt * chart) / (r * st)
        fa = (solver.derivative(self.phi)[j, i] - ft * chart) / (r * st)
        gt /= r
        ft /= r
        area = np.array([p[0].load(1.0, vol.n)[wall.ids] for p in vol.parts])

        def average(arr):
            return arr[j, i] + 0.5 * (arr[j, i - 1] + arr[j, k])

        Q = average(flux[:, wall.ids]) / average(area) * np.sqrt(1 + gt**2)
        edge = k == i
        if self.open == "extend" and edge.any():
            # Extrapolate the last interior average onto the free lip.
            Q[edge] = Q[np.flatnonzero(edge) - 1]
        speed = -Q + ga * wa[j]
        wt = W[j, 0] * ct + W[j, 1] * st
        wn = W[j, 0] * st - W[j, 1] * ct
        un = (speed + wn + gt * (ft - wt) + ga * (fa - wa[j])) / (1 + gt**2 + ga**2)
        ut = ft - gt * un
        ua = fa - ga * un
        gas = -0.5 * (un**2 + ut**2 + ua**2) - solver.G * vol.x[j, wall.ids[i], 1]
        self.advection = (ut - wt) / r - (ua - wa[j]) * chart / (st * r)

        def diffusion(data):
            return (
                (k > i)
                * (
                    (data[j, k] - data[j, i]) / np.maximum(theta[j, k] - theta[j, i], 1e-14)
                    - (data[j, i] - data[j, i - 1]) / (theta[j, i] - theta[j, i - 1])
                )
                / 2
            )

        self.diffusion = np.column_stack((diffusion(g), diffusion(self.phi)))
        self.rate = np.column_stack((speed, gas + un * (wn + speed) + ut * wt + ua * wa[j]))
        self.normalSpeed = np.zeros(len(theta))
        self.normalSpeed[j[edge]] = un[edge] - wn[edge]
        return j, wall.ids[i], gas

    def advance(self, old, dt, full, change):
        if len(self.i):
            self.rate += self.transport * change[self.j, None] / dt
            if self.upwind:
                # Limited first-order viscosity on the slip relative to the moving mesh.
                rel = self.advection - self.theta[self.i] * change[self.j] / dt
                self.rate += self.upwind * np.abs(rel[:, None]) * self.diffusion
        super().step(old, dt, full)
