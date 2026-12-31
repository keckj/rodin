# Distributed under the Boost Software License, Version 1.0.
"""Full sphere, hydrostatic half sphere and a linear finite-depth cylinder mode."""

import numpy as np
from scipy.special import j0, jn_zeros
from Meridian import polygon, line, N


def dipole(n, rest=False):
    a = np.linspace(0, np.pi / (2 if rest else 1), (2 if rest else 4) * n + 1)
    wall = np.column_stack((np.sin(a), -np.cos(a)))
    wall[0] = (0, -1)
    wall[-1] = (1, 0) if rest else (0, 1)
    far = 6 * wall[::-1]
    axial = np.geomspace(1, 6, 2 * n + 1)
    axial[1::2] = 0.5 * (axial[::2][:-1] + axial[2::2])
    water, (body, top, outer, _) = polygon(
        wall,
        axial[:, None] * wall[-1],
        far,
        axial[::-1, None] * wall[0],
        seeds=(axial[2:-1:2, None, None] * wall[2:-1:2]).reshape(-1, 2),
    )
    nz = body.tr
    load = body.load(nz, water.size)
    if rest:
        water.constrain(top.ids)
        phi = water.solve(0.0, 0 * load)
        rate = water.solve(-0.01 * top.z[0, 0])
        p = -rate[body.i] @ N - 0.01 * body.z
        # Impulsive acceleration from rest, with a planar equipotential lid.
        chi = water.solve(0.0, -load)
        force = -chi @ load
        bottom = np.sum((chi[outer.i] @ N) * outer.tr * outer.area)
        impulse = water.x[:, 1] @ (water.K @ chi) + force - bottom
        work = chi @ (water.K @ chi) - force
        print("budget", n, force, impulse, work)
        assert abs(impulse) < 1.0e-5 * (10 / n) ** 2 and abs(work) < 1.0e-9
        return np.max(abs(phi)), np.sum(p * nz * body.area) / 0.01 - 2 * np.pi / 3
    water.constrain(outer.ids)
    u = water.solve(water.x[outer.ids, 1] / (2 * 6**3), -load)
    mass = -load @ u
    cp = 1 - (body.slope(u) + body.tz) ** 2
    drag = np.sum(cp * nz * body.area) / np.pi
    return mass - 2 * np.pi / 3, np.max(abs(cp - 1 + 2.25 * body.r**2)), drag, water.residual


def wave(n):
    k = jn_zeros(1, 1)[0]
    omega = np.sqrt(k * np.tanh(k))
    p = [(0, 0), (1, 0), (1, -1), (0, -1), (0, 0)]
    w, (fs, *_) = polygon(*(line(a, b, n) for a, b in zip(p, p[1:])), options=f"a{0.6 / n**2:.10f}")
    w.constrain(fs.ids)
    # Consistent surface mass and discrete Dirichlet-to-Neumann map.
    M = np.column_stack(
        [
            fs.load(e[fs.i] @ N, w.size)[fs.ids]
            for e in (np.bincount([i], minlength=w.size) for i in fs.ids)
        ]
    )
    S = np.column_stack([(w.K @ w.solve(e))[fs.ids] for e in np.eye(len(fs.ids))])
    A = np.linalg.solve(M, S)
    x = j0(k * w.x[fs.ids, 0])
    eta, psi = x.copy(), x * 0.0
    energy = eta @ M @ eta

    def rhs(y):
        return np.array([A @ y[1], -y[0]])

    # Integrate ten periods. Track the argument of the projected mode.
    steps = 400 * n
    dt = 20 * np.pi / (steps * omega)
    drift = 0.0
    phase = []
    y = np.array([eta, psi])
    for step in range(steps + 1):
        eta, psi = y
        phase.append(np.angle((eta - 1j * omega * psi) @ M @ x))
        drift = max(drift, abs((eta @ M @ eta + psi @ S @ psi) / energy - 1))
        a = rhs(y)
        b = rhs(y + dt * a / 2)
        c = rhs(y + dt * b / 2)
        d = rhs(y + dt * c)
        y = y + dt * (a + 2 * b + 2 * c + d) / 6
    return omega, np.unwrap(phase)[-1] / (20 * np.pi) - 1, drift


if __name__ == "__main__":
    for n in (10, 20, 40, 80):
        print("dipole", n, *dipole(n))
        print("rest", n, *dipole(n, True))
    for n in (4, 8, 16, 32):
        print("wave", n, *wave(n))
