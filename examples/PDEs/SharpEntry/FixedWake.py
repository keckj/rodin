# Distributed under the Boost Software License, Version 1.0.
"""Steady open wake using the Z2 harmonic solver and wall rule."""

import csv
import sys

import numpy as np
from scipy.interpolate import CubicSpline

from Flow import bisect, curve, grid
from Meridian import D, N, line, polygon

pi = np.pi
h, radius, length, sigma, initial = map(float, sys.argv[1:6])
fixed = "free" not in sys.argv
target = np.sqrt(1 + sigma)
# Keep the half-step wall and wake nodes on the curved boundary.
growth = 0.5 * np.sqrt(h)
s = grid(length, h, growth, radius / 10) / length
angles = np.linspace(0, 1, 2 * int(np.ceil(pi / 3 / h)) + 1)
axis = -1 - grid(radius - 1, h, growth, radius / 10)
floor = line((radius, -radius), (0.0, -radius), 16)
side = line((radius, length), (radius, -radius), 32)
axis = np.column_stack((np.zeros(2 * len(axis) - 1), bisect(axis)[::-1]))


def shape(x):
    theta = x[0]
    z = -np.cos(theta) * (1 - s) + length * s
    r = np.r_[np.sin(theta), x[1:]]
    spline = CubicSpline(z, r, bc_type=((1, 1 / np.tan(theta)), "natural"))
    zz = bisect(z)
    return np.column_stack((spline(zz), zz))


def evaluate(x):
    wall = curve(angles * x[0], 1.0, False)
    f = shape(x)
    top = line(f[-1], (radius, length), 20)
    water, (b, a, up, far, bottom, _) = polygon(wall, f, top, side, floor, axis)
    water.constrain(np.r_[far.ids[:-1], bottom.ids])
    u = water.solve(water.x[water.fixed, 1], up.load(1.0, water.size))
    cp = 1 + sigma - b.slope(u) ** 2
    drag = cp * b.area * b.tr / pi
    # Momentum flux using independent derivatives on the open tank.
    # Subtract mass flux from axial momentum flux. The vertical side
    # has axial speed one and zero vertical normal.
    top_flux = -0.5 * np.sum(up.slope(u) ** 2 * up.area)
    reaction = water.K @ u
    m = np.zeros((len(bottom.ids),) * 2)
    for i, area in enumerate(bottom.area):
        m[2 * i : 2 * i + 3, 2 * i : 2 * i + 3] += (N * area) @ N.T
    vz = np.ones(len(bottom.ids))
    vz[1:] = np.linalg.solve(m[1:, 1:], -reaction[bottom.ids[1:]] - m[1:, 0])
    bottom_flux = -0.5 * np.sum(
        bottom.area
        * ((vz.reshape(-1)[np.arange(0, len(vz) - 1, 2)[:, None] + np.arange(3)] @ N) - 1) ** 2
    )
    momentum = -2 * (top_flux + bottom_flux) / pi + sigma * f[-1, 0] ** 2
    # The potential gain on the wake equals its arc times the prescribed speed.
    q = a.slope(u)
    e = q - target
    stats = {
        "drag": drag.sum(),
        "angle": np.rad2deg(x[0]),
        "residual": water.residual,
        "momentum": momentum,
        "peak": abs(e).max(),
        "rms": np.sqrt(np.mean(e**2)),
        "minCp": cp.min(),
        "minGap": (np.hypot(a.r, a.z) - 1).min(),
        "dofs": water.size,
        "outlet": f[-1, 0],
    }
    angle = np.degrees(np.arctan2(b.r, -b.z))
    stats.update(atMin=angle.ravel()[cp.argmin()], q0=q[0, 0], suction=drag[cp < 0].sum())
    np.savetxt(
        "wall.csv",
        np.column_stack([v.ravel() for v in (angle, cp, drag, b.slope(u))]),
        delimiter=",",
        header="angle,Cp,drag,q",
        comments="",
    )
    bins = np.floor(np.arctan2(b.r, -b.z) * 36 / pi).astype(int)
    rings = np.bincount(bins.ravel(), weights=drag.ravel(), minlength=36)
    # Shape derivative for slip. For prescribed speed the variation of the
    # normal Neumann data is the surface divergence of normal motion
    # times the tangent. Solve all directions with one factorization.
    delta = 1.0e-6
    change = np.stack([(shape(x + d) - f) / delta for d in delta * np.eye(len(x))])
    dr = change[:, :, 0][:, np.arange(0, len(f) - 1, 2)[:, None] + np.arange(3)]
    dz = change[:, :, 1][:, np.arange(0, len(f) - 1, 2)[:, None] + np.arange(3)]
    normal = -(dr @ N) * a.tz + (dz @ N) * a.tr
    rhs = np.zeros((water.size, len(x)))
    source = -normal * q * a.area / a.ds
    for j in range(3):
        rhs[a.i[:, j]] += (source @ D[j]).T
    rhs[a.ids[-1], -1] -= 2 * pi * f[-1, 0]
    du = np.zeros_like(rhs)
    du[water.free] = water.lu.solve(rhs[water.free])
    # At moving points add the material derivative of the potential
    # and subtract the change of arc length.

    t = np.linspace(0, 1, len(f))
    tangent = CubicSpline(t, f)(t, 1)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    dphi = du[a.ids].T + target * (change * tangent).sum(axis=2)
    dU = dphi[:, np.arange(0, len(f) - 1, 2)[:, None] + np.arange(3)] @ D
    derivative = (dU - q * ((dr @ D) * a.tr + (dz @ D) * a.tz)) / a.ds
    return stats, e, derivative.reshape(len(x), -1).T, rings, f, q


# Initial surface tangent to the sphere. The reference does not enter the solve.
theta = np.deg2rad(initial)
x = np.r_[theta, np.sin(theta) + np.log1p(s[1:] * (length + np.cos(theta))) / np.tan(theta)]
for k in range(40):
    stats, err, jac, rings, f, speed = evaluate(x)
    if k == 0:
        writer = csv.DictWriter(sys.stdout, fieldnames=["iteration", *stats])
        writer.writeheader()
    writer.writerow(dict(iteration=k, **stats))
    # The first column moves the contact. Leave it out for the measured ring.
    dx = np.zeros_like(x)
    j = int(fixed)
    dx[j:] = np.linalg.lstsq(jac[:, j:], -err.ravel(), rcond=1e-8)[0]
    if np.max(np.abs(dx)) < 0.00001:
        break
    x += min(0.65, 0.035 / max(abs(dx[0]), 1.0e-10)) * dx
np.savetxt("rings.csv", rings)
np.savetxt("surface.csv", f)
np.savetxt("speed.csv", speed)
