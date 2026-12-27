# Distributed under the Boost Software License, Version 1.0.
"""Linear deep-water unilateral impact, independent of the volume solver.

Run as python3 Release.py sphere|vertical|parabola points_per_R steps_per_bin box_R
in an empty directory. Time is scaled by R/V. Each output bin spans 0.1 ms.
"""
import csv
import sys
import time
import numpy as np
from scipy.fft import rfft2, irfft2
from Oblique import R, V, q, unit


def solve(shape, resolution, steps, width):
    """Advance surface height and vertical velocity on a fixed lab grid."""
    assert shape in ('sphere', 'parabola', 'vertical')
    assert width >= 6 and resolution > 0 and steps > 0
    start = time.perf_counter()
    speed = 0 if shape == 'vertical' else q
    dt = .0001 * V / (R * steps)
    dx = 1 / resolution
    n = resolution * width
    x0 = (np.arange(n) - n // 2) * dx + .5
    y2 = ((np.arange(n) - n // 2) * dx)[:, None] ** 2

    # Discrete square root of the negative horizontal Laplacian.
    k = (2 * np.sin(np.pi * np.arange(n) / n) / dx) ** 2
    symbol = np.sqrt(k[:, None] + k[:n // 2 + 1])
    def normal(p):
        return irfft2(symbol * rfft2(p), s=p.shape)

    # Accelerated projection onto the nonnegative cone. The rate parameter
    # affects the cost only. Check the actual projected residual on exit.
    step = dx / np.sqrt(8)
    beta = (1 - np.sqrt(step)) / (1 + np.sqrt(step))
    w = np.zeros((n, n))
    height = np.zeros_like(w)
    impulse = np.zeros_like(w)
    total = np.zeros(3)
    for j in range(1, 16):
        old = total.copy()
        residual = radius = iterations = 0
        rear, front = np.inf, -np.inf
        for i in range(1, steps + 1):
            t = ((j - 1) * steps + i) * dt
            x = x0 - speed * t
            r2 = y2 + x*x
            if shape == 'parabola':
                target = r2 / 2 - t
            else:
                target = np.where(r2 < 1, 1 - np.sqrt(np.maximum(0, 1-r2)) - t, np.inf)
            # P >= 0, A P >= rhs, P*(A P - rhs) = 0 for A = |D|.
            rhs = w + (height - target) / dt
            trial = impulse
            for it in range(1, 2001):
                projected = np.maximum(0, trial + step * (rhs - normal(trial)))
                if it % 10 == 0:
                    response = normal(projected)
                    error = np.max(np.abs(np.maximum(-projected / step, rhs - response))) * dt
                    if error < 1.e-9:
                        impulse = projected
                        break
                trial = projected + beta * (projected - impulse)
                impulse = projected
            else:
                raise ArithmeticError('Unresolved surface contact')
            iterations += it
            residual = max(residual, error)
            w -= response
            height += dt * w
            rows, cols = np.nonzero(impulse)
            if not rows.size:
                continue
            weights = impulse[rows, cols] * dx**2 * unit
            u, v2 = x[cols], y2[rows, 0]
            rear = min(rear, u.min())
            front = max(front, u.max())
            radius = max(radius, np.sqrt(np.max(r2[rows, cols])))
            if shape == 'parabola':
                slope = point = u
            else:
                # Compare a cell-averaged derivative and point samples.
                def depth(offset):
                    return np.sqrt(np.maximum(0, 1 - v2 - (u + offset)**2))
                slope = (depth(-dx/2) - depth(dx/2)) / dx
                point = u / np.sqrt(1 - r2[rows, cols])
            total += [-weights @ slope, weights.sum(), -weights @ point]
        ix, iz, point = total
        yield dict(shape=shape, n=resolution, steps=steps, box=width, ms=j/10,
                   Ix_Ns=ix, Iz_Ns=iz, tilt=np.degrees(np.arctan2(-ix, iz)),
                   dIx_Ns=ix-old[0], dIz_Ns=iz-old[1], pointIx_Ns=point,
                   pointTilt=np.degrees(np.arctan2(-point, iz)),
                   rear_mm=rear * R * 1000 if np.isfinite(rear) else "",
                   front_mm=front * R * 1000 if np.isfinite(front) else "",
                   maxR=radius, residual=residual, iterations=iterations,
                   wall=time.perf_counter()-start)


if __name__ == '__main__':
    with open('release.csv', 'w') as stream:
        for record in solve(sys.argv[1], *map(int, sys.argv[2:])):
            if record['ms'] == .1:
                out = csv.DictWriter(stream, fieldnames=record)
                out.writeheader()
            out.writerow(record)
            stream.flush()
