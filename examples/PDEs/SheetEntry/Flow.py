# Distributed under the Boost Software License, Version 1.0.
"""Mixed Eulerian-Lagrangian entry. All coordinates and potentials are in the lab."""

import numpy as np
from scipy.interpolate import CubicSpline

pi = np.pi


def arc(x):
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(x[:, :2], axis=0), axis=1))]


def grid(length, first, growth, cap):
    # Geometric progression until cap. Avoid vanishing terminal elements.
    k = max(0, int(np.ceil(np.log(cap / first) / np.log1p(growth))))
    s = np.expm1(np.arange(k + 1) * np.log1p(growth)) * (first / growth)
    if s[-1] < length:
        s = np.r_[s, s[-1] + cap * np.arange(1, 2 + int((length - s[-1]) / cap))]
    n = max(1, np.searchsorted((s[1:] + s[:-1]) / 2, length))
    return s[: n + 1] * (length / s[n])


def bisect(x):
    return np.interp(np.arange(2 * len(x) - 1) / 2, np.arange(len(x)), x)


def curve(theta, d, cylinder):
    return (
        np.stack((np.sin(theta), 1 - d - np.cos(theta)), axis=-1)
        if not cylinder
        else np.stack(
            (
                np.sin(np.minimum(theta, pi / 2)),
                1 - d - np.cos(np.minimum(theta, pi / 2)) + np.maximum(0.0, theta - pi / 2),
            ),
            axis=-1,
        )
    )


def project(x, d, cylinder):
    r, z = x[..., 0], x[..., 1] + d - 1
    theta, gap = np.arctan2(r, -z), np.hypot(r, z) - 1
    if cylinder:
        return np.where(z > 0, pi / 2 + z, theta), np.where(z > 0, r - 1, gap)
    return theta, gap


class Entry:
    def turnover(self, d):
        a = np.sqrt(3 * d)
        C = 1.5 / a
        k = a / (2 * pi**2 * C**2)
        mu = np.geomspace(np.tan(np.deg2rad(8.0) / 2), np.sqrt(self.width / k), 2000)
        xi = k * mu**2
        R = a + xi
        t = a / R
        z = R**2 * ((3 - 2 * t**2) * np.arcsin(t) - 3 * t * np.sqrt(1 - t * t)) / (3 * pi)
        blend = np.exp(-xi / a)
        # Match the leading outer square root and the local wall direction.
        X, Y = xi - k * (1 + 2 * np.log(mu)), k * (pi + 4 * mu)
        h = np.sqrt(1 - a * a)
        R += blend * (h * X + a * Y - xi)
        z += blend * (1 - d - h - d / 2 + a * X - h * Y + 4 * k * mu - a * xi)
        phi = 2 * k * C * np.log1p(a / xi)
        f = np.column_stack((R, z, phi))
        s = arc(f)
        end = np.interp(self.width, R[mu > 2], s[mu > 2])
        out = CubicSpline(s, f)(self.spacing(end, d, Y[0]))
        out[-1, 0] = self.width
        return out

    def spacing(self, length, d, gap):
        first = self.h * min(1.0, 12 * d**1.5, 10 * gap)
        if first < 1.0e-7:
            raise ValueError(f"gap {gap}")
        return grid(length, first, self.growth, self.width * self.h * 2)
