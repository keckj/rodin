# Distributed under the Boost Software License, Version 1.0.
"""Integrate the published means and bound between-trial scatter with unknown covariance."""

import csv
from pathlib import Path
import numpy as np


def save(name, rows):
    with (Path("out") / f"z3-{name}.csv").open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def measures(u):
    sec, avg, sd = np.loadtxt(f"V{u}_rigid_R2223.csv", delimiter=",", skiprows=1).T
    scale = 0.578 * 9.81 * 2 / (1000 * np.pi * (0.02223 * u) ** 2)
    x = sec * u / 0.02223
    y = scale * avg
    assert x[0] == 0 and np.all(np.diff(x) > 0) and np.all(sd >= 0)

    # Integrate each linear hat, including partial end cells.
    def weights(a, b):
        dx = np.diff(x)
        left = np.maximum(0, (a - x[:-1]) / dx).clip(max=1)
        r = np.maximum(0, (b - x[:-1]) / dx).clip(max=1)
        w = (r - left) * dx / (b - a)
        right = (left + r) * w / 2
        return np.r_[w - right, 0] + np.r_[0, right]

    def value(a, b):
        if a < -1e-12 or b > x[-1] + 1e-12:
            return None
        w = weights(a, b)
        assert abs(sum(w) - 1) < 1e-10
        t = np.r_[a, x[(x > a) & (x < b)], b]
        assert abs(w @ y - np.trapezoid(np.interp(t, x, y), t) / (b - a)) < 1e-11
        return w @ y

    def envelope(a, b):
        # q=U_nominal/U. q^2 mean(q*a,q*b) is cubic between endpoint crossings.
        lo, hi = 1 / 1.025, 1 / 0.975
        if b * hi > x[-1]:
            return {}
        knots = np.unique(np.clip(np.r_[lo, hi, x / b, x / a if a else []], lo, hi))
        mid = (knots[1:] + knots[:-1]) / 2
        m = np.diff(y) / np.diff(x)
        c = y[:-1] - x[:-1] * m
        k = np.r_[0.0, np.cumsum(np.diff(x) * (y[:-1] + y[1:]) / 2)]
        h = k[:-1] - x[:-1] * (c + m * x[:-1] / 2)

        def poly(t):
            i = np.maximum(0, np.searchsorted(x, mid * t) - 1)
            return np.array([m[i] * t * t / 2, c[i] * t, h[i]])

        candidates = list(knots)
        for left, r, (p2, p1, p0) in zip(knots, knots[1:], (poly(b) - poly(a)).T):
            for z in np.roots([3 * p2, 2 * p1, p0]):
                if np.isreal(z) and left < z.real < r:
                    candidates.append(z.real)
        vs = [q * q * value(a * q, b * q) for q in candidates]
        return dict(speedLow=min(vs), speedHigh=max(vs))

    print(
        u,
        len(x),
        x[-1],
        scale,
        avg[0],
        sd[0],
        np.min(np.diff(sec)) * 1e6,
        np.max(np.diff(sec)) * 1e6,
    )
    rows = []
    for i in [*range(1, 1 + int(5 * x[-1])), "mean", "late"]:
        a, b = (0, 1) if i == "mean" else (0.5, 1) if i == "late" else ((i - 1) / 5, i / 5)
        v = value(a, b)
        w = weights(a, b)
        sample = 0.00005 * u / 0.02223
        item = dict(
            U=u,
            bin=i,
            left=a,
            right=b,
            L=v,
            sdUpper=w @ sd * scale,
            shiftEarlier=value(a - sample, b - sample),
            shiftLater=value(a + sample, b + sample),
            offsetPerG=scale,
            firstG=avg[0],
            firstSdG=sd[0],
            recordEnd=x[-1],
            **envelope(a, b),
        )
        rows.append(item)
        if i in range(1, 9):
            print(
                i,
                *(
                    round(item[k], 5) if k in item else "-"
                    for k in ("L", "sdUpper", "speedLow", "speedHigh")
                ),
                *(
                    round(item[k] - v, 5) if item[k] is not None else "-"
                    for k in ("shiftEarlier", "shiftLater")
                ),
            )
    return rows


if __name__ == "__main__":
    save("records", [r for u in range(2, 7) for r in measures(u)])
