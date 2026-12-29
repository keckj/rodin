# Distributed under the Boost Software License, Version 1.0.
"""Integrate the published data without using Rodin outputs."""
import csv
import math
from pathlib import Path
import numpy as np


def bins(x, y):
    edges = np.linspace(0, 1, 6)
    assert x[0] <= 0 and x[-1] >= 1 and np.all(np.diff(x) > 0)
    for a, b in zip(edges, edges[1:]):
        z = np.r_[a, x[(x > a) & (x < b)], b]
        f = np.interp(z, x, y)
        yield np.dot(np.diff(z), f[:-1]+f[1:]) / (2*(b-a))


def table():
    data = Path("r1-ref")
    x, y = np.loadtxt(data/"shiffman_corrected_dmdx.csv", skiprows=1, delimiter=",").T
    yield "sphere", list(bins(x, y))
    for v in range(2, 7):
        t, a, sd = np.loadtxt(data/f"V{v}_rigid_R2223.csv", skiprows=1, delimiter=",").T
        r = .02223
        c = 2*.578*9.81/(1000*math.pi*r**2*v**2)
        yield f"rigid{v}", list(bins(v*t/r, a*c))
        yield f"sd{v}", list(bins(v*t/r, sd*c))
    if Path("Miloh.csv").exists():
        x, h, z = np.loadtxt("Miloh.csv", skiprows=1, delimiter=",").T
        a = math.radians(60)
        yield "oblique_B", list(bins(x, h*math.sin(2*a)))
        yield "oblique_L", list(bins(x, z*math.sin(a)**2-h*math.cos(a)**2))
        for name, f, lam in (("C1", h, .2732), ("C2", z, .51)):
            print(name, "integral vs (35)", np.mean(list(bins(x, f))), 2*lam/3)
        yield "half_B", list(bins(x, h*math.sin(2*a)/2))
        yield "half_L", list(bins(x, (z*math.sin(a)**2-h*math.cos(a)**2)/2))


with open("out/r1-reference.csv", "w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["source", "0-.2", ".2-.4", ".4-.6", ".6-.8", ".8-1", "mean"])
    for key, values in table():
        row = [key] + [round(y, 7) for y in values+[np.mean(values)]]
        writer.writerow(row)
        print(*row)
