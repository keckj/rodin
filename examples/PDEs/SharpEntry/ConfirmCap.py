# Distributed under the Boost Software License, Version 1.0.
"""Integrate directly from raw samples to confirm the reported cap histories."""

import math
import csv
from pathlib import Path
import numpy as np
from CapRecords import save

r, m = 0.02964, 0.537
scale = m / (1000 * r**3)
root = Path("runs")


def rows(key):
    return list(csv.DictReader(open(f"out/z4-{key}.csv")))


def trace(case):
    path = root / case
    fields = "t d v J angle inner pmin stageMin dm dp de work tank".split()
    with (path / "history.csv").open() as source:
        header = next(source).strip().split(",")
    data = np.loadtxt(
        path / "history.csv",
        delimiter=",",
        skiprows=1,
        usecols=[header.index(k) for k in fields],
        ndmin=2,
    )
    args = (path / "args").read_text().split()
    if args[-1] != "-":
        parent = trace(Path(args[-1]).parent.relative_to(root))
        data = np.vstack((parent[:-1], data))
    return data


def displacement(t, sec, g, u):
    # acceleration is piecewise linear in physical time.
    G = 9.81 * r / u**2
    x = sec * u / r
    a = G * (1 - g)
    h = np.diff(x)
    v = np.r_[1, 1 + np.cumsum((a[:-1] + a[1:]) * h / 2)]
    d = np.r_[0, np.cumsum(v[:-1] * h + h * h * (2 * a[:-1] + a[1:]) / 6)]
    i = np.searchsorted(x, t, side="right") - 1
    ht = t - x[i]
    accel = np.interp(t, x, a)
    return d[i] + ht * v[i] + ht * ht * (2 * a[i] + accel) / 6, v[i] + ht * (a[i] + accel) / 2


def check():
    table = rows("table")
    budgets = rows("budgets")
    events = []
    for u, n in ((2, 5), (4, 9), (6, 13)):
        sec, g, _ = np.loadtxt(f"V{u}_rigid_R2964.csv", delimiter=",", skiprows=1).T
        k = 9.81 * r / u**2
        for tag, phase in (
            [("base", "capExtend")]
            if u != 6
            else [("base", "capExtend"), ("finer", "capLongest"), ("ultra", "capLongest")]
        ):
            case = f"{phase}/{u}-{tag}"
            t, d, v, j, angle, inner, pmin, stage, dm, dp, de, work, tank = trace(case).T
            assert np.all(np.diff(t) > 0)
            pin = np.where(inner > 0)[0][0]
            assert max(angle[:pin]) < math.degrees(math.asin(0.022225 / r))
            tc = np.interp(1 - math.sqrt(1 - (0.022225 / r) ** 2), d, t)
            end = min(n, math.floor(t[-1] * 5 + 1e-8)) / 5
            z, w = displacement(end, sec, g, u)
            ms = np.linspace(0, 1, 10001)
            depths, _ = displacement(ms, sec, g, u)
            measuredCross = np.interp(1 - math.sqrt(1 - (0.022225 / r) ** 2), depths, ms)
            events.append(
                dict(
                    U=u,
                    tag=tag,
                    end=end,
                    hit=t[pin],
                    nominalHeightCross=tc,
                    recordHeightCross=measuredCross,
                    endDepth=np.interp(end, t, d),
                    recordDepth=z,
                    endSpeed=np.interp(end, t, v),
                    recordSpeed=w,
                    dm=max(abs(dm[t <= end + 1e-10])),
                    dp=max(abs(dp[t <= end + 1e-10])),
                    de=max(abs(de[t <= end + 1e-10])),
                    low=min(stage[t <= end + 1e-10]),
                    postMin=min(pmin[(t <= end + 1e-10) & (inner > 0)]),
                )
            )
            for i in range(1, 1 + round(end * 5)):
                lft, rgt = (i - 1) / 5, i / 5
                zs, vs = displacement(lft, sec, g, u)
                ze, ve = displacement(rgt, sec, g, u)
                record = 10 / math.pi * scale * (vs - ve + k / 5)
                coeff = (
                    10
                    / math.pi
                    * scale
                    * ((1 if i == 1 else np.interp(lft, t, v)) - np.interp(rgt, t, v) + k / 5)
                )
                item = next(o for o in table if int(o["U"]) == u and int(o["bin"]) == i)
                assert abs(float(item["measured"]) - record) < 1e-10
                assert abs(float(item["L_" + tag]) - coeff) < 1e-9
                ab = next(
                    o for o in budgets if o["case"].endswith(f"/{u}-{tag}") and int(o["bin"]) == i
                )
                for error, field in [(dm, "endDm"), (dp, "endDp"), (de, "endDe")]:
                    assert abs(float(ab[field]) - np.interp(rgt, t, error)) < 1e-10
    save("motion", events)
    for o in events:
        print(o["U"], o["tag"], *[round(float(o[k]), 6) for k in list(o)[2:]])


if __name__ == "__main__":
    check()
