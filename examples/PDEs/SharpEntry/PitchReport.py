# Distributed under the Boost Software License, Version 1.0.
"""Check A over the S4 window and evaluate the old linear extrapolation."""

import csv
import os
import sys
from pathlib import Path

import numpy as np

os.environ["Z2"] = "."
from Reduce import history, write


def extent(start, end, h, uniform):
    while start < end:
        start += h
        if start >= uniform:
            h *= 1.16
    return start


def reduce(run):
    params = (run / "args").read_text().split()
    h, step = float(params[11]), float(params[15])
    original = Path("s4-input").read_text().split()
    assert h * 2 == float(params[12])
    assert all(params[k] == v for k, v in enumerate(original) if k not in (11, 12, 15))
    d = history(run / "history.csv")
    t = d["t"]
    dt = np.diff(t, prepend=0.0)
    assert int((run / "code").read_text()) == 0 and abs(t[-1] - 10) < 1e-8
    assert max(abs(dt - step)) < 1e-8
    force = 2 / np.pi * d["lift"] / dt
    rings = history(run / "rings.csv")
    bins = np.unique(rings["ring"]).astype(int)
    g = {k: v.reshape(len(t), len(bins)) for k, v in rings.items()}
    select = t > 7 + 1e-7
    submerged = t > 2 + 1e-7
    rear = bins >= 18
    check = max(np.max(abs(d[k])) for k in ("dm", "dx", "dz", "dE", "defect", "filmDefect"))
    work = np.diff(d["work"], prepend=0.0)
    independent = max(
        np.max(abs(e))
        for e in [
            work - d["wallP"] - d["wallF"],
            work - d["lift"],
            np.diff(d["projection"], prepend=0.0) - d["lossP"] - d["lossF"],
            np.diff(d["mixing"], prepend=0.0) - d["mixStep"],
            g["t"] - t[:, None],
            g["ring"] - bins,
            g["drag"].sum(axis=1) - force,
            g["lift"].sum(axis=1) - force,
            d["z"] + t - 1,
            d["vx"],
            d["vz"] + 1,
        ]
    )
    least = min(d[k].min() for k in ("lossP", "lossF", "mixStep"))

    def scaled(k):
        return d[k][select].sum() * 2 / (3 * np.pi)

    def angle(k):
        return np.degrees(np.arccos(np.clip(1 - d[k][select] / (2 * np.pi), -1, 1))).mean()

    units = [force[(t > i + 1e-7) & (t <= i + 1 + 1e-7)].mean() for i in [7, 8, 9]]
    D = scaled("lift")
    assert abs(D - np.mean(units)) < 1e-10
    front = g["drag"][select, :3].sum(axis=1).mean()
    row = {
        "source": "Z5",
        "run": run.name,
        "h": h,
        "dt": step,
        "nodes": int(d["nodes"][0]),
        "chart": extent(0, 2.4, h, 1.6),
        "radius": extent(1, 5, 2 * h, 1),
        "D": D,
        "D7": units[0],
        "D8": units[1],
        "D9": units[2],
        "Dspan": np.ptp(units),
        "Dsd": force[select].std(),
        "pressureDrag": scaled("wallP"),
        "filmDrag": scaled("wallF"),
        "tensile": g["tensile"][select].sum(axis=1).mean(),
        "maxPull": np.max(abs(g["tensile"])),
        "pressureLoss": scaled("lossP"),
        "filmLoss": scaled("lossF"),
        "mix": scaled("mixStep"),
        "active": angle("loaded"),
        "wet": angle("wet"),
        "front45": g["drag"][select, :9].sum(axis=1).mean(),
        "nosePerArea": np.pi * front / g["area"][0, :3].sum(),
        "edgeMaxAfter2": g["edge"][submerged].sum(axis=1).max(),
        "rearPressureAfter2": g["loaded"][submerged][:, rear].sum(axis=1).max(),
        "rearMaxAfter2": g["peak"][submerged][:, rear].max(),
        "balance": check,
        "workRingsMotion": independent,
        "minLoss": least,
        "over": d["over"].max(),
        "seconds": float((run / "seconds").read_text()),
    }
    row["pass"] = int(
        max(check, independent) < 1e-6
        and least >= -1e-9
        and row["over"] < 1e-7
        and row["Dspan"] <= 0.01
        and row["edgeMaxAfter2"] < 1e-8
        and row["rearPressureAfter2"] < 1e-8
    )
    return row


if __name__ == "__main__":
    with open("s4-table.csv") as f:
        source = list(csv.DictReader(f))
    rows = []
    for tag in ("coarse", "base", "fine"):
        x = next(r for r in source if r["run"] == "A-off-" + tag)
        keys = [
            "h",
            "dt",
            "nodes",
            "chart",
            "radius",
            "D",
            "Dspan",
            "Dsd",
            "pressureDrag",
            "filmDrag",
            "tensile",
            "mix",
            "active",
            "wet",
            "edgeMaxAfter2",
            "rearPressureAfter2",
            "rearMaxAfter2",
        ]
        rows.append(dict(source="S4", run=x["run"], **{k: float(x[k]) for k in keys}))
    cases = sorted(Path("runs/pitch").glob("*/code"))
    for path in cases:
        row = reduce(path.parent)
        print(row)
        if row["h"] == 0.06:
            assert abs(row["D"] - rows[2]["D"]) < 1e-10
        rows.append(row)
    if "partial" in sys.argv:
        sys.exit()
    assert len(cases) == 4 and all(r["pass"] for r in rows[3:])
    main = sorted(
        rows[:3] + [r for r in rows[3:] if r["dt"] == 0.0125 and r["h"] < 0.06],
        key=lambda r: -r["h"],
    )
    h, d = (np.array([r[k] for r in main]) for k in ("h", "D"))
    assert len(h) == 5
    slopes = np.diff(d) / np.diff(h)
    old = np.polyfit(h[:3], d[:3], 1)
    for r in rows:
        r["oldLine"] = np.polyval(old, r["h"])
        r["departure"] = r["D"] - r["oldLine"]
        r["excess"] = r["D"] - 0.309
    write("z5-pitch.csv", rows)
    fits = []
    for name, i, j, degree in [
        ("S4", 0, 3, 1),
        ("all", 0, 5, 1),
        ("last3", 2, 5, 1),
        ("last2", 3, 5, 1),
        ("curvature", 0, 5, 2),
    ]:
        coeff = np.polyfit(h[i:j], d[i:j], degree)
        residual = np.polyval(coeff, h[i:j]) - d[i:j]
        fits.append(
            {
                "subset": name,
                "intercept": coeff[-1],
                "linear": coeff[-2],
                "quadratic": coeff[0] if degree == 2 else None,
                "maxResidual": max(abs(residual)),
                "gap": coeff[-1] - 0.309,
                "fractionRemoved": (d[2] - coeff[-1]) / (d[2] - 0.309),
            }
        )
    print("slopes", slopes)
    print(fits)
    write("z5-fits.csv", fits)
