# Distributed under the Boost Software License, Version 1.0.
"""Reintegrate midpoint impulses, audit the two budgets, retain all attempts."""

import csv
import os
from pathlib import Path
import numpy as np

root = Path(os.environ["Z2"])
output = root / "out"
M = 0.578 / (1000 * 0.02223**3)
features = ["L1", "L2", "L3", "L4", "L5", "mean", "peak", "late"]


def write(name, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (output / name).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def history(path):
    with path.open() as stream:
        header = next(stream).strip().split(",")
        data = np.loadtxt(stream, delimiter=",", ndmin=2)
    return dict(zip(header, data.T))


def summarize(row, x, prefix=None):
    if not len(x["t"]):
        return
    if prefix:
        assert abs(prefix["t"][-1] - x["t"][0]) < 1.0e-12
        for key in ("J", "d", "v", "work", "E", "P", "volume", "massOut"):
            assert abs(prefix[key][-1] - x[key][0]) < 1.0e-9, (row["id"], key)
        sub = x
        x = {k: np.r_[prefix[k][:-1], x[k]] for k in prefix}
    t, J = x["t"], x["J"]
    row.update(
        end=t[-1],
        steps=x["step"][-1],
        start=t[0],
        depth=x["d"][-1],
        V=x["v"][-1],
        pmin=x["pmin"].min(),
        warn=int(x["pmin"].min() < -99),
        vmax=x["vmax"].max(),
        linear=max(x["residual"]),
        minDt=min(x["dt"]),
        maxDt=max(x["dt"]),
        maxDofs=max(x["dofs"]),
        angleEnd=x["angle"][-1],
        maxGap=max(x["gap"]),
    )
    row.update(
        {k: x[k][-1] for k in ("J", "work", "tank", "massOut", "pOut", "eOut", "volume", "P", "E")}
    )
    if t[-1] < 0.2 - 1.0e-10 or t[0] > 0.02:
        row["accepted"] = 0
        return
    assert np.all(np.diff(t) > 0)
    # Independent balances from state and integrated loads, positive z upward.
    mass = x["volume"] - x["volume"][0] + x["massOut"]
    momentum = x["P"] - x["P"][0] + x["pOut"] + J - J[0] - x["tank"]
    energy = x["E"] - x["E"][0] + x["eOut"] - x["work"]
    for k, z in zip(["dm", "dp", "de"], [mass, momentum, energy]):
        assert np.max(abs(x[k] - z)) < 1.0e-10
        row[k] = np.max(abs(z))
    row["maxMassBackstep"] = max(0.0, -np.diff(x["massOut"]).min())
    row["massBackflow"] = -np.minimum(np.diff(x["massOut"]), 0.0).sum()
    row["pressImpulseError"] = np.max(
        abs(np.r_[0.0, np.cumsum(np.diff(t) * (x["force"][1:] + x["force"][:-1]) / 2)] - (J - J[0]))
    )
    if row.get("motion") in ("41", "61"):
        U = int(row["motion"][0])
        G = 9.81 * 0.02223 / U**2
        recoil = M * (1 + G * t - x["v"]) - J
        bodyWork = M * ((x["v"][0] ** 2 - x["v"] ** 2) / 2 + G * (x["d"] - x["d"][0])) - x["work"]
        row.update(recoil=np.max(abs(recoil)), bodyWork=np.max(abs(bodyWork)))
        assert row["recoil"] < 1.0e-8, (row["id"], row["recoil"], row["bodyWork"])
    row["ledger"] = int(
        row["dm"] < 0.01
        and row["dp"] < 0.02
        and row["de"] < 0.02
        and row["linear"] < 1.0e-7
        and np.all(np.isfinite(J))
    )
    row["accepted"] = int(row["eligible"] and row["ledger"])

    def impulse(r):
        r = np.asarray(r)
        return 2 / np.pi * np.where(r < t[0], J[0] * (r / t[0]) ** 1.5, np.interp(r, t, J))

    row["initialL1"] = J[0] * 10 / np.pi
    row["minTipMeanEarly"] = min(x["tip"][t <= 0.2])
    if not row["accepted"]:
        return
    row["L1"] = impulse(0.2) * 5
    if t[-1] < 1 - 1.0e-10:
        return
    bins = np.arange(6) / 5
    L = np.diff(impulse(bins)) * 5
    cand = np.clip(np.r_[0.0, t, t - 0.05], 0, 0.95)
    peak = np.max(impulse(cand + 0.05) - impulse(cand)) / 0.05
    row.update(dict(zip(features, [*L, impulse(1.0), peak, 2 * (impulse(1.0) - impulse(0.5))])))
    row["B"] = 0.0
    row["impulseNs"] = J[-1] * 1000 * 0.02223**3 * int(row["motion"][0])
    row["force45"] = max(abs(sub["past45"]))
    row["ringError"] = max(abs(sum(sub[f"ring{i}"] for i in range(36)) - sub["L"]))
    if max(sub["inner"]) > 0:
        k = np.nonzero(sub["inner"])[0][0]
        row.update(
            onset=sub["t"][k],
            releaseD=sub["d"][k],
            releaseAngle=sub["angle"][k],
            maxDetachedContact=max(sub["angle"][k:]),
        )
    for i, (left, right) in enumerate(zip(bins, bins[1:]), 1):
        for k, y in zip(["dm", "dp", "de"], [mass, momentum, energy]):
            row[f"{k}{i}"] = np.interp(right, t, y) - np.interp(left, t, y)
        if i >= 2:
            q = sub["t"]
            z = np.r_[left, q[(q > left) & (q < right)], right]

            def avg(k):
                return np.trapezoid(np.interp(z, q, sub[k]), z) / (right - left)

            item = dict(
                id=row["id"],
                bin=i,
                **{k: avg(k) for k in ("angle", "gap", "tension", "past45", "pole", "L")},
            )
            item["pmin"] = np.min(sub["pmin"][(q >= left) & (q <= right)])
            item.update({f"ring{i * 5}to{i * 5 + 5}": avg(f"ring{i}") for i in range(36)})
            angles.append(item)


def collect():
    table, cache = [], {}
    for stage in sorted(Path("runs").glob("*")):
        phase = stage.name
        for run in sorted(stage.glob(phase + "-*")):
            if not (run / "code").exists():
                continue
            fields = run.name.split("-")
            motion, tag = fields[1:3]
            full = phase.startswith(("radius", "retry"))
            law = fields[-1] if full else "common"
            base = "extra" if phase == "radiusD" else "prefix"
            code = int((run / "code").read_text())
            eligible = (
                not code and phase != "early" and not (phase == "radiusA" and law == "released")
            )
            row = dict(
                id=run.name,
                motion=motion,
                law=law,
                tag=tag,
                accepted=0,
                eligible=int(eligible),
                status=code,
                seconds=float((run / "seconds").read_text()),
                args=(run / "args").read_text(),
            )
            x = history(run / "history.csv")
            if phase in ("prefix", "extra"):
                cache[phase, motion, tag] = x
            prev = cache[base, motion, tag] if full else None
            summarize(row, x, prev)
            table.append(row)
    for path in sorted((root / "logs").glob("*.csv")):
        row = dict(
            id=path.stem, motion="60", law="pilot", eligible=0, accepted=0, status="development"
        )
        x = history(path)
        # Development suffixes lack a standalone ledger.
        row.update(end=x["t"][-1], start=x["t"][0], pmin=min(x["pmin"]), steps=len(x["t"]) - 1)
        if path.stem == "filter":
            row.update(earlyEstimate=10 * x["J"][-1] / np.pi)
        table.append(row)
    write("z2-table.csv", table)
    write("z2-angles.csv", angles)
    return table


if __name__ == "__main__":
    angles = []
    table = collect()
    print("attempts", len(table), "accepted", sum(x["accepted"] for x in table))
    for x in table:
        if x["eligible"] and not x["accepted"]:
            print("fail", x["id"], x.get("dm"), x.get("dp"), x.get("de"))
        if x.get("tag") == "0.025" and x.get("mean"):
            print(x["id"], *(round(x[k], 5) for k in features), x["pmin"])
    for k in (
        "dm",
        "dp",
        "de",
        "linear",
        "pressImpulseError",
        "massBackflow",
        "ringError",
        "bodyWork",
    ):
        print(k, max((x[k], x["id"]) for x in table if x["accepted"] and k in x))
    for k in ("pmin", "minTipMeanEarly"):
        print(k, min((x[k], x["id"]) for x in table if x["accepted"]))
