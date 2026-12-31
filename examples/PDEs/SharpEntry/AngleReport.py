# Distributed under the Boost Software License, Version 1.0.
"""Integrate measured fifths only while both force routes and budgets are available."""

import csv
import os
import sys
from pathlib import Path

import numpy as np

from Angle import layer, limit

os.environ["Z2"] = "."
from Reduce import M, history, write

with open("code/z3-records.csv") as data_file:
    records = {(int(r["U"]), r["bin"]): r for r in csv.DictReader(data_file)}
for u in range(2, 7):
    records[u, "peak"] = {"L": 1.05, "left": 0, "right": 1}
attempts, budgets, scores = [], [], {}


def limits(key, measured):
    if key == "mean":
        return 0.15 * measured, None
    if key in ("late", "peak"):
        return 0.25 * measured, 0.125 * measured
    return max(0.08, 0.2 * measured), max(0.05, 0.1 * measured)


def point(y, target, tol):
    if y is None:
        return "missing"
    return "pass" if abs(y - target) <= tol else "low" if y < target else "high"


def reduce(run):
    speed, tag, law, offset = (run / "args").read_text().split()
    u, off = int(speed), int(offset)
    known = list((run / "log").read_text().splitlines())
    re = 0.04446 * u / 1e-6
    row = {
        "case": run.name,
        "law": law,
        "U": u,
        "tag": tag,
        "offset": off,
        "Re": re,
        "request": limit(re) + off if law == "M" else None,
        "seconds": float((run / "seconds").read_text()),
        "rc": int((run / "code").read_text()),
        "stop": known[-1] if known else "endpoint",
    }
    attempts.append(row)
    out = scores[law, u, off, tag] = {}
    if not (run / "history.csv").stat().st_size:
        return
    with (run / "history.csv").open() as f:
        names = next(f).strip().split(",")
        options = {
            names.index(k): lambda s: float(s or "nan")
            for k in ("limit", "first", "minLambda", "startCut", "patchRatio")
        }
        data = np.loadtxt(f, delimiter=",", converters=options, ndmin=2)
    x = dict(zip(names, data.T, strict=True))
    t = x["t"]
    assert np.all(np.diff(t) > 0)
    J, W, C = x["J"], x["work"], x["tank"]
    vol = x["volume"] + x["massOut"]
    P = x["P"] + x["pOut"]
    E = x["E"] + x["eOut"]
    err = [vol - vol[0], P - P[0] + J - J[0] - C, E - E[0] - W]
    for k, z in zip(["dm", "dp", "de"], err):
        assert np.max(abs(x[k] - z)) < 1e-9
    G = 9.81 * 0.02223 / u**2
    v = x["v"]
    recoil = M * (1 + G * t - v) - J
    body = M * ((v[0] ** 2 - v**2) / 2 + G * (x["d"] - x["d"][0])) - W
    ring = sum(x[f"ring{i}"] for i in range(36)) - x["L"]
    pressure = x["force"]
    trap = np.r_[0, np.cumsum(np.diff(t) * (pressure[:-1] + pressure[1:]) / 2)]
    valid = np.all(abs(np.array(err).T) < [0.01, 0.02, 0.02], axis=1)
    valid &= (x["stageResidual"] < 1e-7) & (abs(recoil) < 1e-8) & (x["clearance"] >= -1e-4)
    valid &= np.isfinite(J)
    ok = slice(0, next(iter(np.flatnonzero(~valid)), len(t)))
    if not ok.stop:
        raise ValueError(run)
    end = t[ok][-1]
    row.update(
        end=t[-1],
        usable=end,
        steps=x["step"][-1],
        bins=int(5 * end + 1e-9),
        lastAngle=x["angle"][ok][-1],
        minKPa=min(x["stageMin"][ok]),
        pressureWarning=int(min(x["stageMin"][ok]) < -99),
        residual=max(x["stageResidual"][ok]),
        clearance=min(x["clearance"][ok]),
        recoil=max(abs(recoil[ok])),
        body=max(abs(body[ok])),
        ring=max(abs(ring[ok])),
        trap=max(abs(trap - J + J[0])[ok]),
        maxPast45=max(abs(x["past45"][ok])),
        **{k: max(abs(x[k][ok])) for k in ("dm", "dp", "de")},
    )
    first = np.flatnonzero(np.isfinite(x["first"]))
    if len(first):
        row.update(available=x["first"][first[0]])
    idx = np.flatnonzero(x["inner"] > 0)
    if len(idx):
        i = idx[0]
        p = history(run / "onset.csv")
        s = (p["left"] + p["right"]) / 2
        if law == "T":
            values = layer(s, p["slip"])
            angle = np.degrees(s[np.flatnonzero(values <= -0.09)[0]])
        else:
            angle = row["request"]
        j = np.searchsorted(np.degrees(p["left"]), angle)
        assert abs(angle - x["limit"][i]) < 1e-9
        assert abs(np.degrees(p["left"][j]) - x["angle"][i]) < 1e-8
        assert np.max(p["pressure"][j:-1]) < 0 and len(s) - 1 - j == x["patchPanels"][i] >= 3
        assert x["patchRatio"][i] >= 2
        row.update(
            onset=t[i],
            onsetLimit=angle,
            cut=x["startCut"][i],
            initial=x["angle"][i],
            panels=int(x["patchPanels"][i]),
            ratio=x["patchRatio"][i],
            postMin=min(x["pmin"][i:]),
            lastWet=max(x["angle"][i:]),
        )
    if (run / "opening.csv").exists():
        gap = history(run / "opening.csv")["gap"]
        row.update(firstGapMin=min(gap[1:-1]), firstGapMax=max(gap[1:-1]), firstGapTip=gap[-1])
    if (run / "collision.csv").exists():
        gap = history(run / "collision.csv")["gap"]
        assert gap[-1] <= 0
        row.update(
            gapMin=min(gap[1:-1]),
            gapMax=max(gap[1:-1]),
            gapTip=gap[-1],
            outward=int(sum(gap[1:-1] > 0)),
            interior=len(gap) - 2,
        )
    if law == "T":
        row.update(
            minLambda=np.nanmin(x["minLambda"]),
            crossings=sum(np.isfinite(x["limit"]) & (x["inner"] == 0)),
        )

    def impulse(a):
        return 2 / np.pi * np.where(a < t[0], J[0] * (a / t[0]) ** 1.5, np.interp(a, t, J))

    for k in range(1, row["bins"] + 1):
        a, b = (k - 1) / 5, k / 5
        out[str(k)] = 5 * (impulse(b) - impulse(a))

        def delta(f, a=a, b=b):
            return np.interp(b, t, f) - np.interp(a, t, f)

        budgets.append(
            {
                "case": run.name,
                "bin": k,
                "L": out[str(k)],
                "wetEnd": np.interp(b, t, x["angle"]),
                "force": delta(J),
                "byMomentum": delta(C) - delta(P),
                "work": delta(W),
                "byEnergy": delta(E),
                "dm": delta(err[0]),
                "dp": delta(err[1]),
                "de": delta(err[2]),
                "tension": delta(
                    np.r_[0, np.cumsum(np.diff(t) * (x["tension"][1:] + x["tension"][:-1]) / 2)]
                )
                * 5,
            }
        )
    if end >= 1 - 1e-10:
        cand = np.clip(np.r_[0.0, t, t - 0.05], 0, 0.95)
        out.update(
            mean=impulse(1.0),
            late=2 * (impulse(1.0) - impulse(0.5)),
            peak=max(impulse(cand + 0.05) - impulse(cand)) / 0.05,
        )
        row["angle1"] = np.interp(1.0, t, x["angle"])
        row["max45through1"] = max(abs(x["past45"][t <= 1 + 1e-10]))
        row["five"] = sum(
            point(
                out[str(k)],
                float(records[u, str(k)]["L"]),
                limits(str(k), float(records[u, str(k)]["L"]))[0],
            )
            == "pass"
            for k in range(1, 6)
        )
    row.update(out)


def table():
    for law in ("M", "T"):
        for (u, key), ref in records.items():
            if (law, u, 0, "base") not in scores or (key in ("late", "peak") and u != 4):
                continue
            target = float(ref["L"])
            tol, bound = limits(key, target)

            def get(off=0, tag="base", law=law, u=u, key=key):
                return scores.get((law, u, off, tag), {}).get(key)

            y = get()
            tags = ["mid", "fine", "step", "slow", "wide", "start", "cut", "coarse"]
            missing = [tag for tag in tags[:-1] if get(tag=tag) is None]
            shifts = {
                tag: get(tag=tag) - y if y is not None and get(tag=tag) is not None else None
                for tag in tags
            }

            def change(names, shifts=shifts):
                return max(abs(shifts[k] or 0.0) for k in names.split())

            worst = max(change("mid fine"), change("step slow"), change("wide"))
            variation = sum(
                change(names) for names in ["mid fine", "step slow", "wide", "start", "cut"]
            )
            result = point(y, target, tol)
            marginal = y is not None and abs(abs(y - target) - tol) <= variation
            resolved = y is not None and not missing and (bound is None or worst <= bound)
            verdict = (
                "missing"
                if y is None
                else "incomplete"
                if not resolved
                else "marginal"
                if marginal
                else result
            )
            row = dict(
                U=u,
                law=law,
                bin=key,
                left=ref["left"],
                right=ref["right"],
                measured=target,
                sdUpper=ref.get("sdUpper"),
                tolerance=tol,
                computed=y,
                error=y - target if y is not None else None,
                point=result,
                verdict=verdict,
                lastBound=bound,
                changeMax=worst if y is not None else None,
                variation=variation if y is not None else None,
                missing=" ".join(missing),
                **{"d" + k: v for k, v in shifts.items()},
            )
            finer = get(tag="finer")
            if finer is not None and y is not None:
                row["dfiner"] = finer - y
                if get(tag="fine") is not None:
                    row["lastFine"] = finer - get(tag="fine")
            if get(tag="tank") is not None and get(tag="fine") is not None:
                row["tankFine"] = get(tag="tank") - get(tag="fine")
            if law == "M":
                row.update(
                    bath=get(tag="bath"),
                    bathFine=get(tag="bathFine"),
                    intermediate=get(tag="intermediate"),
                    short=get(tag="short"),
                )
                vals = {f"L{j:+}": get(j) for j in range(-3, 4)}
                valid = [v for v in vals.values() if v is not None]
                row.update(
                    nAngle=len(valid),
                    minimum=min(valid, default=None),
                    maximum=max(valid, default=None),
                    hits=sum(point(v, target, tol) == "pass" for v in valid),
                    **vals,
                )
                bath = {f"B{j:+}": get(j, "bath") for j in range(-3, 4)}
                present = [v for v in bath.values() if v is not None]
                row.update(
                    nBath=len(present),
                    bathMin=min(present, default=None),
                    bathMax=max(present, default=None),
                    bathHits=sum(point(v, target, tol) == "pass" for v in present),
                    **bath,
                )
            yield row


def endpoints():
    for (u, key), ref in records.items():
        if key in ("late", "peak") and u != 4:
            continue
        target = float(ref["L"])
        tol, _bound = limits(key, target)
        for offset in (-3, 3):
            values = {
                tag: entry.get(key)
                for (law, speed, off, tag), entry in scores.items()
                if law == "M" and speed == u and off == offset and tag not in ("diagnose", "trace")
            }
            valid = [x for x in values.values() if x is not None]
            if not valid:
                continue
            yield dict(
                U=u,
                bin=key,
                offset=offset,
                target=target,
                band=tol,
                minimum=min(valid),
                maximum=max(valid),
                n=len(valid),
                low=sum(x < target - tol for x in valid),
                high=sum(x > target + tol for x in valid),
                **values,
            )


if __name__ == "__main__":
    for phase in sys.argv[1:]:
        for path in sorted(Path("runs", phase).glob("*/code")):
            reduce(path.parent)
    rows = list(table())
    write("z5-edges.csv", list(endpoints()))
    write("z5-runs.csv", attempts)
    write("z5-budgets.csv", budgets)
    write("z5-table.csv", rows)
    for r in attempts:
        if r["offset"] == 0 and r["tag"] == "base":
            print(
                r["case"],
                *(
                    round(float(r.get(k) or 0.0), 5)
                    for k in [
                        "onset",
                        "initial",
                        "angle1",
                        "usable",
                        "1",
                        "2",
                        "3",
                        "4",
                        "5",
                        "mean",
                        "peak",
                        "late",
                        "minLambda",
                    ]
                ),
                r["stop"],
            )
