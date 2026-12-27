# Distributed under the Boost Software License, Version 1.0.
"""Check a full-domain water audit against half-domain history and donor mixing."""

import argparse
import csv
import math
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def check(value, threshold, name):
    if not abs(value) <= threshold:
        raise ValueError(f"{name} discrepancy {value:g} exceeds {threshold:g}")


def verify(directory, transfers, compare, tangent=False):
    history = rows(directory / "history.csv")
    budget = [{} for _ in history]
    for row in rows(directory / "budget.csv"):
        k, stage = int(row["step"]), row.pop("stage")
        if not 0 < k < len(history) or stage in budget[k]:
            raise ValueError(f"Unexpected record at {k} {stage}")
        budget[k][stage] = {key: float(x) for key, x in row.items()}
    if tangent:
        crests = rows(directory / "crest.csv")
        if len(crests) + 1 != len(history) or not any(int(x["active"]) for x in crests):
            raise ValueError("Require a complete run with active crest smoothing")
        for record in crests:
            check(float(record["absolute_m3"]), 1.e-12 * float(record["scale_m3"]),
                  "first variation of volume")
    if compare:
        other = rows(compare / "history.csv")
        if len(other) != len(history):
            raise ValueError("Unequal history lengths")
        for a, b in zip(history, other):
            for key, value in a.items():
                if key != "wall" and value != b[key]:
                    raise ValueError(f"History differs at {key} on step {a['step']}")
    zones = [{} for _ in history]
    for row in rows(directory / "rim.csv"):
        key = "energy" if row["stage"] == "mix" else "volume"
        stage = zones[int(row["step"])]
        stage.setdefault(row["stage"], []).append(float(row[key]))

    physical = ("gravity", "explicit", "pressure", "ball", "walls", "floor")
    surfaces = ("material", "slide", "round", "relax", "retreat", "volume")
    impulse = {"px": "ix", "pz": "iz"}
    count = 0
    mixing = []
    for k in range(1, len(history)):
        s = budget[k]
        if ("reverse" in s) != ("forward" in s and transfers < 0):
            raise ValueError(f"Unexpected transfer on step {k}")
        count += int("forward" in s)
        check(s["end"]["fits"] - count, 0, "remesh count")
        for key in ("mass", "px", "pz", "energy"):
            delta = s["projected"][key] - s["start"][key]
            check(delta - math.fsum(s[j][key] for j in physical), 1e-9, key)
            if k > 1:
                check(s["start"][key] - budget[k-1]["end"][key], 1e-12, key)
        for key, load in impulse.items():
            body = 2 * (float(history[k][load]) - float(history[k-1][load]))
            check(s["ball"][key] + body, 1e-10, load)
            check(s["projected"][key] - s["end"][key], 1e-9, key)
        check(s["end"]["mass"] - s["start"]["mass"], 1e-9, "mass")
        check(s["end"]["energy"] - 2*float(history[k]["fluid"]), 1e-10, "energy")
        previous = "projected"
        for stage in surfaces:
            actual = s[stage]["mass"] - s[previous]["mass"]
            swept = 1000 * math.fsum(zones[k].get(stage, []))
            check(actual - swept, 1e-9, stage)
            previous = stage
        loss = s["projected"]["energy"] - s["donor"]["energy"]
        check(loss + math.fsum(zones[k]["mix"]), 1e-8, "mixing")
        check(min(loss, 0), 1e-8, "energy increase during mixing")
        check(max(s["end"]["energy"] - s["balanced"]["energy"], 0), 1e-8, "remesh")
        if "forward" in s:
            check(s["end"]["z"] - s["balanced"]["z"], 1e-12, "apex")
        mixing.append(loss)
    if not mixing or (transfers and count != abs(transfers)):
        raise ValueError("Empty history or incomplete remesh schedule")
    print(directory, len(mixing), "steps,", count, "transfers,",
          math.fsum(mixing), "J lost to transport")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("transfers", type=int, help="Signed schedule passed to Replay")
    parser.add_argument("--compare", type=Path, help="Expect identical untimed history")
    parser.add_argument("--tangent", action="store_true", help="Check tangential rounding")
    args = parser.parse_args()
    verify(args.directory, args.transfers, args.compare, args.tangent)
