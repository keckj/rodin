# Distributed under the Boost Software License, Version 1.0.
"""Regression on the 3.76 m/s free sphere. See ObliqueEntry.md for inputs."""

import argparse
import csv
import math
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def require(condition, name):
    if not condition:
        raise ValueError(name)


def drop(directory, compare=None):
    radius = 0.025
    velocity = 3.76
    mass = 4 * math.pi * radius ** 3 * 2290 / 3
    scale = 0.5 * 1000 * math.pi * radius ** 2 * velocity ** 2
    unit = radius / velocity
    history = rows(directory / "history.csv")
    transfer = rows(directory / "transfer.csv")
    projection = rows(directory / "projection.csv")
    require(len(history) == len(transfer) + 1 == len(projection) + 1, "length")
    if compare:
        original = rows(compare / "history.csv")
        require(len(original) == len(history), "baseline length")
        for a, b in zip(original, history):
            for key, value in a.items():
                if key != "wall":
                    require(b[key] == value, f"baseline {key} at {a['step']}")
    require(abs(float(history[0]["z"]) - radius) < 1e-12, "initial height")
    require(abs(float(history[0]["vz"]) + velocity) < 1e-12, "initial speed")
    require(abs(2 * float(history[0]["ballmass"]) - mass) < 1e-12, "mass")
    require(float(history[0]["time"]) == 0, "time origin")
    times = [0.]
    impulse = mixing = 0.
    for k, (a, b, t, p) in enumerate(zip(history, history[1:], transfer, projection), 1):
        require(int(b["step"]) == int(t["step"]) == int(p["step"]) == k, "step")
        end = float(b["time"])
        begin = times[-1]
        require(end > begin, "order")
        times.append(end)
        iz = 2 * float(b["iz"])
        require(abs(iz - mass * (float(b["vz"]) + velocity + 9.81 * end)) < 1e-10,
                "vertical impulse")
        require(math.hypot(float(b["px"]), float(b["pz"])) < 1e-10, "momentum")
        require(abs(float(b["volume"]) - float(history[0]["volume"])) < 1e-11, "volume")
        loss = float(t["mixing"])
        require(loss >= 0, "negative dissipation")
        require(abs(loss - sum(float(t[i]) for i in ("near", "bulk", "crown", "wake")))
                < 1e-10, "partition")
        require(abs(float(b["transfer"]) - float(a["transfer"]) + float(t["total"]))
                < 1e-10, "kinetic energy transfer")
        require(float(p["afterTransfer"]) <= 1e-10, "contact and transfer work")
        weight = max(0., min(end, 1.5 * unit) - max(begin, unit)) / (end - begin)
        impulse += weight * (iz - 2 * float(a["iz"]))
        mixing += weight * 2 * loss
    require(times[-1] >= 1.5 * unit, "short run")
    coefficient = impulse / (scale * unit / 2)
    print(directory, "late Cz", coefficient, "mixing (J)", mixing)
    return times, coefficient, mixing


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("donor", type=Path)
    parser.add_argument("recovered", type=Path)
    parser.add_argument("--compare", type=Path, help="Original explicit donor directory")
    args = parser.parse_args()
    base, before, full = drop(args.donor, args.compare)
    test, after, reduced = drop(args.recovered)
    require(base == test, "different output times")
    require(0 < reduced < full, "late mixing")
    # Rabbi et al. Fig. 1c, using impact speed for both force and time.
    measured = 0.215
    require(after > 0 and abs(after - measured) < abs(before - measured), "late load")
