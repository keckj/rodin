# Distributed under the Boost Software License, Version 1.0.
"""Integrate each shot over descent, ascent and a common time for each pair."""
import math
from pathlib import Path
import shutil
import sys
import tempfile
from Reduce import data, save, store

impulses = dict(B="drag", L="lift", pressureB="pressureB", filmB="filmB",
                filmL="filmLift", pullB="pullB", mixedB="mixedB")
columns = ("z", "minTotalPa", "minStagePa", "film", *impulses.values())


def read_shot(folder, run):
    path = folder / (run["run"] + ".csv")
    rows = [{k: float(a[k]) for k in columns} for a in data(path)]
    assert len(rows) == int(run["steps"])
    fraction = (1 - rows[-2]["z"]) / (rows[-1]["z"] - rows[-2]["z"])
    assert 0 < fraction <= 1
    return rows, len(rows) - 1 + fraction


def interval(run, rows, begin, end, label):
    dt = float(run["dt_us"]) / 1000
    radius = float(run["R_m"])
    scale = 1e6 * radius**3 * float(run["initial_speed_m_s"])
    result = dict(case=run["case"], run=run["run"], scheme=run["scheme"],
                  skin=run["skin"], outer_R=run["outer_R"], phase=label,
                  start_ms=dt * begin, end_ms=dt * end, duration_ms=dt * (end - begin))
    parts = [(min(i + 1, end) - max(i, begin), rows[i])
             for i in range(math.floor(begin), math.ceil(end))]
    for key, field in impulses.items():
        result[key + "_mNs"] = scale * math.fsum(f * a[field] for f, a in parts)
    result["mean_film_mm2"] = (1e6 * radius**2 * math.fsum(f * a["film"] for f, a in parts)
                               / (end - begin))
    for k in ("minStagePa", "minTotalPa"):
        result[k + "_low_ms"] = dt * math.fsum(f for f, a in parts if a[k] <= 2325 + 1e-5)
        result[k + "_suction_ms"] = dt * math.fsum(f for f, a in parts if a[k] < 101325 - 1e-5)
    return result


def compare(runs, folder):
    for case in ("W2", "W4"):
        shots = [r for r in runs if r["case"] == case and r["event"] == "exit"]
        base = next(r for r in shots if r["use"] == "frozen" and r["outer_R"] == "4")
        frozen, end = read_shot(folder, base)
        for run in shots:
            assert run["dt_us"] == base["dt_us"]
            rows, stop = read_shot(folder, run)
            bottom = min(range(len(rows)), key=lambda i: rows[i]["z"]) + 1
            phases = [interval(run, rows, 0, bottom, "down"),
                      interval(run, rows, bottom, stop, "up")]
            for k in ("B_mNs", "L_mNs", "filmB_mNs", "pressureB_mNs", "pullB_mNs"):
                assert abs(sum(p[k] for p in phases) - float(run[k])) < 1e-8
            common = min(stop, end)
            test = interval(run, rows, 0, common, "overlap")
            ref = interval(base, frozen, 0, common, "overlap")
            for k in ("B_mNs", "L_mNs"):
                test["common_delta_" + k] = test[k] - ref[k]
                test["tail_delta_" + k] = float(run[k]) - float(base[k]) - test["common_delta_" + k]
            if run["use"] == "frozen" or run["scheme"] in ("36", "39", "40"):
                for p in phases + [test]:
                    print(run["run"], p["phase"], *(f"{p[k]:.6g}" for k in
                          ("duration_ms", "B_mNs", "L_mNs", "filmB_mNs", "filmL_mNs",
                           "minStagePa_low_ms", "minTotalPa_low_ms", "mean_film_mm2",
                           "common_delta_B_mNs", "tail_delta_B_mNs") if k in p))
            yield from phases
            yield test


if __name__ == "__main__":
    preview = "preview" in sys.argv
    runs = data("v1-walls.csv" if preview else "v1-shots.csv")
    with tempfile.TemporaryDirectory(dir=".") as scratch:
        for run in runs:
            name = run["run"] + ".csv"
            root = Path(".") if preview else store
            shutil.copyfile(root / "runs" / run["batch"] / name, Path(scratch) / name)
        results = list(compare(runs, Path(scratch)))
        if not preview:
            assert len(results) == 3 * sum(run["event"] == "exit" for run in runs)
            save("v1-phases.csv", results)
            assert Path("v1-phases.csv").read_bytes() == (store / "v1-phases.csv").read_bytes()
