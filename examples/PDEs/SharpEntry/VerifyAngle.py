# Distributed under the Boost Software License, Version 1.0.
"""Independent checks on placement, replays, fifths and decisions."""

import csv
import filecmp
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

os.environ["Z2"] = "."
from Reduce import write


def rows(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def monitor():
    expected = {
        "pitch": 4,
        "steady": 33,
        "reading": 30,
        "entry": 35,
        "controls": 40,
        "layer": 45,
        "band": 38,
        "gap": 10,
        "confirm": 18,
        "bath": 18,
        "tank": 3,
        "finer": 5,
        "replay": 7,
    }
    groups = defaultdict(list)
    pids = set()
    for phase, count in expected.items():
        found = sorted(Path("runs", phase).glob("*/code"))
        if len(found) != count:
            raise ValueError((phase, len(found)))
        for code in found:
            run = code.parent
            m = json.loads((run / "meta.json").read_text())
            pid = m["pid"]
            pids.add(pid)
            obs = (
                np.loadtxt(run / "placement", ndmin=2)
                if (run / "placement").exists()
                else np.empty((0, 8))
            )
            assert np.all(obs[:, 1] == m["node"]) and np.all(obs[:, 2] == m["cpu"])
            samples = obs[obs[:, 4] > 0]
            if not len(samples):
                print("no placement sample before exit", run)
            assert m["command"][:8] == [
                "hwloc-bind",
                "--physical",
                "--cpubind",
                f"pu:{m['cpu']}",
                "--membind",
                f"node:{m['node']}",
                "--strict",
                "--",
            ]
            with (run / "history.csv").open() as f:
                next(f)
                n = sum(1 for _ in f)
            rate = n / float((run / "seconds").read_text())
            groups[phase, m["node"]].append((samples, rate, m["cpu"]))
    for pid in pids:
        path = Path(f"/proc/{pid}/cwd")
        assert not path.resolve().is_relative_to(Path.cwd())
    for (phase, node), tasks in sorted(groups.items()):
        s = np.vstack([v[0] for v in tasks])
        yield {
            "phase": phase,
            "node": node,
            "workers": len(tasks),
            "sampledWorkers": sum(len(v[0]) > 0 for v in tasks),
            "cores": len({v[2] for v in tasks}),
            "samples": len(s),
            "wrong": int(sum(s[:, 2] != s[:, 3])),
            "local": int(sum(s[:, 4])),
            "remote": int(sum(s[:, 5])),
            "medianCPU": np.median(s[:, 6]),
            "medianRowsPerSec": np.median([v[1] for v in tasks]),
        }


def check_contact():
    # Keep the initial traces even though the log connection dropped.
    # No return code or duration is reconstructed from a partial log.
    first = sorted(Path("runs/contact").glob("*/meta.json"))
    assert len(first) == 18
    recorded = 0
    for meta in first:
        run = meta.parent
        source = Path("runs/confirm", run.name)
        pid = json.loads(meta.read_text())["pid"]
        assert not Path(f"/proc/{pid}/cwd").resolve().is_relative_to(Path.cwd())
        for name in ("args", "history.csv", "opening.csv", "onset.csv", "collision.csv", "code"):
            if name == "code":
                if not (run / name).exists():
                    continue
                recorded += 1
            if (source / name).exists() or (run / name).exists():
                assert filecmp.cmp(run / name, source / name, shallow=False), (run, name)
    print("contact replays agree", len(first), "original statuses", recorded)


def check_opening():
    cases = sorted(Path("runs/gap").glob("*-diagnose-*/code"))
    assert len(cases) == 5
    for code in cases:
        run = code.parent
        source = Path("runs/finer", run.name.replace("diagnose", "finer"))
        for name in ("history.csv", "onset.csv", "code"):
            assert filecmp.cmp(run / name, source / name, shallow=False)
        trace = Path("runs/confirm", run.name.replace("diagnose", "trace"))
        for name in ("history.csv", "onset.csv", "opening.csv", "code"):
            assert filecmp.cmp(run / name, trace / name, shallow=False)
        assert (trace / "collision.csv").exists()
    print("first opening replays match", len(cases))


def replay():
    gates = []
    for path in sorted(Path("runs/replay").glob("*/code")):
        run = path.parent
        source = {"H": "steady", "M": "entry", "T": "layer"}[run.name[0]]
        for name in ["history.csv", "code"] + (
            ["wall.csv", "speed.csv"] if source == "steady" else []
        ):
            assert filecmp.cmp(run / name, Path("runs", source, run.name, name), shallow=False)
        if source == "layer":
            x = np.loadtxt(run / "test.csv", delimiter=",", ndmin=2)
            gates.append(
                {
                    "case": run.name,
                    "t": x[0, 0],
                    "angle": x[0, 1],
                    "panels": x[0, 2],
                    "maxPressure": x[0, 3],
                    "minPressure": x[0, 4],
                    "nonnegative": x[0, 5],
                    "cut": x[0, 6],
                    "lambdaFirst": x[0, 7],
                    "states": len(x),
                    "pressureBlocks": int(sum(x[:, 5] > 0)),
                    "short": int(sum(x[:, 2] < 3)),
                    "leastPeak": np.nanmin(x[:, 3]),
                }
            )
    assert len(gates) == 5
    write("z5-layer.csv", gates)
    print("replay", gates)


def check_controls(scored, records):
    by_key = {(r["law"], r["U"], r["tag"]): r for r in records if r["offset"] == "0"}
    for r in scored:
        law, speed, key = r["law"], r["U"], r["bin"]
        base = by_key[law, speed, "base"]
        assert base[key] == r["computed"]
        if not base[key]:
            assert r["verdict"] == "missing"
            continue
        if speed == "4":
            assert float(base["max45through1"]) > 0
        y = float(r["measured"])
        if key == "mean":
            tolerance, limit = 0.15 * y, np.inf
        elif key in ("late", "peak"):
            tolerance, limit = 0.25 * y, 0.125 * y
        else:
            tolerance, limit = max(0.08, 0.2 * y), max(0.05, 0.1 * y)
        assert abs(float(r["tolerance"]) - tolerance) < 1e-12
        z = float(base[key])
        delta = z - y
        direct = "low" if delta < -tolerance else "high" if delta > tolerance else "pass"
        assert r["point"] == direct
        shifts = []
        missing = []
        for names in [("mid", "fine"), ("slow", "step"), ("wide",), ("start",), ("cut",)]:
            group = [0.0]
            for name in names:
                value = by_key[law, speed, name][key]
                if value:
                    group.append(abs(float(value) - z))
                else:
                    missing.append(name)
            shifts.append(max(group))
        assert set(missing) == set(r["missing"].split())
        assert abs(float(r["variation"]) - sum(shifts)) < 1e-12
        result = direct
        if abs(abs(delta) - tolerance) <= sum(shifts):
            result = "marginal"
        if missing or max(shifts[:3]) > limit:
            result = "incomplete"
        assert r["verdict"] == result
    print("verified point and control classifications", len(scored))


def scores():
    records = rows("out/z5-runs.csv")
    scored = rows("out/z5-table.csv")
    measured = rows("code/z3-records.csv")
    ref = {(r["U"], r["bin"]): float(r["L"]) for r in measured}
    assert len(records) == 212 and len(scored) == 102
    check_controls(scored, records)
    controls = {
        (r["U"], r["bin"]): float(r["computed"])
        for r in rows("code/z3-table.csv")
        if r["law"] == "A" and r["computed"]
    }
    assert len({r["case"] for r in records}) == len(records)
    for law in ("M", "T"):
        subset = [r for r in scored if r["law"] == law and r["bin"].isdigit()]
        assert len(subset) == 44
        for r in subset:
            if not r["computed"]:
                assert r["point"] == "missing"
                continue
            key = r["U"], r["bin"]
            v, y = float(r["computed"]), ref[key]
            assert (abs(v - y) <= max(0.08, 0.2 * y)) == (r["point"] == "pass")
            if law == "T" and key in controls:
                assert abs(v - controls[key]) < 1e-10
            if law == "M":
                vals = [float(r[f"L{o:+}"]) for o in range(-3, 4)]
                assert min(vals) == float(r["minimum"]) and max(vals) == float(r["maximum"])
                bath = [
                    float(b[r["bin"]])
                    for b in records
                    if b["tag"] == "bath" and b["U"] == key[0] and b[r["bin"]]
                ]
                assert len(bath) == int(r["nBath"])
                if bath:
                    assert min(bath) == float(r["bathMin"]) and max(bath) == float(r["bathMax"])
                    assert int(r["bathHits"]) == sum(abs(b - y) <= max(0.08, 0.2 * y) for b in bath)
        print(
            law,
            [(p, sum(r["point"] == p for r in subset)) for p in ["pass", "low", "high", "missing"]],
        )
    for r in records:
        if r["tag"] != "base":
            continue
        path = Path("runs", "layer" if r["law"] == "T" else "entry", r["case"], "history.csv")
        with path.open() as f:
            names = next(f).strip().split(",")
            t, j = np.loadtxt(f, delimiter=",", usecols=[names.index("t"), names.index("J")]).T
        # Integrate step forces by overlap rather than differencing at the fifth endpoints.
        for k in range(1, int(r["bins"]) + 1):
            dt = np.maximum(0, np.minimum(k / 5, t[1:]) - np.maximum((k - 1) / 5, t[:-1]))
            impulse = dt @ (np.diff(j) / np.diff(t)) + (j[0] if k == 1 else 0)
            assert abs(10 * impulse / np.pi - float(r[str(k)])) < 1e-9
    print("all base impulse windows agree")


if __name__ == "__main__":
    replay()
    check_contact()
    check_opening()
    scores()
    placement = list(monitor())
    write("z5-placement.csv", placement)
    print(
        "samples,wrong,local,remote",
        *[sum(r[k] for r in placement) for k in ("samples", "wrong", "local", "remote")],
    )
