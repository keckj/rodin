# Distributed under the Boost Software License, Version 1.0.
"""Check every accepted step including the pressure quadrature at midpoint."""

import csv
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import time

root = Path(os.environ["Z2"])


def schedule():
    from placement import slots, bind

    with (root / "out/z2-table.csv").open() as stream:
        todo = [r for r in csv.DictReader(stream) if r["accepted"] == "1"]
    todo.sort(key=lambda r: float(r["seconds"]))
    count = len(todo)
    pool = slots()
    active, results = {}, []
    if os.getenv("TRACE_LOG"):
        for line in Path(os.environ["TRACE_LOG"]).read_text().splitlines():
            if ' 0 {"id": ' in line:
                results.append(json.loads(line.split(" ", 2)[2]))
        done = {r["id"] for r in results}
        assert len(done) == len(results)
        todo = [r for r in todo if r["id"] not in done]
    while todo or active:
        for node, cpu in pool[2:]:
            if cpu in active or not todo:
                continue
            lock = open(Path(os.environ["Q1"]) / f"slot-{cpu}", "a")
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                lock.close()
                continue
            name = todo.pop()["id"]
            proc = subprocess.Popen(
                bind(node, cpu) + ["python3", "-B", __file__, name],
                stdout=subprocess.PIPE,
                text=True,
            )
            active[cpu] = name, proc, lock
        time.sleep(1)
        for cpu, (name, proc, lock) in list(active.items()):
            if proc.poll() is None:
                continue
            log = proc.communicate()[0]
            print(name, proc.returncode, log.strip(), flush=True)
            if proc.returncode == 0:
                results.append(json.loads(log))
            lock.close()
            del active[cpu]
    assert len(results) == count
    results.sort(key=lambda r: r["id"])
    with (root / "out/z2-stages.csv").open("w") as stream:
        w = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    for k in ("minWall", "minMid", "minCylinder", "minInner", "minOuter"):
        print(k, min((r[k], r["id"]) for r in results if r[k] is not None))
    for k in ("maxDifference", "residual", "maxCut"):
        print(k, max((r[k], r["id"]) for r in results))
    print("solves", sum(r["evaluations"] for r in results))
    print("warnings", [r["id"] for r in results if r["minWall"] < -99])


def check(name):
    import contextlib
    import io
    import pickle
    import numpy as np
    from Flow import project

    run = Path("runs", name.split("-")[0], name)
    with min(run.glob("state-0.*")).open("rb") as stream:
        sim = pickle.load(stream)
    for key, value in dict(patch=2.0, transition=0.25, jet=0.30, drain=0.2).items():
        if not hasattr(sim.a, key):
            setattr(sim.a, key, value)
    solve = sim.compute
    data = dict(
        id=name,
        evaluations=0,
        minWall=np.inf,
        minMid=np.inf,
        minCylinder=np.inf,
        minInner=np.inf,
        minOuter=np.inf,
        residual=0.0,
        maxCut=0.0,
    )

    def compute(x):
        rate, info = solve(x)
        data["evaluations"] += 1
        data["minWall"] = min(data["minWall"], info["pmin"])
        if x is not sim.state:
            data["minMid"] = min(data["minMid"], info["pmin"])
        data["maxCut"] = max(data["maxCut"], info["gap"])
        data["residual"] = max(data["residual"], info["residual"])
        if x.inner is not None:
            for pts, key in ((sim.tab[1:], "minInner"), (x.f, "minOuter")):
                data[key] = min(data[key], project(pts, x.d, False)[1].min())
                above = pts[:, 1] + x.d >= 1
                if above.any():
                    data["minCylinder"] = min(
                        data["minCylinder"], pts[above, 0].min() - 1
                    )
        return rate, info

    sim.compute = compute
    with contextlib.redirect_stdout(io.StringIO()) as stream:
        sim.run()
    stream.seek(0)
    cols = next(stream).strip().split(",")
    with (run / "history.csv").open() as old:
        original = next(old).strip().split(",")
        x = np.loadtxt(old, delimiter=",")
    y = np.loadtxt(stream, delimiter=",", usecols=[cols.index(k) for k in original])
    assert x.shape == y.shape
    data["maxDifference"] = abs(x - y).max()
    print(
        json.dumps(
            {k: None if v == np.inf else v for k, v in data.items()}, default=float
        )
    )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        schedule()
    else:
        from Flow import Entry, State  # noqa: F401 - checkpoint class names

        check(sys.argv[1])
