# Distributed under the Boost Software License, Version 1.0.
"""Reintegrate the recorded cuts independently of the history differences."""
from collections import Counter
import csv
import math
import statistics
import sys
import filecmp
from Campaign import root, archive
from Compare import R


def read(key):
    with (root/"out"/("y1-"+key+".csv")).open() as stream:
        return list(csv.DictReader(stream))


rows = {r["run"]: r for r in read("table")}
finished = [r for r in rows.values() if r["status"] != "active"]
moving = [r for r in finished if r.get("steps") and int(r["steps"])]
complete = [r for r in moving if r["status"] == "complete"]
steps = read("steps")
checks = read("checks")
changes = read("changes")
counts = Counter(r["run"] for r in steps)
print("Status", Counter(r["status"] for r in rows.values()))
print("Terminal moving histories with at least one step", len(moving))
print("Complete trajectories", len(complete))
print("Ledger rows", len(steps), "checks", len(checks), "differences", len(changes))
if "--final" in sys.argv:
    assert not any(r["status"] == "active" for r in rows.values())
    assert set(rows) == {path.name for path in (archive/"runs").iterdir()}
    assert set(rows) == {path.name for path in (root/"runs").iterdir()}
    for binary in ("PETSc_Y1", "PETSc_Sector", "PETSc_Drop", "PETSc_Shape", "PETSc_Rescue"):
        assert filecmp.cmp(root/binary, archive/binary, shallow=False)

worst = 0.
bins = 0
for r in moving:
    n, m = int(r["count"]), int(r["steps"])
    name = r["run"]
    assert m == n if r["status"] == "complete" else m < n
    assert counts[name] == int(r["ledger_steps"])
    if r["status"] != "censored":
        assert counts[name] == m
    intervals = m//(n//5)
    impulse = [[] for _ in range(intervals)]
    with (archive/"runs"/name/"cuts.csv").open() as stream:
        for record in csv.DictReader(stream):
            j = (int(record["step"])-1)//(n//5)
            if j < intervals:
                impulse[j].append(-float(record["normal"])*float(record["nz"]))
    speed = int(r["speed"])
    sectors = 4 if r["mode"].startswith("sector") else 2
    for j in range(5):
        val = r[f"L{j+1}"]
        if j >= intervals:
            assert not val
            continue
        bins += 1
        check = sectors*math.fsum(impulse[j])/(100*math.pi*R**3*speed)
        worst = max(worst, abs(check-float(val)))
    assert bool(r.get("mean_L")) == (m == n)
    if m == n:
        mean = sum(float(r[f"L{i}"]) for i in range(1,6))/5
        assert abs(mean-float(r["mean_L"])) < 1e-12
print("Reflected normal impulse bins", bins, "max discrepancy", worst)
assert worst < 1e-10
for key in ("adjoint_error", "step_error", "projection_error", "transfer_error",
            "max_residual", "cut_error_Ns", "volume_error_m3", "closure_Ns", "body_work"):
    print("Maximum", key, max((float(r[key]), r["run"]) for r in moving if r.get(key)))
for key in ("projection", "transfer", "mixing", "stabilization", "full_loss"):
    print("Minimum on completed runs", key, min((float(r[key+"_min"]), r["run"]) for r in complete))
print("Rejected energy on complete runs", [r["run"] for r in complete if r["energy_ok"]!="True"])
print("Positive excess over wall and weight", [(r["run"], r["full_loss_gains"],
      r["full_loss_worst_step"], r["full_loss_min"]) for r in moving if int(r["full_loss_gains"])])
print("Projection and transfer checks failing on prefixes",
      [r["run"] for r in moving if r["prefix_balance_ok"]!="True"])
print("Exact recovery prefixes", [(r["run"], r["same_prefix"]) for r in moving if r.get("same_prefix")])
for key in ("samples", "pages", "remote", "cpu_miss"):
    print(key, sum(int(r.get(key) or 0) for r in finished))
for key in ("load", "throughput"):
    print("Median last", key, statistics.median(float(r[key]) for r in finished if r.get(key)))
print("Unsampled", [r["run"] for r in finished if not r.get("samples")])
print("Confirmed CPU changes", sum(bool(r.get("initial_cpu")) for r in finished))
print("Failures", Counter(" ".join(r["stop"].split()[:2])
                          if r["stop"] else "no log" for r in finished if r["status"]=="failed"))
for src in ("rigid4", "rigid6", "sphere"):
    print("All levels", src, [r["run"] for r in complete if r.get(src+"_level")=="True"])
for k in ("first", "refine", "free", "grading"):
    for r in rows.values():
        if r["batch"]==k and r["status"]=="complete":
            print(r["run"], *(round(float(r[key]),7) for key in
                  ("projection_gross","mixing_gross","transfer_gross","mean_B","depth_R",
                   "peak","late_half","past45_Ns")))
