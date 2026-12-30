# Distributed under the Boost Software License, Version 1.0.
"""Differences at matched settings. Never fill a missing interval."""
import csv
import shutil
import numpy as np
from Campaign import root, archive
from Matrix import commands, initial, finest, neighbours


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


out = root / "out"
rows = {r["run"]: r for r in read(out/"y1-table.csv")}
refs = {r["source"]: np.array([float(x) for x in list(r.values())[1:]])
        for r in read(out/"r1-reference.csv")}
old = read(root/"src/doc/experiments/r1/r1-bins.csv")
fields = ["L1", "L2", "L3", "L4", "L5", "mean_L"]
metrics = [*fields, "mean_B", "peak", "late_half"]


def prior(prefix):
    x = [float(b["L"]) for b in old if b["run"] == prefix+"-90-0.1-200"]
    assert len(x) == 5
    return np.array([*x, np.mean(x)])


def values(name):
    row = rows.get(name, {})
    return np.array([float(row.get(k) or "nan") for k in metrics])


def formatted(x):
    return "|".join(f"{v:.5f}" if np.isfinite(v) else "—" for v in x)


base = prior("steep-base")
central = prior("steep-central")
separate = dict(donor=central-base, equal=prior("thin-central")-central,
                narrow=prior("wide-central")-central,
                slide=prior("paired-centralMaterial")-central)
prediction = central+sum(separate[k] for k in ("equal", "narrow", "slide"))
full = values("all")[:6]
with (out/"y1-early.md").open("w") as stream:
    def line(s=""):
        print(s, file=stream)
    line("# Prescribed vertical entry at 6 m/s")
    line()
    if np.isfinite(full[4]):
        line(f"The combined last fifth gives **{full[4]:.5f}**, against "
             f"{refs['rigid6'][4]:.5f} measured. The additive estimate was "
             f"{prediction[4]:.5f}. The signed difference is {full[4]-prediction[4]:+.5f}.")
    else:
        line("There is no complete final interval for the combination.")
    line()
    line("Each value is the reflected upward impulse per bin duration divided by "
         "½ρπR²U². The horizontal pitch is .10 R and there are 200 steps per radius. "
         "Only complete intervals are shown. The verdict awaits refinement and energy checks.")
    line()
    line("|Case|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|")
    line("|---|---:|---:|---:|---:|---:|---:|")
    for label, x in [("Rigid 6 measured", refs["rigid6"]), ("Sphere theory", refs["sphere"]),
                     ("R1 additive estimate", prediction), ("Combined", full)]:
        line(f"|{label}|{formatted(x)}|")
    for name in separate:
        line(f"|{name}|{formatted(values(name)[:6])}|")
    line()
    line("Donor restores the original transfer, equal restores .10 R in depth, narrow "
         "restores 3 R walls and slide restores tangential redistribution.")
    line()
    line("|Combined minus omission|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean|R1 last change|")
    line("|---|---:|---:|---:|---:|---:|---:|---:|")
    for name, effect in separate.items():
        line(f"|{name}|{formatted(full-values(name)[:6])}|{effect[4]:+.5f}|")
    line()
    line("The R1 column changes donor to central at the base geometry, then measures each "
         "other ingredient separately from central. The estimate adds those three changes "
         "to central. A changed marginal effect depends on the other settings. These "
         "comparisons cannot resolve all pairwise and higher interactions.")
    for name in ["all", *separate]:
        r = rows.get(name, {})
        if r.get("status") != "complete":
            line()
            line(f"{name} reached {r.get('steps','unknown')} steps. {r.get('stop','Pending.')}")
shutil.copyfile(out/"y1-early.md", archive/"y1-early.md")
print((out/"y1-early.md").read_text())

changes = []


def compare(axis, name, previous, speed=0):
    delta = values(name)-values(previous)
    complete = all(rows[k]["status"] == "complete" for k in (name, previous))
    record = dict(axis=axis, run=name, previous=previous, complete=complete)
    for key, x in zip(metrics, delta):
        if np.isfinite(x):
            record[key] = x
    for src in (["rigid"+str(speed)] if speed else ["sphere", "rigid6"]):
        limit = np.maximum(.05, .1*refs[src][:5])
        if complete:
            record[src+"_stable"] = bool(np.all(abs(delta[:5])<=limit))
    if speed == 4 and complete:
        record["peak_stable"] = abs(delta[-2]) < .125*1.05
        record["late_stable"] = abs(delta[-1]) < .125*.26706757
    changes.append(record)


for prefix, batches in [("", ("first", "refine", "free")), ("shape-", ("shape", "recoil")),
                         ("graded-", ("geometry", "grading"))]:
    grid = {}
    for batch in batches:
        for name, args in commands(batch):
            if name in rows and args[7] == 4.5 and rows[name]["mode"] != "static":
                speed = args[1] if args[12] == "drop" else 0
                grid[speed, args[3], args[4], int(rows[name]["count"])] = name
    for (speed, h, z, count), name in grid.items():
        for axis, key, valid in [
            ("time", (speed, h, z, 200), count==400),
            ("horizontal", (speed, .1, z, count), h==.075),
            ("vertical", (speed, h, z*2, count), z<.05)]:
            if valid and key in grid:
                compare(axis, name, grid[key], speed)
    for name, key in [(prefix+"wide", initial), (prefix+"wide-fine", finest)]:
        if name in rows and (0, *key) in grid:
            compare("width", name, grid[0, *key])
    for speed in (0, 4, 6):
        for point in (finest, *neighbours, (.1, .025, 200)):
            name = grid.get((speed, *point))
            if name:
                print(name, *(rows[name].get(k) for k in
                               ("projection_gross", "mixing_gross", "transfer_gross")))
for prefix in ("", "quarter-", "graded-", "shape-"):
    if prefix+"narrow" in rows and prefix+"all" in rows:
        compare("width", prefix+"all", prefix+"narrow")
for group, previous, axis in [("quarter-", "", "sector"), ("graded-", "", "grading"),
                              ("shape-", "graded-", "repair")]:
    for name in ("all", "narrow"):
        if group+name in rows and previous+name in rows:
            compare(axis, group+name, previous+name)
            print(axis, changes[-1])
for name, args in commands("grading"):
    original = name[len("graded-"):]
    if name in rows and original in rows:
        compare("grading", name, original, args[1] if args[12] == "drop" else 0)
if changes:
    with (out/"y1-changes.csv").open("w") as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(k for r in changes for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(changes)
    shutil.copyfile(out/"y1-changes.csv", archive/"y1-changes.csv")
