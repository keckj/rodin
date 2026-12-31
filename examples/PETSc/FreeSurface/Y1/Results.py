# Distributed under the Boost Software License, Version 1.0.
"""Score completed intervals only and verify the archived numerical records."""
import csv
import filecmp
import json
import shutil
import sys
import numpy as np
from Campaign import root, archive
from Compare import R, history
from Reduce import placement
from Ledger import ledger, records_on_disk
from Matrix import commands


def write(key, records):
    if not records:
        return
    name = "y1-" + key + ".csv"
    local = root / "out" / name
    with local.open("w") as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(k for r in records for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    shutil.copyfile(local, archive / name)


def force(path, args, row, a):
    n = round(3500 / (args[1]*args[8]))
    scale = 500 * args[1]**2 * np.pi * R**2
    dt = args[8]*1e-6
    m = len(a)-1
    assert all(np.isfinite(a[key]).all() for key in a.dtype.names)
    np.testing.assert_array_equal(a.step, np.arange(m+1))
    np.testing.assert_allclose(a.time, a.step*dt, atol=1e-14, rtol=0)
    quadrant = row["mode"].startswith("sector")
    if row["mode"] in ("drop", "sectorDrop"):
        row["closure_Ns"] = max(a.closure)
        assert row["closure_Ns"] < 1e-9
    else:
        np.testing.assert_allclose(1-a.z/R, a.step/n, atol=1e-11, rtol=0)
        assert max(a.velocity_error_m_s) < 1e-10
    assert m <= n and (row["status"] != "complete" or m == n)
    row.update(steps=m, nodes=int(a.nodes[0]), cells=int(a.cells[0]),
               wall_s=a.wall[-1], depth_R=1-a.z[-1]/R, vz=a.vz[-1],
               volume_error_m3=max(abs(a.volume-a.volume[0])), qmin=min(a.qmin),
               nodal_defect=max(a.defect), max_penetration_m=max(a.penetration))
    if not m:
        return
    B = -np.diff(a.ix)/(scale*dt)
    L = np.diff(a.iz)/(scale*dt)
    for j in range(5):
        lo, hi = j*n//5, (j+1)*n//5
        if hi <= m:
            row["L"+str(j+1)] = (a.iz[hi]-a.iz[lo])/(scale*(hi-lo)*dt)
            np.testing.assert_allclose(row["L"+str(j+1)], L[lo:hi].mean(), atol=1e-12, rtol=0)
    if m == n:
        width = n//20
        row.update(mean_L=L.mean(), mean_B=B.mean(), peak=max(np.convolve(
            L, np.ones(width)/width, "valid")), late_half=L[n//2:].mean(),
            physical_mean_N=L.mean()*scale*(.02223/R)**2)
        for j in range(1, 5):
            row[f"C_{j}0"] = L[j*n//10-width:j*n//10+width].mean()
    if row["status"] == "active" and "--prefix" not in sys.argv:
        return
    with (path / "window.csv").open() as stream:
        assert not list(csv.DictReader(stream))
    partial = row["status"] in ("censored", "active")
    data = np.loadtxt(records_on_disk(path/"cuts.csv", partial), delimiter=",", skiprows=1, ndmin=2,
                      usecols=(0, 7, 8, 9, 17, 19))
    # Cuts are buffered. For a time limit the next step's first cut
    # certifies that all cuts in the previous step were written.
    stop = min(m, int(data[-1, 0])-1) if partial else m
    row["cut_steps"] = stop
    k, normal, ix, iz, nx, nz = data[data[:, 0] <= stop].T
    k = k.astype(int)
    np.testing.assert_allclose(normal*nx, -ix, atol=1e-15, rtol=0)
    np.testing.assert_allclose(normal*nz, -iz, atol=1e-15, rtol=0)
    assert (normal >= 0).all()
    sectors = 4 if quadrant else 2
    sector_x = sectors*np.bincount(k, weights=ix, minlength=m+1)[1:]
    residual = [sectors*np.bincount(k, weights=f, minlength=stop+1).cumsum()-u[:stop+1]
                for f, u in [(ix*0 if quadrant else ix, a.ix), (iz, a.iz)]]
    row["cut_error_Ns"] = max(np.hypot(*residual))
    row["past45_Ns"] = sectors*normal[-nz < np.sqrt(.5)].sum()*(.02223/R)**3
    assert row["cut_error_Ns"] < 1e-9 and row["volume_error_m3"] < 1e-12
    ledger(path, a, row, steps, sector_x)


def levels(row, source):
    target = refs[source]
    errors = []
    for i, key in enumerate([*bins, "mean_L"]):
        if key not in row:
            continue
        limit = max(.08, .20*target[i]) if i < 5 else .15*target[i]
        diff = row[key] - target[i]
        checks.append(dict(run=row["run"], reference=source, measure=key, target=target[i],
                           actual=row[key], difference=diff, limit=limit, inside=abs(diff)<=limit))
        errors.append(abs(diff)<=limit)
    row[source+"_level"] = len(errors) == 6 and all(errors) and abs(row["mean_B"]) <= .03
    if source == "rigid4" and "mean_L" in row:
        for key, target in [("peak", 1.05), ("late_half", .26706757)]:
            diff = row[key]-target
            checks.append(dict(run=row["run"], reference=source, measure=key, target=target,
                               actual=row[key], difference=diff, limit=.25*target,
                               inside=abs(diff)<=.25*target))
            row["v1_"+key] = abs(diff)<=.25*target


bins = ["L1", "L2", "L3", "L4", "L5"]
rows, checks, steps = [], [], []
with (root/"out/r1-reference.csv").open() as stream:
    refs = {r["source"]: np.array([float(x) for x in list(r.values())[1:]])
            for r in csv.DictReader(stream)}
verified = 0
affinity = archive / "logs/affinity.jsonl"
moved = {r["run"]: r for r in map(json.loads, affinity.read_text().splitlines())} if affinity.exists() else {}
for batch in ("first", "omit", "match", "refine", "free", "geometry", "shape", "recoil", "rescue", "grading",
              "quarter-refine", "quarter-free"):
    for name, args in commands(batch):
        path = root / "runs" / name
        dest = archive / "runs" / name
        if not path.exists():
            if "--final" in sys.argv and batch in sys.argv:
                raise RuntimeError("Missing attempt " + name)
            continue
        row = dict(run=name, batch=batch, mode=args[12], scheme=args[13], speed=args[1],
                   h=args[3], hz=args[4], side=args[7], floor=4.5,
                   count=round(3500/(args[1]*args[8])), status="active")
        rows.append(row)
        if args[-1].startswith("still"):
            row.update(mode="static", count=1)
        if (dest/"code").exists():
            code = int((dest/"code").read_text())
            log = (path/"log").read_text().strip().splitlines()
            row.update(status="complete" if code == 0 else "failed", code=code,
                       stop=log[-1] if log else "")
            if (path/"walltime.json").is_file() and code:
                marker = json.loads((path/"walltime.json").read_text())
                assert marker["run"] == name and marker["pid"] > 0
                row.update(status="censored", stop="OAR time limit approaching, stopped by PID")
            actual = (path/"command").read_text().split()
            assert actual[-len(args):] == [str(root/args[0]), *map(str, args[1:])]
            for file in path.iterdir():
                if not filecmp.cmp(file, dest/file.name, shallow=False):
                    raise RuntimeError("Archive mismatch " + str(file))
                verified += 1
        elif "--final" in sys.argv:
            raise RuntimeError("Nonterminal attempt " + name)
        placement(path, row)
        if name in moved:
            change = moved[name]
            samples = [json.loads(line) for line in (path/"placement.jsonl").read_text().splitlines()]
            assert all(s["node"] == change["node"] and s["pid"] == change["pid"] for s in samples)
            row["initial_cpu"] = change["old"]
            row["cpu"] = change["cpu"]
            row["cpu_miss"] = sum(s["cpu"] != (change["old"] if s["elapsed"] <= change["sample"]
                                               else change["cpu"]) for s in samples)
        if (path/"history.csv").exists() and (path/"history.csv").stat().st_size:
            force(path, args, row, history(path))
            if batch == "rescue" and row["status"] != "active":
                previous = history(root/"runs"/name.replace("rescue-", "shape-"))
                current = history(path)
                assert len(current) >= len(previous)
                for key in previous.dtype.names:
                    if key != "wall":
                        np.testing.assert_array_equal(current[key][:len(previous)], previous[key])
                row["same_prefix"] = len(previous)-1
            if row["status"] == "complete":
                free = args[12] in ("drop", "sectorDrop")
                for src in (["rigid"+str(args[1])] if free else ["sphere", "rigid6"]):
                    levels(row, src)
        print(name, row["status"], row.get("steps"), *(round(row[b], 6) if b in row else "-"
              for b in [*bins, "mean_L", "mean_B"]), row.get("energy_ok"), row.get("max_residual"))
print("Verified", verified, "files")
write("table", rows)
write("checks", checks)
write("steps", steps)
