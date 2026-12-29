# Distributed under the Boost Software License, Version 1.0.
"""Independent coverage and balance checks on the final tabulation."""
from collections import Counter
import csv
import filecmp
from pathlib import Path
import xml.etree.ElementTree as xml
from Campaign import archive


def read(key):
    with open(f"out/r1-{key}.csv") as stream:
        return list(csv.DictReader(stream))


def counts(key):
    return Counter(r["run"] for r in read(key))


rows = read("table")
by = {r["run"]:r for r in rows}
assert len(rows)==len(by)
assert all(r["status"]!="active" for r in rows)
for f in Path("out").glob("r1-*"):
    if f.suffix in (".csv",".txt",".json",".svg",".md"):
        assert filecmp.cmp(f,archive/f.name,shallow=False), f
xml.parse("out/r1-force.svg")
print("Local and archived summaries agree")
need = {f"W{i}-base" for i in range(1,5)} | {"S_V2-100","S_A-100","S_B-100"}
assert all(by[k]["event"]=="exit" for k in need)
for dt in (1.5,.75):
    for case in ("0.25","rescue"):
        r = by[f"W7-{case}-{dt}"]
        assert r["immersion_s"] and r["event"]=="time limit"
        assert int(r["deferred"])==0 and r["taper_within_radius"]=="False"
for v in ("base","central","outlet"):
    assert by[f"shallow-{v}-0.0375-160"]["shallow_pass"] in ("True","False")
for batch,options in (("steep","base central integrate galerkin material bound sealed"),
                      ("paired","centralMaterial centralBound"),("thin","base central"),
                      ("refine","base central"),("wide","base central")):
    for label in options.split():
        for angle in (90,60):
            grid = [(.15,100),(.15,200),(.1,100),(.1,200)]
            if batch=="wide":
                grid = [(.1,200)]
            if batch=="refine":
                grid = [(.1,400),(.075,200),(.075,400)]
            for h,n in grid:
                r = by[f"{batch}-{label}-{angle}-{h}-{n}"]
                assert r["event"]=="prescribed",r["run"]
            if batch!="wide":
                assert r["force_pass"] in ("True","False"),r["run"]
for key in ("bins","pressure","separation","curve","checks"):
    tally = counts(key)
    valid = {k for k,r in by.items() if r["mode"]=="reference" and r["event"]=="prescribed"}
    assert set(tally)==valid
    for name in valid:
        r = by[name]
        vertical = r["input_deg"]=="90.0"
        assert tally[name]=={"bins":5, "pressure":90 if vertical else 180,
                             "separation":60, "curve":int(r["steps"]),
                             "checks":12 if vertical else 24}[key], (name,key)
    print(key,len(valid),"histories",sum(tally.values()),"rows")
print("Pass verdicts",Counter(r["force_pass"] for r in rows if r["force_pass"]))
print("Outcomes",Counter(r["event"] for r in rows))
for mode in ("through","plunge","reference","skip"):
    subset = [r for r in rows if r["mode"]==mode and r["event"]!="excluded"]
    for field in ("closure_Ns","cut_closure_Ns","volume_residual_m3","volume_drift",
                  "max_nodal_mass_defect","max_penetration_m"):
        values = [abs(float(r[field])) for r in subset if r[field]]
        if values:
            print(mode,field,max(values))
assert not any(int(r["cpu_miss"] or 0) for r in rows)
print("Observed NUMA domains",Counter(r["node"] for r in rows if r["node"]))
print("Missing placement",[r["run"] for r in rows if not r["samples"]])
