# Distributed under the Boost Software License, Version 1.0.
"""Check folding evidence and replay diagnostics on saved histories."""
import csv, math, os
from pathlib import Path

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

s1=read(Path("fold.csv"))
folded=[r for r in s1 if int(r["multiple"])]
scale=1000*.0262/21.32
print("S1 supplemental .1/25 V2 recorded steps",len(s1),"multiple",len(folded))
print("first and last ms",float(folded[0]["t"])*scale,float(folded[-1]["t"])*scale)
print("max separation R",max(float(x["separation"]) for x in folded))
assert len(folded)==62
for p in sorted(Path("runs/Q5").iterdir()):
    original=Path("runs/E2")/p.name.replace("probe","dual")
    corrected=Path("runs/E3")/p.name.replace("probe","dual")
    a,b,c=(read(folder/"trace.csv") for folder in (original,corrected,p))
    assert b==c
    bad=[i for i,x in enumerate(a) if not math.isfinite(float(x["graph"]))]
    assert bad
    diff=max(abs(float(x[k])-float(y[k])) for x,y in zip(a,b) for k in ("z","lift","drag","energy","lossP","lossF","mixStep"))
    print(p.name,"invalid E2 steps",len(bad),"max difference in kinematics, impulses and stage energies",diff)
    print((p/"log").read_text().strip())
for label in ("translate","oscillate","stretch"):
    rows=[]
    for batch in ("A1","A2"):
        for stage in ("both","pressure"):
            path=next(Path("runs",batch).glob(label+"-bound-"+stage+"-*/trace.csv"))
            rows.append(read(path)[0])
    for key in ("wallP","fluidP","lossP","carrier","frame","geometry"):
        assert len({x[key] for x in rows})==1
    print(label,"first pressure kick matches in all four comparisons")
    print(*(key+"="+rows[0][key] for key in ("wallP","fluidP","lossP","graph","norm","gap","carrier","frame","geometry")))
for row in read(Path(os.environ["STORE"])/"report/s2-table.csv"):
    if row["batch"]=="A1" and row["mode"]=="oscillate" and row["stage"]=="pressure":
        print("original oscillation pressure-only",*(key+"="+row[key] for key in ("wallP","fluidP","lossP","gains_lossP","min_lossP")))
print("Review complete")
