# Distributed under the Boost Software License, Version 1.0.
"""Read only complete output lines from an active batch."""
import csv
import math
from pathlib import Path
import sys

folder=Path("runs")/sys.argv[1]
for job in (folder/"inputs").read_text().splitlines():
    name,mode,r,u,*_=job.split()
    if len(sys.argv)>2 and sys.argv[2] not in name:
        continue
    f=folder/(name+".csv")
    if not f.exists():
        continue
    rows=list(csv.DictReader(f.open()))
    if rows and None in rows[-1].values():
        rows.pop()
    if not rows:
        continue
    status=(folder/(name+".status")).read_text().split(" seconds=")[0] or "running"
    row=rows[-1]
    t=float(row["t"])
    values=[t,1-float(row["z"]),float(u)*float(row["vx"]),float(u)*float(row["vz"])]
    if mode=="early":
        values=[1000*float(r)**2*float(u)**2*sum(float(a[k]) for a in rows)/t for k in ("drag","lift")]
    if mode=="steep" and t>.9999:
        values=[4*sum(float(a["lift"]) for a in rows[len(rows)//2:])/math.pi]
    print(name,status,len(rows),*(round(v,7) for v in values),
          *(f"{max(abs(float(a[k])) for a in rows):.4g}" for k in ("umax","dE","iter")))

