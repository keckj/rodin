# Distributed under the Boost Software License, Version 1.0.
"""Compare accepted rigid limits to their independent L1 controls."""
from pathlib import Path
import math
import sys
import csv

def compare(path):
    assert (path/"trace.status").read_text().startswith("done")
    _,mode,r,u,*_= (path/"input").read_text().split()
    r,u = float(r),float(u)
    with (path/"trace.csv").open() as stream:
        a = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    if mode=="early":
        assert abs(a[-1]["t"]*r/u-10.5e-6)<1.e-12
        return [1000*r*r*u*u*sum(row[k] for row in a)/a[-1]["t"] for k in ("drag","lift")]
    l,b = a[-2:]
    assert l["z"]<1<=b["z"]
    def cross(k):
        return l[k]+(b[k]-l[k])*(1-l["z"])/(b["z"]-l["z"])
    vx,vz = u*cross("vx"),u*cross("vz")
    return [vx,vz,math.degrees(math.atan2(vz,vx)),cross("t")*r/u*1000,max(1-row["z"] for row in a)]

for batch in sys.argv[1:]:
    for path in sorted((Path("runs")/batch).iterdir()):
        tag,exe=path.name.split("-")
        if exe=="Original":
            continue
        ref = compare(path.with_name(tag+"-Original"))
        test = compare(path)
        print(batch,tag,"L1",*ref,"stiff",*test)
        if tag=="early":
            assert all(abs(q/s-1)<=.02 for q,s in zip(test,[.113916,1.233923]))
            assert all(abs(q/s-1)<=e for q,s,e in zip(test,[.10584,1.47],[.30,.20]))
        else:
            assert all(abs(q-s)<=e for q,s,e in zip(test,ref,[.1,.1,.05,.05]))
        print("pass")
