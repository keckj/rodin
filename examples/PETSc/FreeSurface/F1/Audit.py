# Distributed under the Boost Software License, Version 1.0.
"""Audit completed records, retain failed controls and check the recontact witness."""
import csv
import math
import os
from collections import Counter,defaultdict
from pathlib import Path
import shutil
import statistics

here = Path(__file__).parent
rows = []
place = defaultdict(list)
workers = defaultdict(list)
bound = 1.e-10
tags = dict(controls=42,water=71,fitted=42,moving=84)

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def write(name,items):
    path = Path("report")/name
    with path.open("w") as out:
        writer = csv.DictWriter(out,list(dict.fromkeys(k for r in items for k in r)),lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)
    shutil.copyfile(path,Path(os.environ["STORE"])/path)

def value(row,key):
    return float(row.get(key,0))

def worst(items,key):
    return max(abs(value(x,key)) for x in items)

for tag,count in tags.items():
    paths = sorted((Path("runs")/tag).iterdir())
    assert len(paths)==count,(tag,len(paths))
    for path in paths:
        for name in ("Checks.py","Water.py"):
            assert (path/name).read_bytes()==(here/name).read_bytes()
        code,elapsed = (path/"result").read_text().split()
        assert code=="0"
        r, = read(path/"values.csv")
        assert all(math.isfinite(float(v)) for k,v in r.items() if k not in ("case","mode"))
        key = r["case"],r["mode"]
        if (path/"steps.csv").exists():
            history = read(path/"steps.csv")
            assert len(history)==int(r["steps"])
            for name in ("volume","transport_P","kkt","ledger","momentum","mix_error","over","under"):
                assert float(r[name])==worst(history,name)
            for name in ("mixing","projection","min_p"):
                assert float(r[name])==min(float(x[name]) for x in history)
        errors = [k for k in ("kkt","momentum","ledger","mix_error","volume","transport_P","over",
                  "under","gcl","local","water_domain_error","cycle_error","ray_error","first_cut_error",
                  "second_kkt","second_ledger","second_momentum","response_error","solid_work_error",
                  "wall_residual","closed_flux","leak") if abs(value(r,k))>bound]
        errors += [k for k in ("mixing","projection","min_p") if value(r,k)<-bound]
        if r["case"] in ("impact","layers","dry"):
            errors += [k for k in ("outlet_error","impulse_error","speed_error") if value(r,k)>bound]
        if r["case"]=="gate":
            assert value(r,"rejoined_transfer")>0
        if r["case"]=="contact":
            errors.append("early load" if value(r,"early")>bound else "timing control")
        if r["case"]=="boundary" and value(r,"fit_inf")>bound:
            errors.append("shared vertex fit")
        if r["case"]=="split":
            if value(r,"min_orientation")<=0:
                errors.append("inversion")
            if value(r,"swept_error")>bound:
                errors.append("patch flux")
            if value(r,"negative_count")>0:
                errors.append("wall crossing")
            if value(r,"body_count")>0:
                errors.append("immediate recontact")
            if value(r,"line_only")>bound:
                errors.append("unsupported edge load")
        assert (path/"ready").read_bytes()==(path/"slot").read_bytes()
        duration,charge,pinned = (path/"worker").read_text().split()
        assert pinned=="True"
        numa,core = map(int,(path/"slot").read_text().split())
        workers[numa].append((float(charge)/float(elapsed),1/float(elapsed)))
        r.update(domain=numa,cpu=core,worker_cpu=float(charge)/float(elapsed))
        if (path/"placement").exists():
            for line in (path/"placement").read_text().splitlines():
                t,node,cpu,observed,local,remote,load,rate = map(float,line.split())
                place[int(node)].append((cpu!=observed,int(local),int(remote),load,rate))
        rows.append(dict(batch=tag,run=path.name,finding=" / ".join(errors) or "control",**r,elapsed_s=elapsed))
    print(tag,count,Counter(r["finding"] for r in rows if r["batch"]==tag))

for mode in ("node","face"):
    a = sorted([r for r in rows if r["case"]=="harmonic" and r["mode"]==mode],key=lambda r:int(r["n"]))
    for col in ("wall_rms","velocity_rms","work_error"):
        assert all(float(x[col])>float(y[col]) for x,y in zip(a,a[1:]))
for n in ("3","5"):
    a = sorted([r for r in rows if r["case"]=="piston" and r["n"]==n],key=lambda r:int(r["steps"]))
    assert all(value(x,"impulse_error")>value(y,"impulse_error") for x,y in zip(a,a[1:]))
for n in ("2","4","6"):
    a = [r for r in rows if r["case"]=="layers" and r["n"]==n]
    p,q = [r for r in a if r["mode"]=="remap"]
    assert abs(value(p,"impulse")-value(q,"impulse"))<bound
    assert min(abs(value(r,"target")-value(r,"impulse")) for r in (p,q))>bound
for name,a in [("fold",[r for r in rows if r["case"]=="fold" and r["mode"]!="node"]),
               ("controls",[r for r in rows if r["batch"]=="controls" and r["mode"]!="node"]),
               ("fitted",[r for r in rows if r["mode"] in ("event","fitted")])]:
    assert all(r["finding"]=="control" for r in a)
    print(name,len(a),"max", {k:worst(a,k) for k in ("kkt","momentum","ledger","gcl","mix_error",
          "volume","transport_P","over","cycle_error","impulse_error","speed_error","ray_error","response_error")})
    print("minimum", {k:min(value(r,k) for r in a) for k in ("min_p","projection","mixing")})
for node,samples in place.items():
    print("NUMA",node,"samples",len(samples),"miss,local,remote",*[sum(x[k] for x in samples) for k in range(3)],
          "median CPU,log B/s",*[statistics.median(x[k] for x in samples) for k in (3,4)])
    print("max_cpu",max(x[0] for x in workers[node]),"workers",len(workers[node]),"median CPU incl children, cases per second",*[statistics.median(x[k] for x in workers[node]) for k in (0,1)])
    assert not any(x[0] for x in samples)

# Re-evaluate the exact solid inequality from the archived launch points
# and velocities. Use a scalar path, independent of the array implementation.
witness = []
for r in rows:
    if r["batch"]!="moving":
        continue
    a = read(Path("runs/moving")/r["run"]/"children.csv")
    inside = []
    for q in a:
        if float(q["flat"])==0 or float(q["speed"])>=-bound:
            continue
        dt = float(r["probe_dt"])
        x,y,z = [float(q[c])+dt*float(q["u"+c]) for c in "xyz"]
        x -= 8*(1/int(r["steps"])+dt)*(max(0.,z-.5)-.0625)
        depth = min(1-abs(x),1-y,1-abs(z))
        assert abs(depth-float(q["penetration"]))<1.e-13
        if depth>1.e-12 and y>0:
            inside.append(depth)
    assert len(inside)==int(r["body_count"])
    if r["mode"]=="edgeforce":
        assert not inside and value(r,"line_only")>0
    else:
        assert inside
    if r["run"]=="substep-substep-2-1024":
        witness = a
        print("witness",max((q for q in a if float(q["flat"])),key=lambda q:float(q["penetration"])))
print("Cases",len(rows),"edge witness rows",len(witness))
write("f1-table.csv",rows)
write("f1-witness.csv",witness)
