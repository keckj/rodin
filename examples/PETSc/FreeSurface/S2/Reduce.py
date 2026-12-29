# Distributed under the Boost Software License, Version 1.0.
"""Integrate stage losses and check the water ledger independently."""
import csv, math, sys, os, filecmp
from pathlib import Path
import numpy as np
from statistics import median

store=Path(os.environ["STORE"])
report=store/"report"
report.mkdir(exist_ok=True)
rows=[]
def peak(v):
    return float(np.max(np.abs(v)))

def reduce(path):
    for f in path.iterdir():
        assert filecmp.cmp(f,store/f,shallow=False),f
    status,elapsed,*msg=(path/"result").read_text().split()
    mode,law,stage,method,_,_,rad,u,angle,m,h,dr,L,end,dt,*_=(path/"input").read_text().split()
    r,u,angle,m,h,L,end,dt=map(float,(rad,u,angle,m,h,L,end,dt))
    row=dict(batch=path.parent.name,case=path.name,mode=mode,law=law,stage=stage,
             method=method,R=r,U=u,mass=m,h=h,dt=dt,L=L,end=end,seconds=float(elapsed),
             status="done" if status=="0" else "failed",reason="" if status=="0" else (path/"log").read_text()[-450:].strip().replace("\n"," "))
    if (path/"placement").exists():
        s=np.atleast_2d(np.loadtxt(path/"placement"))
        row.update(domain=int(s[0,1]),cpu=int(s[0,2]),samples=len(s),miss=sum(s[:,2]!=s[:,3]),
                   local=sum(s[:,4]),remote=sum(s[:,5]),cpu_fraction=s[-1,6],bytes_s=s[-1,7])
    rows.append(row)
    data=path/"trace.csv"
    if not data.exists() or len(data.read_text().splitlines())<2:
        print(path.name,row["reason"])
        return
    a=np.atleast_1d(np.genfromtxt(data,delimiter=",",names=True)).view(np.recarray)
    missing=[k for k in a.dtype.names if not np.isfinite(a[k]).all()]
    if missing:
        row.update(status="invalid",reason="Nonfinite "+",".join(missing))
        print(path.name,row["reason"])
        return
    E=1000*r**3*u*u
    P=E/u
    row.update(n=len(a),last=a.t[-1],steps_s=len(a)/float(elapsed),max_u=peak(a.umax),
        energy_unit_J=E,over=peak(a.over),last_z=a.z[-1],last_vx=a.vx[-1],last_vz=a.vz[-1],
        brake_Ns=sum(a.drag)*P,lift_Ns=sum(a.lift)*P)
    for k in "dm dx dz dE defect filmDefect".split():
        row["max_"+k]=peak(a[k])
    for k in "wallP fluidP lossP wallF fluidF lossF mixStep graph norm bodyNorm gap slack carrier frame geometry light loadedAbs pull".split():
        row[k]=float(sum(a[k]))
    for k in ("lossP","lossF","mixStep"):
        row["gross_"+k]=sum(abs(a[k]))
        row["min_"+k]=min(a[k])
        row["gains_"+k]=sum(a[k]<-1.e-9)
    row["gross_projection"]=row["gross_lossP"]+row["gross_lossF"]
    row["fluid_check"]=peak(np.cumsum(a.fluidP+a.fluidF)-(a.work-a.projection))
    row["mix_check"]=peak(np.cumsum(a.mixStep)-a.mixing)
    if mode!="stretch":
        gravity_shift=9.81*r/u**2*np.diff(np.r_[0,a.t])*a.lift/2 if m else 0
        row["wall_check"]=peak(np.cumsum(a.wallP+a.wallF-gravity_shift)-a.work)
    if m:
        M=m/(1000*r**3)
        g=9.81*r/u**2
        dx=M*(a.vx-math.cos(math.radians(angle)))+np.cumsum(a.drag)
        dz=M*(a.vz+math.sin(math.radians(angle))+g*a.t)-np.cumsum(a.lift)
        row["body_dp"]=peak(np.hypot(dx,dz))
        gravity=-M*g*np.cumsum(np.diff(np.r_[0,a.t])*(a.vz+np.r_[-math.sin(math.radians(angle)),a.vz[:-1]])/2)
        row["body_de"]=peak(M*(a.vx**2+a.vz**2-1)/2+a.work-gravity)
    row["ledger"]=max(row.get(k,0) for k in "max_dm max_dx max_dz max_dE max_defect max_filmDefect over wall_check fluid_check mix_check body_dp body_de".split())
    row["pass_energy"]=status=="0" and row["ledger"]<1.e-7 and min(row["min_lossP"],row["min_lossF"])>=-1.e-9
    wet=np.flatnonzero(a.loadedAbs>1.e-10)
    row.update(last_load=a.t[wet[-1]] if len(wet) else 0,final_load=a.loadedAbs[-1],
               last_film=a.film[-1],peak_film=max(a.film))
    if mode in ("brake","withdraw") and status=="0":
        mask=a.t>end-.25+1.e-9
        row.update(released=bool(np.all(a.z[mask]>1) and peak(a.loadedAbs[mask])<=1.e-10),
            tail_load=peak(a.loadedAbs[mask]),tail_pull=sum(a.pull[mask]))
    j=np.argmin(a.lossP)
    for k in "t wallP fluidP lossP graph norm bodyNorm gap slack carrier frame geometry light".split():
        row["worst_"+k]=a[k][j]
    print(path.parent.name,path.name.split("-")[0],stage,h,law,
          *(f"{row[k]:.6g}" for k in "gross_projection gross_mixStep min_lossP min_lossF ledger".split()),row.get("released",""),row["reason"][:90])

for batch in sorted(Path("runs").iterdir()):
    if "all" not in sys.argv and batch.name not in sys.argv[1:]:
        continue
    for p in sorted(batch.iterdir()):
        if (p/"result").exists():
            reduce(p)
with (report/("s2-"+sys.argv[1]+".csv")).open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for row in rows:
    if row["method"] in ("original","donor") and row["stage"]!="film" and row.get("n"):
        print(row["batch"],row["mode"],row["stage"],*(k+"=%.5g"%row[k] for k in "lossP graph norm gap carrier frame geometry light".split()))
