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
    args=(path/"input").read_text().split()
    if args[0]=="trace":
        args=["balance",path.name.split("-")[1],"both","dual",args[3]]+args[1:]
    mode,law,stage,method,_,_,rad,u,angle,m,h,dr,L,end,dt,*_=args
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
    if mode=="balance" and "acceptedCorrection" not in a.dtype.names:
        row.update(status="invalid",law="default",method="S1",
                   reason="Missing S2_LAW at launch, no stage diagnostics. Recorded command was intended only.")
        print(path.name,row["reason"])
        return
    if mode=="balance":
        m=a.bodyMass[0]*1000*r**3
        row.update(mass=m,shape_dp=peak(a.shapeDP),shape_de=peak(a.shapeDE),
            peak_fsi=peak(a.residual),film_residual=peak(a.filmResidual),
            correction=peak(a.acceptedCorrection),min_J=min(a.minJ),min_capacity=min(a.minCapacity),
            min_trial_lossP=min(a.lossP-a.acceptedCorrection),constraint=a.constraintWork[-1])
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
        row["wall_check"]=peak(np.cumsum(a.wallP+a.wallF-gravity_shift)-a.work+(a.shapeWork if mode=="balance" else 0))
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
    if mode in ("brake","withdraw","prewet") and status=="0":
        mask=a.t>end-.25+1.e-9
        row.update(released=bool(np.all(a.z[mask]>1) and peak(a.loadedAbs[mask])<=1.e-10),
            tail_load=peak(a.loadedAbs[mask]),tail_pull=sum(a.pull[mask]))
    row["time_ms"]=a.t[-1]*1000*r/u
    row["energy_J"]=a.energy[-1]*E
    row["projection_J"]=(row["lossP"]+row["lossF"])*E
    row["mix_J"]=row["mixStep"]*E
    row["reported_projection_J"]=a.projection[-1]*E
    row["max_iterations"]=max(a.iter)
    row["max_nodes"]=max(a.nodes)
    row["tail_film"]=a.film[-1]
    row["first_load"]=a.t[wet[0]] if len(wet) else ""
    if mode=="balance":
        row["combined"]=peak(a.shapeDE+a.dE+M*(a.vx**2+a.vz**2-1)/2+a.work-gravity)
        row["pass_energy"] &= row["combined"]<1.e-6 and row["peak_fsi"]<=1.e-6 and row["film_residual"]<=1.e-10 and max(row["shape_dp"],row["shape_de"])<1.e-6
    if mode in ("drop","early","shot","tangent"):
        row["brake_N"]=row["brake_Ns"]*u/r/a.t[-1]
        row["lift_N"]=row["lift_Ns"]*u/r/a.t[-1]
    if mode=="drop" and status=="0":
        assert abs(a.t[-1]-1)<1.e-10 and len(a)%20==0
        cf=2/(np.pi*dt)
        win=len(a)//20
        row.update(peak=max(np.convolve(a.lift,np.ones(win),"valid"))*cf/win,
            late=np.mean(a.lift[len(a)//2:])*cf,mean=np.mean(a.lift)*cf,
            lateral=np.mean(a.drag)*cf,steep=sum(a.steep))
        row.update({f"bin{i+1}":float(np.mean(x)*cf) for i,x in enumerate(np.split(a.lift,5))})
    if mode=="shot":
        row["depth"]=1-min(a.z)
        row["event"]="failed" if status!="0" else "limit"
        if status=="0" and a.z[-1]>=1 and a.z[-2]<1:
            def at(q):
                return np.interp(1,a.z[-2:],q[-2:])
            vx,vz=u*at(a.vx),u*at(a.vz)
            row.update(event="exit",vx_m_s=vx,vz_m_s=vz,speed_m_s=math.hypot(vx,vz),
                       theta_deg=math.degrees(math.atan2(vz,vx)),exit_ms=at(a.t)*1000*r/u)
        elif status=="0" and a.z[-1]<=-.25:
            row["event"]="depth"
    if mode in ("brake","withdraw","prewet","shot","balance") or row["batch"] in ("A1","E3"):
        folder=report/"s2-history"
        folder.mkdir(exist_ok=True)
        ts=np.diff(np.r_[0,a.t])*r/u
        keys="time_ms z_R vx_m_s vz_m_s brake_N lift_N film_lift_N abs_load_N tensile_N film_R2 wall_W water_W pressure_loss_J film_loss_J mixing_J projection_J".split()
        with (folder/(row["batch"]+"-"+path.name+".csv")).open("w") as out:
            writer=csv.writer(out,lineterminator="\n")
            writer.writerow(keys)
            writer.writerows(zip(a.t*r*1000/u,a.z,a.vx*u,a.vz*u,a.drag*P/ts,a.lift*P/ts,a.filmLift*P/ts,a.loadedAbs*P/ts,
                a.pull*P/ts,a.film,a.wallPower*E*u/r,a.waterPower*E*u/r,
                a.lossP*E,a.lossF*E,a.mixStep*E,np.cumsum(a.lossP+a.lossF)*E))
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
identifier="table" if "all" in sys.argv else sys.argv[1]
with (report/("s2-"+identifier+".csv")).open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for row in rows:
    if row["method"] in ("original","donor") and row["stage"]!="film" and row.get("n"):
        print(row["batch"],row["mode"],row["stage"],*(k+"=%.5g"%row[k] for k in "lossP graph norm gap carrier frame geometry light".split()))
