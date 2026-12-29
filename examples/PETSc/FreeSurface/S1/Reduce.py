# Distributed under the Boost Software License, Version 1.0.
"""Reintegrate water and body budgets and score completed records in SI units."""
import csv
import filecmp
import math
import os
from pathlib import Path
import sys
import numpy as np

store = Path(os.environ["STORE"])
report = store/"report"
report.mkdir(exist_ok=True)
curves = report/"s1-histories"
curves.mkdir(exist_ok=True)

def save(path,rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream,lineterminator="\n",fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)

def peak(x):
    return float(np.max(np.abs(x)))

def score(path,row):
    _,mode,r,u,angle,m,h,dr,outer,end,step,scheme,skin = (path/"input").read_text().split()
    r,u,angle,m,h,step = map(float,(r,u,angle,m,h,step))
    row.update(mode=mode,radius_m=r,U=u,angle_deg=angle,h_R=h,dt_R_U=step,
               dt_us=step*r/u*1.e6,scheme=scheme)
    data = path/"trace.csv"
    if not data.exists() or len(data.read_text().splitlines())<2:
        row.update(steps=0,event="failed")
        return
    a = np.atleast_1d(np.genfromtxt(data,delimiter=",",names=True)).view(np.recarray)
    assert all(np.isfinite(a[k]).all() for k in a.dtype.names)
    mass = 1000*r**3
    energy = mass*u*u
    seconds = a.t*r/u
    dt = np.diff(np.r_[0,seconds])
    t = seconds*1000
    coupled = "shapeDE" in a.dtype.names
    free = mode in ("shot","soft","balance")
    M = a.bodyMass[0] if coupled else m/mass
    row.update(steps=len(t),last_ms=t[-1],steps_s=len(t)/row["seconds"],
               max_dm=peak(a.dm),max_dx=peak(a.dx),max_dz=peak(a.dz),
               max_dE=peak(a.dE),max_over=peak(a.over),max_speed_U=peak(a.umax),
               work_J=energy*a.work[-1],mixing_J=energy*a.mixing[-1],
               projection_J=energy*a.projection[-1],water_J=energy*a.energy[-1])
    ok = max(peak(a[k]) for k in ["dm","dx","dz","dE","over"])<1.e-7
    vx0,vz0 = math.cos(math.radians(angle)),-math.sin(math.radians(angle))
    if free:
        dp = np.hypot(M*(a.vx-vx0)+np.cumsum(a.drag),
                      M*(a.vz-vz0+9.81*seconds/u)-np.cumsum(a.lift))
        gravity = -M*9.81/u*np.cumsum(dt*(a.vz+np.r_[vz0,a.vz[:-1]])/2)
        de = M*(a.vx**2+a.vz**2-1)/2+a.work-gravity
        row.update(body_kg=M*mass,translation_dp=peak(dp),translation_de=peak(de))
        ok &= max(peak(dp),peak(de))<1.e-6
    if coupled:
        shape = a.shapeWork
        row.update(min_J=min(a.minJ),min_capacity=min(a.minCapacity),
                   max_displacement_R=max(a.maxDisp),max_compression=max(a.compression),
                   shape_dp=peak(a.shapeDP),shape_de=peak(a.shapeDE),
                   shape_work_J=energy*shape[-1],solid_loss_J=energy*a.solidLoss[-1],
                   stored_J=energy*a.stored[-1],solid_K_J=energy*a.solidK[-1],
                   net_projection_J=energy*(a.projection[-1]-shape[-1]),
                   fsi_peak=max(a.fsi),fsi_mean=np.mean(a.fsi),
                   fsi_residual=peak(a.residual),bisections=a.bisections[-1])
        ok &= max(peak(a.shapeDP),peak(a.shapeDE),peak(a.residual))<=1.e-6
        if free:
            row["combined_de"] = peak(a.dE+de+a.shapeDE)
        if "repairs" in a.dtype.names:
            row["repairs"] = a.repairs[-1]
        if "multiple" in a.dtype.names:
            row.update(multi_peak=max(a.multiple),multi_steps=np.count_nonzero(a.multiple),
                       max_separation_R=max(a.separation),extended_steps=np.count_nonzero(a.fsi>=60))
        if "constraintWork" in a.dtype.names:
            row["constraint_J"] = energy*a.constraintWork[-1]
        if "filmResidual" in a.dtype.names:
            row["film_residual"] = peak(a.filmResidual)
            ok &= row["film_residual"]<=1.e-10
    row["ledger"] = "pass" if ok else "fail"
    row["event"] = "end" if row["status"]=="done" else "failed"
    if mode=="still":
        return
    depth = -(a.z+(a.low if coupled else -1))
    row.update(depth_R=max(depth),depth_mm=max(depth)*1000*r,
               brake_Ns=mass*u*sum(a.drag),lift_Ns=mass*u*sum(a.lift))
    if mode=="early":
        row.update(mean_brake_N=row["brake_Ns"]/seconds[-1],mean_lift_N=row["lift_Ns"]/seconds[-1])
    if mode=="shot" and row["event"]=="end":
        if a.z[-1]<1:
            row["event"]="immersed" if a.z[-1]<=-.25 else "limit"
            return
        def cross(x):
            return np.interp(1,a.z[-2:],x[-2:])
        vx,vz=u*cross(a.vx),u*cross(a.vz)
        row.update(event="exit",exit_ms=cross(t),vx_m_s=vx,vz_m_s=vz,
                   exit_speed=math.hypot(vx,vz),exit_deg=math.degrees(math.atan2(vz,vx)))
    if mode not in ("soft","balance"):
        return
    x = np.cumsum(dt*a.vx*u)
    z = a.z*r
    force = mass*u/dt
    history = curves/(row["run"]+".csv")
    net = energy*(a.projection-a.shapeWork)
    loss = net+energy*a.mixing
    row.update(numerical_loss_J=loss[-1],min_numerical_loss_J=min(loss),
               initial_K_J=energy*M/2,peak_gain_J=max(-np.diff(np.r_[0,loss])))
    save(history,[dict(time_ms=t[j],centre_x_m=x[j],centre_z_m=z[j],vx_m_s=u*a.vx[j],
        vz_m_s=u*a.vz[j],depth_mm=depth[j]*r*1000,compression=a.compression[j],
        brake_N=force[j]*a.drag[j],lift_N=force[j]*a.lift[j],
        film_lift_N=a.filmLift[j]*force[j],pressure_lift_N=(a.lift[j]-a.filmLift[j])*force[j],
        angle_from_up_deg=math.degrees(math.atan2(a.drag[j],a.lift[j]))
              if a.drag[j] or a.lift[j] else "",
        normal_Ns=a.normal[j]*mass*u,pressure_area_mm2=a.loaded[j]*r*r*1.e6,
        film_area_mm2=a.film[j]*r*r*1.e6,min_J=a.minJ[j],min_capacity=a.minCapacity[j],
        fsi=a.fsi[j],residual=a.residual[j],
        projection_J=net[j],mixing_J=energy*a.mixing[j],numerical_loss_J=loss[j],
        shape_work_J=energy*a.shapeWork[j],water_K_J=energy*a.energy[j],
        solid_K_J=energy*a.solidK[j],stored_J=energy*a.stored[j],
        translation_K_J=energy*M*(a.vx[j]**2+a.vz[j]**2)/2,solid_loss_J=energy*a.solidLoss[j],
        energy_residual_J=energy*(a.dE[j]+de[j]+a.shapeDE[j])) for j in range(len(t))])
    if mode!="soft":
        return
    tag = path.name.split("-")[0]
    row["case"] = tag
    wet = np.flatnonzero(a.normal>0)
    if len(wet):
        start = t[wet[0]]-dt[wet[0]]*1000
        row.update(first_ms=start,last_load_ms=t[wet[-1]],observed_span_ms=t[wet[-1]]-start)
        cum=np.cumsum(a.normal)
        row.update(saved_t99_ms=t[np.searchsorted(cum,.99*cum[-1])]-start,
                   last_brake_N=force[-1]*a.drag[-1],last_lift_N=force[-1]*a.lift[-1],
                   last_film_lift_N=force[-1]*a.filmLift[-1],last_pressure_lift_N=force[-1]*(a.lift[-1]-a.filmLift[-1]),
                   last_depth_mm=depth[-1]*r*1000,last_vx=a.vx[-1]*u,last_vz=a.vz[-1]*u,
                   loaded_steps=len(wet),peak_lift_N=max(force*a.lift),peak_brake_N=max(force*a.drag))
        upward=np.flatnonzero((depth[1:]<=0)&(depth[:-1]>0))
        if len(upward):
            k=upward[0]
            row["bottom_return_ms"]=t[k]+(t[k+1]-t[k])*depth[k]/(depth[k]-depth[k+1])
    if row["status"]!="done":
        return
    assert abs(t[-1]-30)<1.e-6
    if tag=="V2":
        w = -u*vz0
        tau = 4/(w+math.sqrt(w*w+.004*9.81))
        grid = tau+np.linspace(16,28,25)
        assert grid[-1]<=t[-1]
        fx,fz = [np.polyfit(grid,np.interp(grid,t,q*1000),1)[0] for q in (x,z)]
        row.update(fit_vx=fx,fit_vz=fz,fit_et=fx/(u*vx0),fit_en=-fz/(u*vz0))
    row["event"]="unresolved"
    if not len(wet):
        return
    groups = np.split(wet,np.flatnonzero(np.diff(wet)>1)+1)
    for i,group in enumerate(groups):
        k=group[-1]
        last=groups[i+1][0]-1 if i+1<len(groups) else len(t)-1
        if t[last]-t[k]<2-1.e-7 or a.vz[k]<=0 or max(-depth[k+1:last+1])<=0:
            continue
        total = np.cumsum(a.normal[:k+1])
        row.update(event="exit",exit_ms=t[k],duration_ms=t[k]-start,
                   t99_ms=t[np.searchsorted(total,.99*total[-1])]-start,
                   vx_m_s=a.vx[k]*u,vz_m_s=a.vz[k]*u,et=a.vx[k]/vx0,en=-a.vz[k]/vz0,
                   exit_speed=u*math.hypot(a.vx[k],a.vz[k]),
                   exit_deg=math.degrees(math.atan2(a.vz[k],a.vx[k])))
        break

rows=[]
for batch in sorted(Path("runs").iterdir()):
    if sys.argv[1:] and batch.name not in sys.argv[1:]:
        continue
    for path in sorted(batch.iterdir()):
        if not (path/"result").exists():
            print("unfinished",path)
            continue
        for f in path.iterdir():
            assert filecmp.cmp(f,store/f,shallow=False),f
        code,elapsed,*msg = (path/"result").read_text().split()
        row = dict(run=batch.name+"_"+path.name,status="done" if code=="0" else "failed",
                   seconds=float(elapsed),case=path.name,program=Path((path/"command").read_text().split()[0]).name)
        if code!="0":
            row["reason"]=" ".join(msg) or (path/"log").read_text().strip().splitlines()[-1]
        if (path/"placement").exists():
            sample = np.atleast_2d(np.loadtxt(path/"placement"))
            row.update(domain=int(sample[0,1]),cpu=int(sample[0,2]),samples=len(sample),
                       cpu_miss=np.sum(sample[:,2]!=sample[:,3]),local=sum(sample[:,4]),
                       remote=sum(sample[:,5]),cpu_fraction=sample[-1,6],bytes_s=sample[-1,7])
        if path.name=="tangent":
            with (path/"log").open() as f:
                row.update(list(csv.DictReader(f))[-1])
            row["mode"]="derivative"
        elif (path/"input").stat().st_size:
            score(path,row)
        else:
            row["mode"]=path.name
            if row["status"]=="done":
                if path.name.startswith(("added","gcl")):
                    with (path/"log").open() as f:
                        row.update(next(csv.DictReader(f)))
                elif path.name in ("p1","q2","dry","analytic","flooded"):
                    with (store/"logs"/("mode-"+batch.name)).open() as f:
                        fields = next(line for line in f if line.startswith(path.name)).split()
                    row.update(dict(zip(fields[1::2],fields[2::2])))
        print(*(row.get(k,"-") for k in ("run","status","last_ms","ledger","event","depth_R",
            "max_compression","fsi_peak","fsi_residual","shape_de","duration_ms","et","en","fit_et","fit_en")))
        rows.append(row)
save(report/"s1-table.csv",rows)
print("compared to archive",len(rows),"attempts")
