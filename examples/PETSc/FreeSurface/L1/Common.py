# Distributed under the Boost Software License, Version 1.0.
"""Integrate both sets of archived forces over the same physical time."""
import csv
import math
import os
from pathlib import Path
import shutil

R=.0035
zones=["front","rear","sides","belly","upper"]


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with open(name,"w") as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    shutil.copy2(name,os.environ["STORE"])


def interval(t,t0,t1):
    return min(1.,max(0.,(t-t0)/(t1-t0)))


def travel(rows,t):
    j=next(i for i in range(1,len(rows)) if rows[i]["time"]>=t-1.e-12)
    a,b=rows[j-1],rows[j]
    q=interval(t,a["time"],b["time"])
    return {k:a[k]+q*(b[k]-a[k]) for k in ("z","vx","vz","ix","iz")}


def check(point,forces):
    for k,target in zip("BL",(-1000*point["ix"],1000*point["iz"])):
        actual=sum(forces[s+k] for s in zones)
        assert abs(actual-target)<1.e-7, (k,actual,target)


def e1_series(path):
    h=[{k:float(v) for k,v in a.items()} for a in read(path/"history.csv")]
    cuts=[]
    with open(path/"cuts.csv") as f:
        for a in csv.DictReader(f):
            i=int(a["step"])
            nx,ny,nz=[float(a[k]) for k in ("nx","ny","nz")]
            axis=max(range(3),key=lambda j:abs((nx,ny,nz)[j]))
            zone=("front" if nx>=0 else "rear") if axis==0 else "sides" if axis==1 else "belly" if nz<=0 else "upper"
            cuts.append((i,zone,-2000*float(a["ix"]),2000*float(a["iz"])))
    return h,cuts


def fitted(h,cuts,t):
    point=travel(h,t)
    force={s+k:0. for s in zones for k in "BL"}
    for i,zone,b,l in cuts:
        q=interval(t,h[i-1]["time"],h[i]["time"])
        force[zone+"B"]+=q*b
        force[zone+"L"]+=q*l
    check(point,force)
    area=sum(float(b["wet"])*max(0.,min(t,b["time"])-a["time"]) for a,b in zip(h,h[1:]))
    return point,force,1.e6*area/t


def captured(row,t,speed,theta):
    scale=1000*R**3*speed
    history=read(Path("runs")/row["batch"]/(row["run"]+".csv"))
    h=[dict(time=0,z=R,vx=speed*math.cos(theta),vz=-speed*math.sin(theta),ix=0,iz=0)]
    force={s+k:0. for s in zones for k in "BL"}
    areas={k:0 for k in ("loaded","full","film","wet")}
    for a in history:
        p=h[-1]
        stop=float(a["t"])*R/speed
        width=max(0.,min(stop,t)-p["time"])
        q=width/(stop-p["time"])
        for k in force:
            force[k]+=q*scale*1000*float(a[k])
        for k in areas:
            areas[k]+=width*float(a[k])*R**2*1.e6/t
        h.append(dict(time=stop,z=float(a["z"])*R,vx=speed*float(a["vx"]),vz=speed*float(a["vz"]),
                      ix=p["ix"]-scale*float(a["drag"]),iz=p["iz"]+scale*float(a["lift"])))
        if stop>=t:
            break
    point=travel(h,t)
    check(point,force)
    return point,force,areas


summary=[]
sectors=[]
for prior in read("e1-frozen.csv"):
    case=prior["case"]
    selected=[r for r in read("l1-frozen.csv") if r["case"]==case and r["use"]=="frozen_slip"]
    if not selected:
        continue
    h,cuts=e1_series(Path("frozen")/prior["run"])
    end=float(prior["exit_time_s"] or prior["last_time_s"])
    p,imp,area=fitted(h,cuts,end)
    assert abs(p["ix"]+float(prior["brake_Ns"]))<1.e-10
    assert abs(p["iz"]-float(prior["lift_Ns"]))<1.e-10
    assert abs(area-float(prior["mean_loaded_mm2"]))<1.e-7
    for r in selected:
        duration=float(r["time_ms"])*.001
        common=min(end,duration)
        a,f,loaded=fitted(h,cuts,common)
        b,g,areas=captured(r,common,float(prior["input_m_s"]),math.radians(float(prior["input_deg"])))
        out=dict(case=case,run=r["run"],E1_end=prior["event"],L1_end=r["event"],E1_ms=end*1000,
                 L1_ms=duration*1000,common_ms=common*1000,E1_loaded_mm2=loaded,
                 L1_loaded_mm2=areas["loaded"],L1_saturated_mm2=areas["full"],
                 L1_film_mm2=areas["film"],L1_fraction_mm2=areas["wet"])
        for label,point in zip(("E1","L1"),(a,b)):
            out[label+"_vx_m_s"]=point["vx"]
            out[label+"_vz_m_s"]=point["vz"]
            out[label+"_bottom_R"]=1-point["z"]/R
            out[label+"_B_mNs"]=-1000*point["ix"]
            out[label+"_L_mNs"]=1000*point["iz"]
        out["E1_remaining_B_mNs"]=1000*float(prior["brake_Ns"])-out["E1_B_mNs"]
        out["L1_remaining_B_mNs"]=float(r["B_mNs"])-out["L1_B_mNs"]
        summary.append(out)
        for s in zones:
            sector=dict(case=case,run=r["run"],common_ms=common*1.e3,sector=s)
            for k in "BL":
                for label,values in (("E1",f),("L1",g)):
                    sector[label+"_"+k+"_mNs"]=values[s+k]
                    sector[label+"_mean_"+k+"_N"]=values[s+k]/(common*1.e3)
            sectors.append(sector)
write("l1-common.csv",summary)
write("l1-common-sectors.csv",sectors)
print("Reintegrated E1 and L1",len(summary),"comparisons")
