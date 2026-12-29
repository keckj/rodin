# Distributed under the Boost Software License, Version 1.0.
"""Integrate signed sphere loads and compare at the first return to still water."""
import csv
import math
import os
from pathlib import Path
import shutil
import sys
from Peak import peak

sectors = ("front", "rear", "sides", "belly", "upper")
store = Path(os.environ["STORE"])


def save(name, table):
    fields = list(dict.fromkeys(k for row in table for k in row))
    with open(name,"w") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,lineterminator="\n")
        writer.writeheader()
        for row in table:
            writer.writerow({k:f"{v:.11g}" if isinstance(v,float) else v for k,v in row.items()})
    shutil.copy2(name,store)


def data(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def reduce(folder,job):
    name,mode,r,u,angle,m,h,dr,extent,tend,dt,scheme,skin=job.split()
    r,u,angle,m,h,dr,extent,tend,dt=map(float,(r,u,angle,m,h,dr,extent,tend,dt))
    case=name.split("_")[0]
    unit=1000*r**3
    scale=unit*u
    f=folder/(name+".status")
    status=f.read_text().strip() if f.exists() else "interrupted"
    done=status.startswith("done")
    table=folder/(name+".csv")
    rows=[{k:float(v) for k,v in a.items()} for a in data(table)] if table.exists() else []
    result=dict(batch=folder.name,case=case,binary=(folder/"program").read_text().strip(),
                h_R=h,dr_R=dr,dt_U_R=dt,dt_us=dt*r/u*1e6,outer_R=extent,
                scheme=int(scheme) if scheme.isdecimal() else scheme,skin="ITTC" if int(skin) else "slip",
                status=status.split(" seconds=")[0],steps=len(rows),
                wall_s=float(status.split(" seconds=")[1]) if " seconds=" in status else "",
                run=name,initial_speed_m_s=u,angle_in_deg=angle if mode!="still" else "",R_m=r,mass_kg=m)
    if mode=="still":
        result["initial_speed_m_s"]=0
    radius,spacing=1.,dr
    while radius<extent:
        radius+=spacing
        spacing*=1.16
    result["actual_outer_R"]=radius
    result["use"]=("failed" if not done else "verification" if mode!="shot" else
                   {"P1b":"reject_tangent","P3":"reject_late_and_instability","P13":"diagnostic_pressure_gain"}.get(result["binary"],"review"))
    if not rows:
        return result,[]
    start=dict(t=0,z=1,vx=math.cos(math.radians(angle)),vz=-math.sin(math.radians(angle)))
    last=rows[-1]
    prev=rows[-2] if len(rows)>1 else start
    exit_found=done and mode=="shot" and last["z"]>=1 and prev["z"]<1 and last["vz"]>0
    event=("failed" if not done else "exit" if exit_found else "depth_limit"
           if mode=="shot" and last["z"]<=-.25 else "duration")
    frac=(1-prev["z"])/(last["z"]-prev["z"]) if exit_found else 1
    def interp(key):
        return prev[key]+frac*(last[key]-prev[key])
    def total(key):
        return math.fsum(a[key] for a in rows[:-1])+frac*last[key]
    duration=interp("t")*r/u
    brake=scale*total("drag")
    lift=scale*total("lift")
    speed=u*math.hypot(interp("vx"),interp("vz"))
    result.update(event=event,nodes=int(last["nodes"]),time_ms=duration*1e3,depth_R=1-min(a["z"] for a in rows),
                  last_z_R=last["z"],vx_m_s=u*interp("vx"),vz_m_s=u*interp("vz"),
                  B_mNs=brake*1e3,L_mNs=lift*1e3,mean_B_N=brake/duration,mean_L_N=lift/duration,
                  steep_mNs=scale*total("steep")*1e3)
    for k in ("wet","loaded","full","film"):
        if k=="film" and int(scheme)<18:
            continue
        if k in last:
            result["mean_"+k+"_mm2"]=total(k)*r*r*1e6/(len(rows)-1+frac)
            result["peak_"+k+"_mm2"]=max(a[k] for a in rows)*r*r*1e6
    for k in ("suction","filmLift"):
        if k=="filmLift" and int(scheme)<18:
            continue
        if k in last:
            result[k+"_mNs"]=scale*total(k)*1e3
    for k in ("dm","dx","dz","dE","over","umax","iter"):
        result["max_"+k]=max(abs(a[k]) for a in rows)
    for k in ("work","projection","mixing","energy"):
        result[k+"_J"]=last[k]*scale*u
    if m:
        result["closure_Ns"]=max(abs(m*u*(start["vx"]-interp("vx"))-brake),
                                  abs(m*u*(interp("vz")-start["vz"])+m*9.81*duration-lift))
    if exit_found:
        result.update(exit_speed_m_s=speed,exit_angle_deg=math.degrees(math.atan2(interp("vz"),interp("vx"))))
        # Last interval and one camera frame before the interpolated return.
        result["final_B_N"]=last["drag"]*scale*u/(dt*r)
        result["final_L_N"]=last["lift"]*scale*u/(dt*r)
        frame_time=interp("t")-.0001*u/r
        if frame_time>0:
            j=next(i for i,row in enumerate(rows) if row["t"]>=frame_time)
            a,b=(rows[j-1] if j else start),rows[j]
            weight=(frame_time-a["t"])/(b["t"]-a["t"])
            result["frame_before_dvx_m_s"]=u*(a["vx"]+weight*(b["vx"]-a["vx"])-interp("vx"))
        result["x_exit_mm"]=1000*r*(math.fsum(a["vx"]*dt for a in rows[:-1])+last["vx"]*dt*frac)
        result["body_loss_J"]=.5*m*(u**2-speed**2)
    if done and mode=="early":
        result.update(error_B_pct=100*(brake/duration/.10584-1),error_L_pct=100*(lift/duration/1.470-1))
    if mode=="shot":
        imin=min(range(len(rows)),key=lambda i:rows[i]["z"])
        result["deepest_ms"]=1000*r*rows[imin]["t"]/u
        result["B_to_deepest_mNs"]=1000*scale*math.fsum(a["drag"] for a in rows[:imin+1])
        result["L_to_deepest_mNs"]=1000*scale*math.fsum(a["lift"] for a in rows[:imin+1])
        result["z_at_crossing_R"]=interp("z") if exit_found else ""
        result["min_center_R"]=rows[imin]["z"]
        result["bottom_depth_mm"]=result["depth_R"]*1000*r
    if done and mode=="steep":
        result["CF_mean_peak"],result["peak_t_U_R"],result["CF_raw_peak"]=peak(rows)
        result["CF_late"]=4*math.fsum(a["lift"] for a in rows[len(rows)//2:])/math.pi
        result["CF_integral"]=2*total("lift")/math.pi
        result["signed_steep"]=total("steep")
    if mode=="tangent":
        result.update(spurious_dvx=brake/.001397,spurious_dvz=lift/.001397)
    forces=[]
    for sector in sectors:
        b,l=[scale*total(sector+k) for k in "BL"]
        forces.append(dict(batch=folder.name,run=name,event=event,case=case,h_R=h,dt_U_R=dt,use=result["use"],
                           scheme=scheme,skin=result["skin"],outer_R=extent,sector=sector,B_mNs=b*1000,
                           L_mNs=l*1000,mean_B_N=b/duration,mean_L_N=l/duration))
    result["sector_error_Ns"]=max(abs(sum(a[k+"_mNs"] for a in forces)*.001-target)
                                  for k,target in zip("BL",(brake,lift)))
    return result,forces



def compare(table,zones):
    prior={r["case"]:r for r in data("e1-frozen.csv")}
    parts=data("e1-accuracy-zones.csv")
    comparison=[]
    sector_table=[]
    for a in table:
        if not a["case"].startswith("W"):
            continue
        p=prior[a["case"]]
        def get(k):
            return float(p[k]) if p.get(k) else None
        comp={k:a.get(k,"") for k in ("batch","case","binary","run","use","status","scheme","skin","h_R","dr_R","dt_U_R","outer_R","event","depth_R",
                              "time_ms","vx_m_s","vz_m_s","B_mNs","L_mNs","mean_B_N","mean_L_N","mean_full_mm2","mean_loaded_mm2","mean_wet_mm2","mean_film_mm2","max_dE","max_umax")}
        for col in ("bottom_depth_mm","min_center_R","deepest_ms","B_to_deepest_mNs","L_to_deepest_mNs"):
            comp[col]=a.get(col,"")
        comp.update(observed=p["measured_event"],E1_event=p["event"],E1_depth_R=get("depth_R"),
                    E1_area_mm2=get("mean_loaded_mm2"),E1_vx_m_s=get("exit_vx_m_s"),
                    E1_vz_m_s=get("exit_vz_m_s"),E1_x_exit_R=get("exit_x_R"),
                    E1_speed=get("exit_m_s"),E1_angle=get("exit_deg"),measured_speed=get("measured_exit_m_s"),
                    measured_angle=get("measured_exit_deg"),measured_vx_m_s=get("measured_vx_out_m_s"))
        if p["event"]!="exit":
            comp.update(E1_stop_ms=1000*get("last_time_s"),E1_stop_vx_m_s=get("last_vx_m_s"),
                        E1_stop_vz_m_s=get("last_vz_m_s"))
        for source,target in (("exit_time_s","E1_time_ms"),("observed_duration_s","measured_time_ms"),
                              ("inferred_brake_Ns","inferred_B_mNs"),("inferred_lift_Ns","inferred_L_mNs"),
                              ("inferred_dpz_Ns","inferred_dpz_mNs"),("brake_Ns","E1_B_mNs"),("lift_Ns","E1_L_mNs")):
            if get(source) is not None:
                comp[target]=get(source)*1000
        if comp["measured_speed"]:
            comp["inferred_vz_m_s"]=comp["measured_speed"]*math.sin(math.radians(comp["measured_angle"]))
        if a.get("event")=="exit":
            comp.update(speed=a["exit_speed_m_s"],angle=a["exit_angle_deg"])
            for col in ("final_B_N","final_L_N","frame_before_dvx_m_s","x_exit_mm","body_loss_J"):
                comp[col]=a[col]
            if comp["measured_vx_m_s"]:
                comp.update(vx_excess=a["vx_m_s"]-comp["measured_vx_m_s"],
                            vz_error=a["vz_m_s"]-comp["inferred_vz_m_s"],
                            speed_error=comp["speed"]-comp["measured_speed"],
                            angle_error=comp["angle"]-comp["measured_angle"],
                            allowance=max(.5,.1*(get("input_m_s")-comp["measured_speed"])))
                comp["inside_measured"]=abs(comp["speed_error"])<=comp["allowance"] and abs(comp["angle_error"])<=.30
            if comp["E1_vx_m_s"]:
                comp["vx_minus_E1"]=a["vx_m_s"]-comp["E1_vx_m_s"]
                if comp.get("allowance"):
                    comp["inside_E1_vx"]=abs(comp["vx_minus_E1"])<=comp["allowance"]
        if comp.get("E1_time_ms"):
            for k in ("B","L"):
                comp["E1_mean_"+k+"_N"]=comp["E1_"+k+"_mNs"]/comp["E1_time_ms"]
        if comp.get("measured_time_ms"):
            for k in ("B","L"):
                comp["inferred_mean_"+k+"_N"]=comp["inferred_"+k+"_mNs"]/comp["measured_time_ms"]
        comparison.append(comp)
    for a in zones:
        if not a["case"].startswith("W"):
            continue
        p=prior[a["case"]]
        group=[q for q in parts if q["run"]==p["run"] and q["sector"]==("top" if a["sector"]=="upper" else a["sector"])]
        c=dict(a)
        if group and p["event"]=="exit":
            for k in ("B","L"):
                field=k+"_mNs"
                c["E1_"+field]=sum(float(q[field]) for q in group)
                if p["exit_time_s"]:
                    c["E1_mean_"+k+"_N"]=c["E1_"+field]/(1000*float(p["exit_time_s"]))
        sector_table.append(c)
    save("l1-comparison.csv",comparison)
    save("l1-sectors.csv",sector_table)


if len(sys.argv)>1:
    # Preview completed cases without changing the tables during a batch.
    for batch in sys.argv[1:]:
        folder=Path("runs")/batch
        for job in (folder/"inputs").read_text().splitlines():
            path=folder/(job.split()[0]+".status")
            if not path.exists() or not path.read_text().startswith("done"):
                continue
            row,_=reduce(folder,job)
            print(row["run"],row["event"],*(f"{row[key]:.6g}" if key in row else "-" for key in
                  ("vx_m_s","vz_m_s","exit_speed_m_s","exit_angle_deg","depth_R","time_ms",
                   "mean_full_mm2","mean_film_mm2","B_mNs","L_mNs","projection_J","mixing_J","work_J","body_loss_J")))
    sys.exit(0)

table=[]
zones=[]
for folder in sorted(Path("runs").iterdir(),key=lambda d:(d/"inputs").stat().st_mtime):
    if not (store/folder).is_dir():
        print("pending",folder)
        continue
    for file in ("inputs","program","placement"):
        assert (folder/file).read_bytes()==(store/folder/file).read_bytes()
    for job in (folder/"inputs").read_text().splitlines():
        rec,forces=reduce(folder,job)
        table.append(rec)
        zones.extend(forces)
        for suff in (".csv",".status"):
            f=folder/(job.split()[0]+suff)
            assert f.read_bytes()==(store/f).read_bytes(), f
save("l1-table.csv",table)
save("l1-loads.csv",zones)
compare(table,zones)
print("rows",len(table),"failed",sum(r["status"]!="done" for r in table))
for binary in dict.fromkeys(a["binary"] for a in table):
    results=[a for a in table if a["binary"]==binary]
    print(binary,len(results),*(f"{col}={max(a.get(col,0) for a in results):.4g}"
        for col in ("max_dm","max_dx","max_dz","max_dE","closure_Ns","sector_error_Ns","max_umax")))
