# Distributed under the Boost Software License, Version 1.0.
"""Recompute the gates on every matched history and retain unsuccessful attempts."""
import csv
import os
from pathlib import Path
import shutil
import sys
import numpy as np
base = Path(__file__).resolve().parents[1]
sys.path.extend(str(base/s) for s in ("F2","F1"))
import Report as old
import ScoreV2
from Series import experiments

def write(name,rows):
    if not rows:
        return
    path = Path("report")/f"f3-{name}.csv"
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w") as f:
        writer = csv.DictWriter(f,keys,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(path,len(rows))
    shutil.copyfile(path,Path(os.environ["STORE"])/path)

def controls(p,a,r):
    def peak(keys):
        return max([0.]+[old.high(a,k) for k in keys.split() if k in a])
    def low(keys):
        return min([0.]+[old.low(a,k) for k in keys.split() if k in a])
    water = peak("volume mass_error transport_P momentum mix_error ledger under over local gcl kkt "
                 "merge_error merge_momentum merge_mass film_momentum film_ledger P energy_balance "
                 "work_error fit total_momentum total_energy ray_error")
    structure = peak("combined mismatch body_ledger body_error shapeDE shapeDP")
    loss = low("projection mixing coupled_loss film_loss reflection merge_loss donor_loss")
    film = peak("film_residual")
    valid = (water<1.e-7 and structure<=1.e-6 and film<=1.e-10 and low("min_p net_min")==0.
             and loss>=-1.e-9 and all(a[k].min()>0 for k in ("minJ","min_volume_ratio") if k in a))
    if r["case"] in ("smooth","solid","fold","crease","glide","window","tank"):
        valid &= water<=1.e-10 and loss>=-1.e-11
    r.update(water_max=water,structure=structure,film_residual=film,min_loss=loss,ledger_pass=int(valid),
             steps=len(a["time"]),terminal=a["cumulative"][-1],end=a["time"][-1],
             steps_s=len(a["time"])/r["seconds"])
    for k in ("volume","transport_P","momentum","mix_error","over","kkt","mass_error","energy_balance",
              "combined","mismatch","merge_error","hits","reversed","ray_error","min_volume_ratio","minJ"):
        if k in a:
            r[k] = min(a[k]) if k.startswith("min") else old.high(a,k)
    for k in ("projection","film_loss","reflection","mixing","donor_loss","merge_loss","wall"):
        if k in a:
            r["sum_"+k] = a[k].sum()
    if "donor_loss" in a:
        r["sum_capacity"] = (a["mixing"]-a["donor_loss"]).sum()
    if (p/"transfers.csv").exists():
        b = old.read(p/"transfers.csv")
        assert abs(b["explicit"].sum()+b["implicit"].sum()-a["mixing"].sum())<1.e-9,p
        r["substeps"] = len(b["explicit"])
        for k,x in b.items():
            if k=="alpha":
                r.update(energy_limited=int(sum(x<1.-1.e-12)),min_alpha=min(x))
            else:
                r["transfer_"+k] = x.sum()
        if "affine_mass" in b:
            for field,total in (("faces","faces"),("mass","swept")):
                all_used = sum(b[k+"_"+field] for k in ("affine","small","stencil","mixed","port"))
                assert np.allclose(all_used,b[total],rtol=1.e-12,atol=1.e-14)
    if r["case"]=="smooth":
        r.update({k:a[k][-1] for k in ("rms","l1","linf","initial","ke","adv","capacity","remap","outE")})
        if "uniform" in r["options"]:
            r["ledger_pass"] &= int(r["linf"]<=1.e-10)
    if r["case"] in ("glide","window","tank"):
        old.contact(r,a,.125 if r["case"]=="tank" else .25)
        if r["case"]=="glide":
            for k in ("projection","film_loss","reflection","mixing","merge_loss","wall"):
                if k in a:
                    r["area_"+k] = sum(a[k])*(r["n"]/2)**2

def shot(p,a,r,fit):
    case,n,k = r["case"],r["n"],r["k"]
    v = case=="V2"
    pitch,outer,*_ = r["options"].split()
    if v:
        score,_,samples = ScoreV2.result(p,a,n,k,pitch,"")
        r.update(score)
        fit.extend(samples)
        assert score["eligible"]
        U,deg = 21.32,31.91
        t = ScoreV2.grid.mean()
        et,en = r["et"],r["en"]
    else:
        U,deg = 16.35,15.6
        ms = a["ms"]
        j = np.flatnonzero(a["support"]>0)
        gap = int(2000/k)
        i = next(i for i,nxt in zip(j,np.r_[j[1:],len(ms)]) if nxt>i+gap and a["vz"][i]>0
                 and max(a["clearance"][i+1:nxt])>0)
        t,et,en = ms[i],a["et"][i],a["en"][i]
        r.update(mesh=n,dt_us=k,h=float(pitch),departure_ms=t,first_ms=ms[j[0]]-k*.001,
                 last_ms=ms[j[-1]],et=et,en=en,eligible=int(len(ms)*k==30000))
    R = .0262
    energy = 1000*R**3*U**2
    mass = a["bodyMass"][0]*1000*R**3
    horizontal = U*np.cos(np.deg2rad(deg))
    down = U*np.sin(np.deg2rad(deg))
    index = -1 if v else i
    B = a["brake"][index]*energy/U
    L = a["cumulative"][index]*energy/U
    def impulse(x,y):
        return mass*horizontal*(1-x),mass*(down*(1+y)+.00981*t)
    def angle(x,y):
        return np.rad2deg(np.arctan2(x,y))
    mid,lo,hi = ((.475,.573),(.439,.533),(.517,.650)) if v else ((.825,.700),(.785,.660),(.865,.740))
    bx,lz = impulse(*mid)
    b,l = impulse(et,en)
    pn,fl,re,mx,adv = [2*energy*a[key].sum() for key in ("projection","film_loss","reflection","mixing","donor_loss")]
    work,water = [energy*a[key][-1] for key in ("work","water")]
    recoil = max(max(abs(a["brake"]*energy/U-mass*(horizontal-a["vx"]))),
                 max(abs(a["cumulative"]*energy/U-mass*(a["vz"]+down+.00981*a["ms"]))))
    assert recoil<1.e-6 and abs(work-water-pn-fl-re-mx)<1.e-7*energy
    assert min(min(a[key]) for key in ("projection","film_loss","reflection","mixing"))>=-5.e-10
    r.update(outer=int(outer),mass_kg=mass,et_reference=mid[0],en_reference=mid[1],clock_ms=t,
             B_Ns=B,L_Ns=L,angle_deg=angle(B,L),score_B=b,score_L=l,score_angle=angle(b,l),
             inferred_B=bx,inferred_L=lz,inferred_angle=angle(bx,lz),
             angle_lo=angle(*impulse(hi[0],hi[1])),angle_hi=angle(*impulse(lo[0],lo[1])),
             recoil_Ns=recoil,K0_J=.5*mass*U**2,P_J=pn+fl+re,M_J=mx,projection_J=pn,
             film_J=fl,reflection_J=re,advection_J=adv,capacity_J=mx-adv,
             work_J=work,water_J=water,P_wall=(pn+fl+re)/work,M_wall=mx/work)
    return r

def reduce():
    table,fit,bins = [],[],[]
    focus = sys.argv[1:]
    pairs = list(csv.DictReader(open("baseline/records.csv")))
    dirs = [(p,False) for p in sorted(Path("runs").glob("*/*")) if (p/"result").exists()]
    groups = {r["stage"] for r in pairs if Path(r["run"]).name.split("-")[0] in
              {p.name.split("-")[0] for p,_ in dirs}}
    dirs += [(Path("baseline")/r["run"],True) for r in pairs if r["stage"] in groups]
    for p,archived in dirs:
        case,rule,n,k,*extra = p.name.split("-")
        n,k = int(n),int(k)
        if archived:
            rule = "donor"
        r = dict(run=str(p),case=case,rule=rule,n=n,k=k,options=" ".join(extra),status="done",
                 archived=int(archived),batch=p.parent.name)
        table.append(r)
        if not archived and int((p/"result").read_text().split()[0]):
            r.update(status="failed",reason=(p/"log").read_text().strip().splitlines()[-1])
            continue
        r.update(old.placement(p))
        a = old.read(p/"history.csv")
        controls(p,a,r)
        if case=="drop":
            stats,data = old.drop(p,a,n,k,int(extra[0]))
            r.update(stats)
            for d in data:
                d.update(rule=rule,n=n,k=k,width=int(extra[1]))
            bins.extend(data)
        elif case=="early":
            r.update(old.early(p,a,n,k))
        elif case=="tow":
            r.update(old.tow(p,a,n,k))
        elif case in ("A","V2"):
            shot(p,a,r,fit)
    for row in table:
        if row["case"]!="smooth" or row["status"]!="done":
            continue
        for other in table:
            if (other["status"]=="done" and other["n"]*2==row["n"] and
                all(row[k]==other[k] for k in ("case","rule","options","k"))):
                for k in ("rms","l1","linf","adv"):
                    row[k+"_order"] = old.order(other["n"],row["n"],other[k],row[k])
    write("table",table)
    write("z4",bins)
    write("fit",fit)
    for row in table:
        if row["status"]!="done" or not row["ledger_pass"]:
            print("CHECK",row["run"],row.get("reason", [row.get(k) for k in ("water_max","film_residual","min_loss")]))
    if focus:
        for r in table:
            if r["case"] in focus and r["status"]=="done":
                print(r["run"],*(f"{key}={r[key]:.6g}" for key in ("rms","rms_order","adv","capacity","remap",
                      "early","median","terminal","area_error","computed","relative","relative1","failed","brake",
                      "lift","drag","et","en","B_Ns","L_Ns","angle_deg","M_wall") if r.get(key,"")!=""))
    return table,bins

if __name__=="__main__":
    reduce()
