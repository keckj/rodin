# Distributed under the Boost Software License, Version 1.0.
"""Reduce raw F2 results, preserving failed attempts and the signed changes."""
import csv
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np

src = Path(__file__).parent
out = Path("report")
final = "final" in sys.argv
s3 = list(csv.DictReader((src/"f2-s3.csv").open()))
reference = list(csv.DictReader((src/"f2-reference.csv").open()))

def write(name,rows):
    keys = dict.fromkeys(k for r in rows for k in r)
    file = out/f"f2-{name}.csv"
    with file.open("w") as f:
        writer = csv.DictWriter(f,keys,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(file,len(rows),flush=True)

def read(p):
    with p.open() as f:
        names = next(f).strip().split(",")
    data = np.loadtxt(p,delimiter=",",skiprows=1,ndmin=2)
    assert np.isfinite(data).all(),p
    return dict(zip(names,data.T,strict=True))

def high(a,k):
    return abs(a[k]).max() if k in a else ""

def low(a,k):
    return a[k].min() if k in a else ""

def placement(p):
    node,cpu = map(int,(p/"slot").read_text().split())
    assert (p/"ready").read_text()==(p/"slot").read_text(),p
    elapsed,charge,ok = (p/"worker").read_text().split()
    assert ok=="True"
    samples = np.zeros((0,8))
    if (p/"placement").exists():
        samples = np.loadtxt(p/"placement",ndmin=2)
    miss = (samples[:,3]!=cpu).sum()
    assert not miss,p
    return dict(node=node,cpu=cpu,pid=int((p/"pid").read_text()),seconds=float(elapsed),
                cpu_fraction=float(charge)/float(elapsed),samples=len(samples),cpu_misses=miss,
                local_pages=int(samples[:,4].sum()),remote_pages=int(samples[:,5].sum()))

def contact(row,a,gap,g=0.):
    t = np.r_[0.,a["time"]]
    J = np.r_[0.,a["cumulative"]]
    j = np.where(J>1.e-10)[0]
    row.update(first=t[j[0]] if len(j) else "",early=J[t<=gap+1.e-12][-1],
               median=np.interp(J[-1]/2,J,t) if len(j) else "",early_duration=max(0.,gap-t[j[0]-1]) if len(j) else 0.)
    if gap==.25:
        exact = np.where(t<gap-1.e-12,0.,1.+g*(t-.125))
        row.update(terminal_error=abs(J[-1]-exact[-1]),median_error=abs(row["median"]-gap) if len(j) else "",
                   area_error=np.diff(t)@abs(J[:-1]-exact[:-1]))

def order(a,b,x,y):
    if x!="" and y!="" and min(x,y)>1.e-14:
        return np.log(x/y)/np.log(b/a)
    return ""

def trends(series):
    result = []
    histories = []
    for (name,k),pairs in sorted(series.items()):
        prev = None
        for n,(row,a) in sorted(pairs.items()):
            t = np.r_[0.,a["time"]]
            J = np.r_[0.,a["cumulative"]]
            r = dict(series=name,k=k,n=n,run=row["run"])
            for key in ["early","first","early_duration","median","terminal","area_error","terminal_error","median_error"]:
                if key in row:r[key] = row[key]
            if prev:
                n0 = prev["n"]
                times = np.unique(np.r_[t,pt])
                delta = np.interp(times,t,J)-np.interp(times,pt,pJ)
                r.update(pair_area=np.trapezoid(abs(delta),times),pair_final=abs(J[-1]-pJ[-1]),
                         pair_median=abs(r["median"]-prev["median"]) if "" not in (r["median"],prev["median"]) else "")
                for key in ["early","early_duration","area_error","terminal_error","median_error","pair_area","pair_final","pair_median"]:
                    if key in r and key in prev:
                        r[key+"_order"] = order(n0,n,prev[key],r[key])
            if n in series.get((name,2*k),{}):
                finer,b = series[name,2*k][n]
                r.update(half_dt_final=finer["terminal"]-r["terminal"],
                         half_dt_median=finer["median"]-r["median"] if "" not in (finer["median"],r["median"]) else "",
                         half_dt_early=finer["early"]-r["early"])
            prev,pt,pJ = r,t,J
            result.append(r)
            histories.extend(dict(series=name,n=n,k=k,t=time,J=j) for time,j in zip(t,J))
    write("contact",result)
    write("impulses",histories)

def drop(p,a,n,k,U):
    F = 4*n
    rr = [r for r in reference if int(r["U"])==U]
    times = np.r_[0,a["time"]]
    B = np.arange(len(rr)+1)/5
    def changes(s):
        return np.diff(np.interp(B,times,np.r_[0,s]))
    L = changes(a["cumulative"])*10/np.pi
    pressure = changes(np.cumsum(a["pressure"]))*10/np.pi
    film = changes(np.cumsum(a["film_impulse"]))*10/np.pi
    data = np.array([float(r["measured"]) for r in rr])
    model = np.array([float(r["computed"]) for r in rr])
    assert np.max(abs(pressure+film-L))<1.e-11
    M = .537/(1000*.02964**3)
    g = 9.81*.02964/U**2
    J = M*(1+g*a["time"]-a["speed"])
    assert np.max(abs(J-a["cumulative"]))<1.e-8
    dt = np.diff(times)
    v0 = np.r_[1,a["speed"][:-1]]
    body = .5*M*(a["speed"]**2-1)+a["water_work"]-M*np.cumsum(g*dt*(v0+.5*g*dt))
    balance = F*np.cumsum(a["wall"]+a["film_work"])-a["water_work"]
    loss = {key:F*sum(abs(a[key])) for key in ("projection","film_loss","reflection","mixing","merge_loss")}
    minimum = F*min(a[key].min() for key in loss)
    checks = max(high(a,x) for x in ("mass_error","energy_balance","P","over","body_error","film_residual","local","kkt","under"))
    scaled = F*max(high(a,x) for x in ("momentum","transport_P","mix_error","film_momentum","film_ledger",
                                      "merge_mass","merge_error","merge_momentum","ledger","volume"))
    worst = max(checks,scaled,max(abs(body)),max(abs(balance)))
    assert worst<1.e-7 and minimum>=-1.e-9 and min(a["net_min"])>=0,p
    row = dict(run=str(p),U=U,n=n,k=k,dt=1/(n*k),fifths=len(rr),data=data.mean(),computed=L.mean(),
               relative=L.mean()/data.mean()-1,through1=L[:5].mean(),data1=data[:5].mean(),
               relative1=L[:5].mean()/data[:5].mean()-1,failed=sum(abs(L-data)>np.maximum(.08,.2*data)),
               axis_failed=sum(abs(L-model)>np.maximum(.08,.2*model)),budget_max=worst,
               min_loss=minimum,body_energy=max(abs(body)),work_error=max(abs(balance)),
               mass=high(a,"mass_error"),momentum=high(a,"P"),energy=high(a,"energy_balance"),
               raw_E=a["E"][-1],mechanical_E=a["potential"][-1],max_raw_E=high(a,"E"),
               final_work=a["water_work"][-1],total_loss=a["losses"][-1],**loss)
    bins = []
    for i,ref in enumerate(rr):
        r = dict(run=str(p),U=U,bin=i+1,left=B[i],right=B[i+1],measured=data[i],sd_upper=ref["sdUpper"],
                 computed=L[i],pressure=pressure[i],film=film[i],error=L[i]-data[i],axis=model[i],
                 axis_error=L[i]-model[i],band=max(.08,.2*data[i]),limit=max(.05,.1*data[i]))
        for key in ["mass_error","P","E","energy_balance","losses","outP","outE","weight","tank","exported",
                    "water_work","gravity_work","energy","body_error"]:
            r["d_"+key] = changes(a[key])[i]
        bins.append(r)
    return row,bins

def changes(drops,full):
    rows = []
    for U in [2,4,6]:
        def key(n,k,width=6):
            if full:
                return f"runs/zfull/drop-prism-{n}-{k}-{U}-{width}-ls-dry-0.5-gravity-full-vent"
            tag = "wide" if width==9 else "pilot" if (n,k,U)==(12,8,6) else "z4"
            return f"runs/{tag}/drop-prism-{n}-{k}-{U}-{width}-ls-dry"
        base = drops[key(16,6)]
        for label,target in [("coarse",key(12,8)),("fine",key(24,4)),("step",key(16,12)),("width",key(16,6,9))]:
            for r,b in zip(base,drops[target],strict=True):
                r["L_"+label] = b["computed"]
                r["d_"+label] = b["computed"]-r["computed"]
        for r in base:
            r["max_change"] = max(abs(r["d_"+s]) for s in ("coarse","fine","step","width"))
            r["pass"] = int(abs(r["error"])<=r["band"] and r["max_change"]<=r["limit"])
        rows.extend(base)
    write("z4" if full else "z4-touch",rows)
    return rows

def tow(p,a,n,k):
    end = a["time"]
    c = 2/np.pi*np.diff(np.interp([7,8,9,10],end,a["cumulative"]))
    take = end>7.+1.e-10
    F = a["sectors"][0]
    def coef(s):
        return sum(a[s][take])*2/(3*np.pi)
    return dict(run=str(p),pitch=n/1000,step=1/k,outer=a["radius"][0],drag=c.mean(),
                unit8=c[0],unit9=c[1],unit10=c[2],span=np.ptp(c),edge=a["edge"][take].mean(),
                rear=coef("rear"),backfill=max(a["backfill"][take]),wake=max(a["wake"][take]),
                film=coef("film_impulse"),first45=coef("forward"),mix=F*coef("mixing"),
                loss=F*(coef("projection")+coef("film_loss")+coef("reflection")),
                defect=max(high(a,k) for k in ("mass_error","P","energy_balance","over","kkt")))

def early(p,a,n,k):
    scale = 1000*.0035**2*100/.03
    b = a["drag"][-1]*scale
    l = a["cumulative"][-1]*scale
    assert abs(sum(a["pressureX"]+a["filmX"])*scale-b)<1.e-11
    assert abs(sum(a["pressureZ"]+a["filmZ"])*scale-l)<1.e-11
    return dict(run=str(p),pitch=1/n,steps=k,brake=b,lift=l,film_brake=a["filmX"].sum()*scale,
                film_lift=a["filmZ"].sum()*scale,brake_err=b-.10584,lift_err=l-1.47,
                levels=int(abs(b-.10584)<=.3*.10584 and abs(l-1.470)<=.294),
                defect=max(high(a,k) for k in ("mass_error","P","energy_balance","work_error","over","kkt")))

def shot(p,a,n,k,extra,reason):
    pitch,outer,extend = extra[:3]
    ref, = [r for r in s3 if (int(r["mesh"]),int(r["dt_us"]),float(r["h_R"]),int(r["outer_min_R"]))==
                          (n,k,float(pitch),int(outer))]
    row = dict(run=str(p),mesh=n,dt_us=k,h=float(pitch),outer=outer,extension=extend,stop=reason,
               paired=ref["run"],S3_exit=ref["exit_ms"],S3_et=ref["et"],S3_en=ref["en"])
    if not a:
        return row,[]
    b = read(Path("saved",ref["run"],"trace.csv"))
    count = len(a["ms"])
    assert np.max(abs(a["time"]-b["t"][:count]))<1.e-9,p
    # Histories use half water mass. S3 records both halves.
    projection = 2*np.cumsum(a["projection"]+a["film_loss"]+a["reflection"])
    mixing = 2*np.cumsum(a["mixing"])
    et = b["vx"][:count]/np.cos(np.deg2rad(15.6))
    en = b["vz"][:count]/np.sin(np.deg2rad(15.6))
    load = a["support"]>0
    j = np.flatnonzero(load)
    stop = None
    gap = int(2000/k)
    for i,next_hit in zip(j,np.r_[j[1:],count]):
        if next_hit>i+gap and a["vz"][i]>0 and a["clearance"][i+1:next_hit].max()>0:
            stop = i
            break
    K = a["bodyMass"][0]/2
    assert abs(2*K-b["bodyMass"][0])<1.e-10
    # S3's cumulative centre fields include work on the soft modes.
    # Recover the two water impulses and wall work exactly as in S3/Reduce.
    ref_P = np.cumsum(b["lossP"]+b["lossF"])
    ref_M = np.cumsum(b["mixStep"])
    ref_W = np.cumsum(b["wallP"]+b["wallF"])
    for name,value in (("projection_frac_K0",ref_P[-1]/K),("mixing_frac_K0",ref_M[-1]/K),
                       ("end_projection_frac_wall",ref_P[-1]/ref_W[-1]),
                       ("end_mixing_frac_wall",ref_M[-1]/ref_W[-1])):
        assert abs(float(ref[name])-value)<1.e-10,(ref["run"],name,value)
    total = np.cumsum(a["support"])
    start = a["ms"][j[0]]-k*.001 if len(j) else ""
    downward = 16.35*np.sin(np.deg2rad(15.6))
    tangent = 4/(downward+np.sqrt(downward**2+.004*9.81))
    before = a["ms"]<=tangent
    row.update(ms=a["ms"][-1],steps=count,transfers=int(a["sub"][0]) if "sub" in a else 1,
               first=a["ms"][j[0]] if len(j) else "",
               first_gap_R=a["clearance"][j[0]] if len(j) else "",
               tangent_ms=tangent,pre_lift=a["impulse"][before].sum(),pre_support=a["support"][before].sum(),
               initial_limited=a["limited"][0],initial_correction=a["correction"][0],
               start_ms=start,observed_gross_t99_ms=a["ms"][np.searchsorted(total,.99*total[-1])]-start if len(j) else "",
               depth_R=max(0.,-min(a["clearance"])),work=a["work"][-1],ref_work=ref_W[count-1],
               last=a["ms"][j[-1]] if len(j) else "",exit_ms=a["ms"][stop] if stop is not None else "",
               min_ratio=min(a["min_volume_ratio"]),minJ=min(a["minJ"]),max_flipped=max(a["flipped"]),
               compression=max(a["compression"]),peak_load=max(a["support"]),last_load=a["support"][-1],
               last_et=a["et"][-1],last_en=a["en"][-1],same_time_et=et[-1],same_time_en=en[-1],
               last_d_et=a["et"][-1]-et[-1],last_d_en=a["en"][-1]-en[-1],
               max_fsi=max(a["fsi"]),mismatch=max(a["mismatch"]),combined=max(abs(a["combined"])),
               K0=K,P=projection[-1],M=mixing[-1],P_J=projection[-1]*1000*.0262**3*16.35**2,
               M_J=mixing[-1]*1000*.0262**3*16.35**2,P_frac=projection[-1]/K,M_frac=mixing[-1]/K,
               dP_frac=(projection[-1]-ref_P[count-1])/K,dM_frac=(mixing[-1]-ref_M[count-1])/K,
               peak_correction=high(a,"correction"),max_limited=max(a["limited"]),
               final_clearance=a["clearance"][-1],final_support=a["support"][-1],
               min_tail=min(a["support"][-gap:]),max_tail=max(a["support"][-gap:]))
    for ms in (2,6,10):
        i = int(1000*ms/k)-1
        if i<count:
            row.update({f"{name}_{ms}ms":a[name][i] for name in ("et","en","brake","cumulative")})
            row.update({f"P_frac_{ms}ms":projection[i]/K,f"M_frac_{ms}ms":mixing[i]/K})
    if row["work"] and row["ref_work"]:
        row.update(dP_work=projection[-1]/row["work"]-ref_P[count-1]/row["ref_work"],
                   dM_work=mixing[-1]/row["work"]-ref_M[count-1]/row["ref_work"])
    worst = max(high(a,x) for x in ("mass_error","energy_balance","P","over","kkt","under","local"))
    worst = max(worst,2*max(high(a,x) for x in ("momentum","transport_P","mix_error","film_momentum",
                                             "film_ledger","ledger","volume","gcl")))
    losses = 2*min(min(a[key]) for key in ("projection","film_loss","mixing","reflection"))
    row.update(water_max=worst,min_loss=losses,film_residual=max(a["film_residual"]),
               material=max(high(a,k) for k in ("body_error","shapeDE","shapeDP")),net_min=min(a["net_min"]))
    valid = (worst<1.e-7 and losses>=-1.e-9 and max(row[k] for k in ("material","mismatch","combined"))<=1.e-6
             and row["film_residual"]<=1.e-10 and row["net_min"]>=0 and row["minJ"]>0)
    row["ledger_pass"] = int(valid)
    row["eligible"] = int(valid and not reason and stop is not None and
                          p.parent.name in ("rotate","split") and count*k==30000)
    if row["eligible"]:
        row.update(et=a["et"][stop],en=a["en"][stop],d_et=a["et"][stop]-float(ref["et"]),
                   d_en=a["en"][stop]-float(ref["en"]),d_exit=a["ms"][stop]-float(ref["exit_ms"]),
                   later=int(load[stop+1:].any()),duration=a["ms"][stop]-start,
                   gross_t99_ms=a["ms"][np.searchsorted(total,.99*total[stop])]-start)
    if (p/"turn.npz").exists():
        data = np.load(p/"turn.npz")
        rel = data["volume"]/data["baseline"]
        x,y,f = data["start"],data["skin"],data["faces"]
        q = np.linalg.det(y[f])/np.linalg.det(x[f])
        u,s,w = np.linalg.svd(y.T@x)
        row.update(next_min=rel.min(),next_bad=sum(rel<=0),next_amount=data["amount"][rel.argmin()],
                   next_cone_ratio=min(q),rotation=np.rad2deg(np.arccos((np.trace(u@w)-1)/2)))
    series = [dict(run=str(p),ms=a["ms"][i],support=a["support"][i],clearance=a["clearance"][i],
                   et=a["et"][i],en=a["en"][i],et3=et[i],en3=en[i],min_ratio=a["min_volume_ratio"][i],
                   minJ=a["minJ"][i],projection=projection[i],projection3=ref_P[i],
                   mixing=mixing[i],mixing3=ref_M[i]) for i in range(count)]
    return row,series

def compare(shots):
    pair = []
    for batch in ["rotate","split"]:
        items = {(r["mesh"],r["dt_us"],r["h"],int(r["outer"])):r for r in shots
                 if r["run"].startswith(f"runs/{batch}/")}
        base = (4,50,.0625,4)
        grid = [base,(4,25,.0625,4),(4,50,.05,4),(4,25,.05,4)]
        if not all(j in items for j in grid+[(4,25,.0625,8),(6,25,.0625,4)]):
            continue
        for field in ("et","en"):
            comparisons = [("pitch50",grid[0],grid[2]),("pitch25",grid[1],grid[3]),
                           ("step0625",grid[0],grid[1]),("step05",grid[2],grid[3]),
                           ("joint",grid[0],grid[3]),("wide",grid[1],(4,25,.0625,8)),
                           ("mesh",grid[1],(6,25,.0625,4))]
            for name,a,b in comparisons:
                delta = items[b][field]-items[a][field] if field in items[a] and field in items[b] else None
                pair.append(dict(batch=batch,field=field,comparison=name,change=delta,
                                 S3_change=float(items[b]["S3_"+field])-float(items[a]["S3_"+field]),
                                 within=None if delta is None else int(abs(delta)<=.020)))
            whole = [items[j][field] for j in grid if field in items[j]]
            span = np.ptp(whole) if len(whole)==4 else None
            pair.append(dict(batch=batch,field=field,comparison="range",change=span,
                             S3_change=np.ptp([float(items[j]["S3_"+field]) for j in grid]),
                             within=None if span is None else int(span<=.020)))
    if pair:
        write("A-changes",pair)
    if final:
        assert len(pair)==32

def status(p):
    if (p/"recovered").exists():
        return "recovered",""
    if not (p/"result").exists():
        assert not final,p
        return "running","in progress"
    if int((p/"result").read_text().split()[0])==0:
        return "done",""
    message = (p/"log").read_text().strip().splitlines()[-1]
    if "Pressure iteration exhausted" in (p/"log").read_text():
        message = "S2 pressure iteration exhausted"
    return "failed",message

def process():
    table,early_force,drag,means,shots,traces = [],[],[],[],[],[]
    v2,paths,fits = [],[],[]
    curves = defaultdict(dict)
    drops = {}
    for p in sorted(Path("runs").glob("*/*")):
        tag = p.parent.name
        case,method,n,k,*extra = p.name.split("-")
        n,k = int(n),int(k)
        flag,msg = status(p)
        if flag=="running":
            continue
        row = dict(run=str(p),batch=tag,case=case,method=method,n=n,k=k,options=" ".join(extra),
                   status=flag,reason=msg,**placement(p))
        table.append(row)
        a = {}
        if (p/"history.csv").exists():
            a = read(p/"history.csv")
        elif (p/"partial.csv").exists() and (p/"partial.csv").stat().st_size:
            a = read(p/"partial.csv")
        if case=="V2":
            import ScoreV2
            score,series,samples = ScoreV2.result(p,a,n,k,extra[0],msg)
            v2.append(score)
            paths.extend(series)
            fits.extend(samples)
            for name in ("ms","transfers","fold_ms","fold_wet","fold_pressure","eligible","ledger_pass","et","en",
                         "P_frac","M_frac","water_max","material","min_ratio","loading_steps"):
                if name in score:
                    row[name] = score[name]
        if case=="A":
            score,series = shot(p,a,n,k,extra,msg)
            shots.append(score)
            traces.extend(series)
            for name in ("ms","transfers","exit_ms","eligible","ledger_pass","et","en","d_et","d_en","d_exit",
                         "P_frac","M_frac","dP_frac","dM_frac","water_max","material","min_ratio","last_load"):
                if name in score:
                    row[name] = score[name]
        if not a:
            continue
        row.update(steps=len(a["time"]),end=a["time"][-1],terminal=a["cumulative"][-1],
                   steps_s=len(a["time"])/row["seconds"])
        for x in ("mass_error","volume","momentum","ledger","over","under","gcl","kkt","transport_P",
                  "mix_error","local","P","energy_balance","total_momentum","total_energy","merge_error",
                  "merge_mass","merge_momentum","film_residual","film_ledger","film_momentum","mismatch",
                  "combined","body_ledger","work_adjust","reversed","hits","ray_error","flipped","fsi",
                  "leak","closed_flux","reopen","speed_error","wall_rms","velocity_rms","force_error","work_error"):
            if x in a:row["max_"+x] = high(a,x)
        for x in ("minJ","min_volume_ratio","net_min","min_p","projection","film_loss","mixing","coupled_loss"):
            if x in a:row["min_"+x] = low(a,x)
        for x in ("tail_mass","tail_momentum","impulse_error"):
            if x in a:row[x] = a[x][-1]
        if msg:continue
        if case=="drop":
            mean,bins = drop(p,a,n,k,int(extra[0]))
            means.append(mean)
            drops[str(p)] = bins
            row.update({name:mean[name] for name in ("computed","through1","relative","relative1","budget_max","failed")})
        if case=="early":
            early_force.append(early(p,a,n,k))
            row.update({name:early_force[-1][name] for name in ("brake","lift","levels")})
        if case=="tow":
            drag.append(tow(p,a,n,k))
            row.update({name:drag[-1][name] for name in ("drag","span","edge","rear","mix")})
        if case in ["column","piston","cap","tank","cut","glide","window"]:
            g = float(extra[3]) if case=="window" and len(extra)>3 else 0.
            contact(row,a,.125 if case in ("cap","tank") else .25,g)
            name = None
            if tag=="sector":name = "initial_"+case
            if tag=="remedy" and case=="column":name = method+"_column"
            if case=="cap" and method=="s2":name = "S2"
            if tag in ("axis","contactfine","zfull") and case=="tank":
                name = "cap_"+extra[-2] if extra[1]=="0" else "cap_shift"
            if tag in ("vent","contactfine","zfull","contactmask") and case=="glide":
                name = "_".join(["column",extra[3],extra[4],extra[2],extra[1]])
            if tag=="resolve" and case=="column" and method=="prism":name = "prism_column"
            if tag=="tilted" and method=="prism":name = "prism_tilt"
            if case=="window" and extra[1]=="wls":
                name = ("weight" if g else "window")+"_"+extra[2]+"_"+extra[0]
                if len(extra)>5:
                    name += "_sub"+extra[5]
            if name:
                assert n not in curves[name,k],p
                curves[name,k][n] = row,a
    for r in early_force:
        base, = [x for x in early_force if "40-80-ls-regular" in x["run"] and
                 Path(x["run"]).parent==Path(r["run"]).parent]
        r.update(d_brake=r["brake"]-base["brake"],d_lift=r["lift"]-base["lift"])
    write("table",table)
    trends(curves)
    write("e1",early_force)
    write("drag",drag)
    write("budgets",means)
    intervals = changes(drops,False)
    if final or len([p for p in drops if "/zfull/" in p])==18:
        intervals = changes(drops,True)
    write("z4-all",[r for group in drops.values() for r in group])
    write("A",shots)
    if traces:write("A-history",traces)
    compare(shots)
    if v2:
        write("V2",v2)
        write("V2-changes",ScoreV2.changes(v2))
        if paths:write("V2-history",paths)
        if fits:write("V2-fit",fits)
    if final:
        from Figure import figure
        figure(out,curves,intervals,traces,v2)
        for p in out.glob("f2-*"):
            dest = Path(os.environ["STORE"])/p
            if p.resolve()!=dest.resolve():
                shutil.copyfile(p,dest)
    return table

if __name__=="__main__":
    process()
