# Distributed under the Boost Software License, Version 1.0.
"""S3 optical clock, geometric fold checks and full-step balances on V2."""
from pathlib import Path
import numpy as np

R = .0262
U = 21.32
angle = np.deg2rad(31.91)
horizontal = U*np.cos(angle)
down = U*np.sin(angle)
tangent_ms = 4/(down+np.sqrt(down**2+.004*9.81))
grid = tangent_ms+np.linspace(16.,28.,25)

def result(p,a,n,k,pitch,reason):
    row = dict(run=str(p),batch=p.parent.name,mesh=n,h=float(pitch),dt_us=k,stop=reason,
               tangent_ms=tangent_ms,eligible=0)
    if not a:
        return row,[],[]
    ms = a["ms"]
    first = np.flatnonzero(a["multiple"]>0)
    j = np.flatnonzero(a["support"]>0)
    gap = int(2000/k)
    exit_time = None
    for i,next_hit in zip(j,np.r_[j[1:],len(ms)]):
        if next_hit>i+gap and a["vz"][i]>0 and max(a["clearance"][i+1:next_hit])>0:
            exit_time = ms[i]
            break
    def high(*names):
        return max(np.max(abs(a[name])) for name in names)
    water = max(high("mass_error","energy_balance","P","over","kkt","under","local"),
                2*high("momentum","transport_P","mix_error","film_momentum","film_ledger","ledger","volume","gcl"))
    material = high("body_error","shapeDE","shapeDP")
    loss = 2*min(min(a[key]) for key in ("projection","film_loss","mixing","reflection"))
    valid = (water<1.e-7 and loss>=-1.e-9 and max(material,high("combined","mismatch"))<=1.e-6
             and high("film_residual")<=1.e-10 and min(a["net_min"])>=0 and min(a["min_p"])>=0
             and min(a["minJ"])>0 and min(a["min_volume_ratio"])>0)
    E = 1000*R**3*U**2
    P = 2*sum(a["projection"]+a["film_loss"]+a["reflection"])
    M = 2*sum(a["mixing"])
    K = a["bodyMass"][0]/2
    row.update(ms=ms[-1],steps=len(ms),transfers=int(a["sub"][0]),first_ms=ms[j[0]]-k*.001 if len(j) else "",
               last_ms=ms[j[-1]] if len(j) else "",departure_ms=exit_time,
               depth_mm=-min(a["clearance"])*R*1000,compression=max(a["compression"]),
               wet_max=int(max(a["wet_faces"])),max_flipped=int(max(a["flipped"])),
               fold_steps=len(first),max_hits=int(max(a["hits"])),spread=max(a["separation"]),
               min_ratio=min(a["min_volume_ratio"]),minJ=min(a["minJ"]),min_loss=loss,net_min=min(a["net_min"]),
               combined=high("combined"),water_max=water,material=material,film_residual=high("film_residual"),
               max_fsi=int(high("fsi")),mismatch=high("mismatch"),ledger_pass=int(valid),
               K0_J=K*E,P_J=P*E,M_J=M*E,P_frac=P/K,M_frac=M/K,
               work_J=a["work"][-1]*E,P_wall=P/a["work"][-1] if a["work"][-1] else "",
               M_wall=M/a["work"][-1] if a["work"][-1] else "",last_et=a["et"][-1],last_en=a["en"][-1])
    if len(j):
        total = np.cumsum(a["support"])
        row.update(gross_t99_ms=ms[np.searchsorted(total,.99*total[-1])]-row["first_ms"])
    if len(first):
        i = first[0]
        row.update(fold_ms=ms[i],fold_after_ms=ms[i]-tangent_ms,fold_step=i+1,
                   fold_prior_ms=ms[i]-k*.001,fold_spread=a["separation"][i],
                   fold_wet=int(a["reverse_wet"][i]),fold_pressure=int(a["reverse_load"][i]),
                   fold_count=int(a["flipped"][i]),fold_z_mm=1000*R*a["centre_z"][i])
    # The archived S3 reducer reconstructed x from accepted endpoint velocity.
    # Also retain the position transported by the pressure step, before film.
    xs = np.cumsum(np.diff(np.r_[0.,ms])*a["vx"])
    x = a["centre_x"]*1000*R
    z = a["centre_z"]*1000*R
    series = [dict(run=str(p),step=i+1,ms=ms[i],x_mm=x[i],x_s3_mm=xs[i],z_mm=z[i],
                **{key:a[key][i] for key in ("support","impulse","clearance","et","en","multiple","hits",
                          "flipped","separation","wet_faces","reverse_wet","reverse_load","sheet",
                          "min_volume_ratio","minJ","energy_balance","combined")}) for i in range(len(ms))]
    points = []
    if not reason and valid and len(ms)*k==30000 and grid[-1]<=ms[-1]:
        X,Z,adv = [np.interp(grid,ms,q) for q in (xs,z,x)]
        fx,bx = np.polyfit(grid,X,1)
        fz,bz = np.polyfit(grid,Z,1)
        loaded = ((ms>=grid[0]) & (ms-k*.001<=grid[-1]) & (a["support"]>0))
        row.update(eligible=1,et=fx/horizontal,en=fz/down,vx=fx,vz=fz,bx_mm=bx,bz_mm=bz,
                   direct_et=np.polyfit(grid,adv,1)[0]/horizontal,
                   loading_steps=int(sum(loaded)),band_et=int(.439<=fx/horizontal<=.517),
                   band_en=int(.533<=fz/down<=.650))
        points = [dict(run=str(p),ms=t,after_ms=t-tangent_ms,x_s3_mm=b,z_mm=c,x_mm=d,
                       x_fit_mm=fx*t+bx,z_fit_mm=fz*t+bz) for t,b,c,d in zip(grid,X,Z,adv)]
    return row,series,points

def changes(records):
    # Each grid point can have at most one completion. Failed attempts retain
    # their own rows. For missing scores give no range or substituted estimate.
    groups = {}
    for r in records:
        key = (r["mesh"],r["h"],r["dt_us"])
        prev = groups.get(key)
        if prev is None or (not prev["eligible"] and r.get("steps",0)>=prev.get("steps",0)):
            groups[key] = r
        elif r["eligible"]:
            raise ValueError(f"duplicate completed V2 setting {key}")
    pairs = []
    def add(label,field,k0,k1):
        a,b = groups.get(k0,{}),groups.get(k1,{})
        value = b[field]-a[field] if field in a and field in b else None
        pairs.append(dict(test=label,field=field,from_run=a.get("run"),to_run=b.get("run"),change=value,
                     within=None if value is None or field=="fold_ms" else int(abs(value)<=.020)))
    for n in (4,6):
        group = [(n,.0625,50),(n,.0625,25),(n,.05,50),(n,.05,25)]
        for field in ("et","en","fold_ms"):
            for name,i,j in [("pitch50",0,2),("pitch25",1,3),("step0625",0,1),("step05",2,3),("joint",0,3)]:
                add(f"N{n}_{name}",field,group[i],group[j])
            values = [groups[k][field] for k in group if field in groups.get(k,{})]
            span = np.ptp(values) if len(values)==4 else None
            pairs.append(dict(test=f"N{n}_range",field=field,change=span,
                         within=None if span is None or field=="fold_ms" else int(span<=.020)))
    for h in (.0625,.05):
        for k in (50,25):
            for field in ("et","en","fold_ms"):
                add(f"mesh_{h}_{k}",field,(4,h,k),(6,h,k))
    return pairs
