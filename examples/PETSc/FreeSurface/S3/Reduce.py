# Distributed under the Boost Software License, Version 1.0.
"""S1 events and S2 work checks on native steps. Run inside a local snapshot."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np
from Batch import matrix

reference = {'W1':(56.81,.94), 'W2':(50.86,2.68), 'W3':(47.42,3.26), 'W4':(38.75,4.32)}
out = Path("report")
out.mkdir(exist_ok=True)
shots, rigid, budgets = [], [], []


def write(name, rows):
    with (out/("s3-"+name+".csv")).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def peak(v):
    return float(np.max(np.abs(v)))


def reduce(path):
    meta = json.loads((path/"meta.json").read_text())
    tag, law, u, angle, h, step, outer, n = (meta[k] for k in
        ("case", "law", "U", "down", "h", "step", "outer", "mesh"))
    batch = meta["batch"]
    assert (batch, tag, u, angle, law, h, step, outer, n) in matrix()
    args = (path/"input").read_text().split()
    command = (path/"command").read_text()
    if n:
        assert all(x in command.split() for x in ("S2_LAW="+law, "S3_RAYS=1",
                                                  "S1_CONTINUE=1", "S1_REGRID=1"))
        assert args[:2] == ["trace", "soft"]
        radius = .0262
        expected = [radius, u, angle, 0, h, 2*h, outer, .03*u/radius, step*1.e-6*u/radius, 35, 0]
        assert list(map(float, args[2:])) == expected
    else:
        radius = .0035
        assert args[:6] == ["tail", law, "both", "dual", str(u), "tail"]
        expected = [radius, u, angle, .001397, h, 2*h, outer, 80, step, 35, 0]
        assert list(map(float, args[6:])) == expected
    code, seconds, *reason = (path/"result").read_text().split()
    run = batch+"/"+path.name
    ident = dict(run=run, case=tag, law=law, h_R=h, dr_R=2*h, outer_min_R=outer,
                 outer_R=graded_end(1, outer, 2*h, 1), chart_end=graded_end(0, 2.4, h, 1.6),
                 dt_us=expected[8]*1.e6*radius/u, dt_tau=expected[8], mesh=n)
    if n:
        ident['dt_us'] = step
    row = dict(**ident, U_m_s=u, down_deg=angle, status="done" if code=="0" else "stopped",
               reason="" if code=="0" else (" ".join(reason) or (path/"log").read_text()[-300:].strip()),
               seconds=float(seconds), **{k:meta[k] for k in ('node','job','domain','cpu','pid')})
    (shots if n else rigid).append(row)
    if (path/"placement").exists():
        s = np.atleast_2d(np.loadtxt(path/"placement"))
        assert (s[:,1] == meta["domain"]).all() and (s[:,2] == meta["cpu"]).all()
        row.update(samples=len(s), cpu_misses=int(sum(s[:,2]!=s[:,3])),
                   local_pages=int(sum(s[:,4])), remote_pages=int(sum(s[:,5])),
                   cpu_fraction=s[-1,6], bytes_s=s[-1,7])
    file = path/"trace.csv"
    if not file.exists() or file.stat().st_size == 0:
        assert code != "0"
        return
    with file.open() as f:
        names = f.readline().strip().split(",")
        if not f.readline():
            assert code != "0"
            return
    values = np.loadtxt(file, delimiter=",", skiprows=1, ndmin=2)
    if not np.isfinite(values).all():
        row.update(status="invalid", reason="Nonfinite trace")
        return
    a = np.rec.fromarrays(values.T, names=names)
    if n:
        assert 'acceptedCorrection' in names and 'endpointHits' in names
        assert np.all(a.bodyMass == a.bodyMass[0])
    count = len(a)
    M = a.bodyMass[0] if n else .001397/(1000*radius**3)
    E = 1000*radius**3*u*u
    K = M*E/2
    g = 9.81*radius/u**2
    t = a.t*1000*radius/u
    dt = np.diff(np.r_[0,a.t])
    assert np.all(dt > 0) and peak(dt-expected[8]) < 1.e-8
    vx0, vz0 = math.cos(math.radians(angle)), -math.sin(math.radians(angle))
    depth = -(a.z+(a.low if n else -1))
    row.update(steps=count, steps_s=count/float(seconds), end_ms=t[-1], depth_mm=max(depth)*1000*radius,
               end_depth_mm=depth[-1]*1000*radius, end_vx_m_s=a.vx[-1]*u, end_vz_m_s=a.vz[-1]*u,
               nodes=int(max(a.nodes)), mass_kg=M*E/u**2, initial_K_J=K)
    events = {"end":count-1}
    crossing = np.flatnonzero((depth[1:]<=0) & (depth[:-1]>0))
    if len(crossing):
        j = crossing[0]
        f = depth[j]/(depth[j]-depth[j+1])
        def at(v):
            return v[j]+f*(v[j+1]-v[j])
        vx, vz = at(a.vx)*u, at(a.vz)*u
        row.update(plane_ms=at(t), plane_vx_m_s=vx, plane_vz_m_s=vz,
                   plane_speed_m_s=math.hypot(vx,vz), plane_deg=math.degrees(math.atan2(vz,vx)))
        events["plane"] = j+1
    load = a.normal if n else a.loadedAbs
    row.update(end_lift_N=a.lift[-1]*E/(radius*dt[-1]), end_film_lift_N=a.filmLift[-1]*E/(radius*dt[-1]),
               end_support_N=load[-1]*E/(radius*dt[-1]), end_film_R2=a.film[-1])
    wet = np.flatnonzero(load > (0 if n else 1.e-10))
    if len(wet):
        start = t[wet[0]]-dt[wet[0]]*1000*radius/u
        k = wet[-1]
        vx, vz = a.vx[k]*u, a.vz[k]*u
        row.update(first_ms=start, last_load_ms=t[k], observed_span_ms=t[k]-start,
                   last_vx_m_s=vx, last_vz_m_s=vz, last_speed_m_s=math.hypot(vx,vz),
                   last_deg=math.degrees(math.atan2(vz,vx)), end_load_scaled=load[-1],
                   observed_t99_ms=t[np.searchsorted(np.cumsum(load),.99*sum(load))]-start)
        events['last_observed'] = k
    first_fold = count
    if n:
        if code == "0":
            assert abs(t[-1]-30) < 1.e-7
        folded = (a.multiple>0) | (a.endpointHits>0)
        if folded.any():
            first_fold = int(np.flatnonzero(folded)[0])
            row.update(first_fold_ms=t[first_fold], first_fold_step=first_fold+1)
            if first_fold:
                events["before_fold"] = first_fold-1
        row.update(fold_steps=int(folded.sum()), accepted_fold_steps=int(sum(a.endpointHits>0)),
                   water_fold_steps=int(sum(a.multiple>0)), max_separation_R=max(max(a.separation),max(a.endpointSpread)),
                   compression_pct=100*max(a.compression), min_J=min(a.minJ), min_capacity=min(a.minCapacity),
                   repairs=int(a.repairs[-1]), extended_steps=int(sum(a.fsi>=60)),
                   max_coupling_iterations=int(max(a.fsi)), bisections=int(a.bisections[-1]))
        if len(wet):
            groups = np.split(wet,np.flatnonzero(np.diff(wet)>1)+1)
            for i, group in enumerate(groups):
                k = group[-1]
                end = groups[i+1][0]-1 if i+1<len(groups) else count-1
                if t[end]-t[k]<2-1.e-7 or a.vz[k]<=0 or min(depth[k+1:end+1])>=0:
                    continue
                total = np.cumsum(load[:k+1])
                row.update(exit_ms=t[k], contact_ms=t[k]-start, exit_vx_m_s=a.vx[k]*u,
                           exit_vz_m_s=a.vz[k]*u, et=a.vx[k]/vx0, en=-a.vz[k]/vz0,
                           t99_ms=t[np.searchsorted(total,.99*total[-1])]-start)
                events["departure"] = k
                break
        if tag=="V2":
            w = -u*vz0
            grid = 4/(w+math.sqrt(w*w+.004*9.81))+np.linspace(16,28,25)
            if grid[-1] <= t[-1]:
                positions = [np.cumsum(dt*a.vx)*radius, a.z*radius]
                fx, fz = [np.polyfit(grid, np.interp(grid,t,q*1000),1)[0] for q in positions]
                row.update(fit_vx_m_s=fx, fit_vz_m_s=fz, fit_et=fx/(u*vx0), fit_en=-fz/(u*vz0))
        row["diagnostic_from_ms"] = row.get("first_fold_ms","")
        row["first_endpoint_fold_ms"] = t[np.argmax(a.endpointHits>0)] if max(a.endpointHits)>0 else None
        row["first_water_fold_ms"] = t[np.argmax(a.multiple>0)] if max(a.multiple)>0 else None
        row["max_water_separation_R"] = max(a.separation)
        row["max_endpoint_separation_R"] = max(a.endpointSpread)
        row['event'] = 'departure' if 'exit_ms' in row else 'unresolved'
    else:
        confirmed = bool(len(wet) and len(crossing) and a.z[-1]>=1 and a.t[-1]-a.t[wet[-1]]>=2-1.e-8)
        speed, angle_ref = reference[tag]
        row.update(measured_speed_m_s=speed,measured_deg=angle_ref,measured_ms={'W1':1.5,'W2':2.5}.get(tag))
        if len(crossing):
            row.update(plane_error_m_s=row["plane_speed_m_s"]-speed, plane_error_deg=row["plane_deg"]-angle_ref)
        row.update(released=confirmed, depth_R=max(depth), quiet_tau=a.t[-1]-a.t[wet[-1]] if len(wet) else None)
        if code=='0' and not confirmed:
            assert a.z[-1]<=-.25 or a.t[-1]>=80-1.e-8 or (len(crossing) and a.t[-1]-a.t[crossing[0]+1]>=12-1.e-8)
        row['event'] = 'released' if confirmed else 'censored'
        if confirmed:
            row.update(load_error_m_s=row["last_speed_m_s"]-speed,load_error_deg=row["last_deg"]-angle_ref)
            row.update(load_speed_m_s=row["last_speed_m_s"], load_deg=row["last_deg"],
                       load_minus_plane_m_s=row["last_speed_m_s"]-row["plane_speed_m_s"])
    # S2 pressure and film work use kick velocities. Translation uses the full step.
    shape = a.shapeWork if n else np.zeros(count)
    shift = np.cumsum(g*dt*a.lift/2)
    gravity = -M*g*np.cumsum(dt*(a.vz+np.r_[vz0,a.vz[:-1]])/2)
    translation = M*(a.vx**2+a.vz**2)/2
    de = translation-M/2+a.work-gravity
    dp = np.hypot(M*(a.vx-vx0)+np.cumsum(a.drag), M*(a.vz-vz0+g*a.t)-np.cumsum(a.lift))
    combined = a.dE+de+(a.shapeDE if n else 0)
    wall = np.cumsum(a.wallP+a.wallF)
    fluid = np.cumsum(a.fluidP+a.fluidF)
    pressure = np.cumsum(a.lossP)
    film = np.cumsum(a.lossF)
    mix = np.cumsum(a.mixStep)
    projection = pressure+film
    checks = {"max_"+k:peak(a[k]) for k in ("dm","dx","dz","dE","over","defect","filmDefect")}
    checks.update(wall_error=peak(wall-shift-a.work+shape), fluid_error=peak(fluid-a.work+a.projection),
                  mixing_error=peak(mix-a.mixing), projection_error=peak(projection-wall+fluid))
    water_ok = max(checks.values()) < 1.e-7
    checks.update(body_dp=peak(dp), body_de=peak(de), combined_error=peak(combined))
    if n:
        checks.update(shape_dp=peak(a.shapeDP),shape_de=peak(a.shapeDE),coupling=peak(a.residual),
                      film_residual=peak(a.filmResidual))
    ok = water_ok and max(checks.values())<=1.e-6 and (not n or
         (checks["film_residual"]<=1.e-10 and min(a.minJ)>0 and min(a.minCapacity)>0))
    for k in ("lossP","lossF","mixStep"):
        checks["min_"+k] = min(a[k])
        checks["gain_steps_"+k] = int(sum(a[k]<-1.e-9))
        ok = ok and min(a[k])>=-1.e-9
    for k,j in events.items():
        if k in ('plane','end') and wall[j]:
            row[k+"_projection_frac_wall"] = projection[j]/wall[j]
            row[k+"_mixing_frac_wall"] = mix[j]/wall[j]
    row.update(ledger_pass=bool(ok), max_combined_error=checks["combined_error"],
               projection_frac_K0=projection[-1]*E/K, mixing_frac_K0=mix[-1]*E/K)
    row["eligible"] = bool(ok and code=="0" and first_fold==count and
                           (("fit_et" in row if tag=="V2" else "exit_ms" in row) if n else "plane_ms" in row))
    for name, j in events.items():
        b = dict(**ident, event=name, step_index=j+1, ms=t[j], post_fold=bool(j>=first_fold),
                 K0_J=K, translation_J=translation[j]*E, gravity_J=gravity[j]*E,
                 pressure_loss_J=pressure[j]*E, film_loss_J=film[j]*E, projection_J=projection[j]*E,
                 mixing_J=mix[j]*E, projection_frac_K0=projection[j]*E/K, mixing_frac_K0=mix[j]*E/K,
                 wall_J=wall[j]*E, gravity_shift_J=shift[j]*E, water_work_J=fluid[j]*E,
                 water_K_J=a.energy[j]*E, inferred_export_J=(fluid[j]-mix[j]-a.energy[j]+a.dE[j])*E,
                 balance_error_J=combined[j]*E)
        if wall[j]:
            b.update(projection_frac_wall=projection[j]/wall[j], mixing_frac_wall=mix[j]/wall[j],
                     sum_frac_wall=(projection[j]+mix[j])/wall[j])
        if n:
            for field in ("solidK","stored","shapeWork","solidLoss","constraintWork"):
                b[field+"_J"] = a[field][j]*E
        if name=="end":
            b.update(checks)
        budgets.append(b)


def graded_end(x, last, h, patch):
    while x < last:
        x += h
        if x >= patch:
            h *= 1.16
    return x


if __name__ == "__main__":
    for result in sorted(Path("runs").glob("*/*/result")):
        reduce(result.parent)
    if "final" in sys.argv:
        assert len(shots)==96 and len(rigid)==32 and len(set(r["run"] for r in shots+rigid))==128
    write("shots", shots)
    write("steel", rigid)
    write("energy", budgets)
    for r in shots+rigid:
        print(r['run'], *(r.get(k,'-') for k in ('status','end_ms','event','first_fold_ms',
              'contact_ms','et','en','plane_speed_m_s','load_speed_m_s','ledger_pass','reason')))
