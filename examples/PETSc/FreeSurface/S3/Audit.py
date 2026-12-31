# Distributed under the Boost Software License, Version 1.0.
"""Independent checks of the exported S3 events, impulse, work and placement."""
import csv
from collections import Counter, defaultdict
from math import cos, sin, radians, fsum, hypot, sqrt, isclose
from pathlib import Path
from statistics import median
import sys
from Batch import matrix

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

rows = read("report/s3-shots.csv")+read("report/s3-steel.csv")
budget = {(x["run"],x["event"]):x for x in read("report/s3-energy.csv")}
stats = defaultdict(list)
errors = defaultdict(float)
missing = set(matrix())
for r in rows:
    run = r["run"]
    path = Path("runs")/run
    tag = r["case"]
    soft = bool(r["mesh"])
    U, angle, h, outer = (float(r[k]) for k in ("U_m_s","down_deg","h_R","outer_min_R"))
    dt = float(r["dt_us" if soft else "dt_tau"])
    missing.remove((path.parent.name,tag,U,angle,r["law"],h,dt,outer,int(r["mesh"]) if soft else None))
    if r['samples']:
        stats[(r['node'],r['domain'])].append(r)
    if not r['steps']:
        assert r['status']!='done'
        continue
    a = [{k:float(v) for k,v in x.items()} for x in read(path/"trace.csv")]
    assert len(a)==int(r["steps"])
    R = .0262 if soft else .0035
    scale = R/U
    M = float(r['mass_kg'])
    mass = 1000*R**3
    x0, z0 = U*cos(radians(angle)), -U*sin(radians(angle))
    times = [s['t']*scale*1000 for s in a]
    def check(key, predicted, actual, tolerance=1.e-7):
        error = abs(predicted-float(actual))
        errors[key] = max(error,errors[key])
        assert error <= tolerance, (run,key,predicted,actual)
    def impulse(k, weight, event):
        vx = x0-mass*U/M*(fsum(s['drag'] for s in a[:k])+weight*a[k]['drag'])
        t = times[k-1]+weight*(times[k]-times[k-1]) if k else times[0]*weight
        vz = z0-9.81*t/1000+mass*U/M*(fsum(s['lift'] for s in a[:k])+weight*a[k]['lift'])
        check("impulse_m_s",vx,r[event+"_vx_m_s"])
        check("impulse_m_s",vz,r[event+"_vz_m_s"])
    check('initial_J',M*U*U/2,r['initial_K_J'])
    depth = [-(s['z']+s.get('low',-1)) for s in a]
    check('depth_mm',max(depth)*R*1000,r['depth_mm'])
    j = next((i for i in range(1,len(a)) if depth[i-1]>0>=depth[i]),None)
    assert bool(r['plane_ms']) == (j is not None)
    if j is not None:
        w = depth[j-1]/(depth[j-1]-depth[j])
        impulse(j,w,"plane")
        check("plane_ms",times[j-1]+w*(times[j]-times[j-1]),r['plane_ms'])
        assert int(budget[run,"plane"]['step_index'])==j+1
    loaded = [i for i,s in enumerate(a) if (s['normal']>0 if soft else s['loadedAbs']>1.e-10)]
    if loaded:
        check("last_ms",times[loaded[-1]],r["last_load_ms"])
        impulse(loaded[-1],1,"last")
    if soft:
        assert all((s['normal']>0)==(s['loadedAbs']>0) for s in a)
        folds = [i for i,s in enumerate(a) if max(s["endpointHits"],s["multiple"])>0]
        if folds:
            assert r["eligible"]=="False"
            check("fold_ms",times[folds[0]],r['first_fold_ms'])
        check("compression_pct",100*max(s['compression'] for s in a),r["compression_pct"])
        event = None
        for k, nxt in zip(loaded, loaded[1:]+[len(a)]):
            if (nxt-k-1)*dt>=2000 and a[k]['vz']>0 and any(d<0 for d in depth[k+1:nxt]):
                event=k
                break
        assert bool(r.get('exit_ms')) == (event is not None)
        if event is not None:
            impulse(event,1,"exit")
            check("duration_ms",(event-loaded[0]+1)*dt/1000,r["contact_ms"])
        if r.get("fit_et"):
            x, z = [0.], [R+.002]
            for s in a:
                x.append(x[-1]+dt*1.e-6*U*s['vx'])
                z.append(z[-1]+dt*1.e-6*U*s['vz'])
            tangent = (sqrt(z0*z0+2*9.81*.002)+z0)/9.81
            for q,key in [(x,'fit_vx_m_s'), (z,'fit_vz_m_s')]:
                def interpolate(q,time):
                    t = time*1.e6/dt
                    j = int(t)
                    return q[j]+(t-j)*(q[j+1]-q[j])
                slope = fsum(i*interpolate(q,tangent+.022+.0005*i) for i in range(-12,13))
                slope /= .0005*sum(i*i for i in range(-12,13))
                check("fit_m_s",slope,r[key])
    elif j and r['law'] in ('off','vent') and tag in ('W2','W4') and path.parent.name=="main":
        prior = Path("prior")/(tag+'-'+r['law']+'.csv')
        with (path/'trace.csv').open('rb') as f:
            same = prior.read_bytes()==b''.join(f.readline() for _ in range(j+2))
        old = read(prior)
        assert len(old)==j+1
        max_change = max(abs(float(x[field])-y[field]) for x,y in zip(old,a) for field in x)
        print(run,"S2 through crossing",len(old),"byte identical",same,"max field change",max_change)
        assert max_change<1.e-7
    for event in ('end','before_fold','last_observed','plane','departure'):
        b = budget.get((run,event))
        if not b:
            continue
        i = int(b["step_index"])
        E = mass*U*U
        wall = E*fsum(s['wallP']+s['wallF'] for s in a[:i])
        fluid = E*fsum(s['fluidP']+s['fluidF'] for s in a[:i])
        check("projection_J",wall-fluid,b["projection_J"])
        check("mixing_J",E*a[i-1]["mixing"],b["mixing_J"])
        check("loss_fraction",(wall-fluid)/(M*U*U/2),b["projection_frac_K0"])
        check("loss_fraction",E*a[i-1]["mixing"]/(M*U*U/2),b["mixing_frac_K0"])
        def total(keys):
            return fsum(float(b.get(key) or 0.) for key in keys.split())
        left = total("translation_J stored_J solidK_J solidLoss_J water_K_J inferred_export_J projection_J mixing_J")
        right = total("K0_J gravity_J gravity_shift_J constraintWork_J")
        check("ledger_J",left-right,b["balance_error_J"])
print(len(rows),"attempts",Counter(x['status'] for x in rows),len(missing),"missing")
if 'final' in sys.argv:
    assert not missing
print("Max reconstruction differences",dict(errors))
print("Scaled energy checks",Counter(x["ledger_pass"] for x in rows))
print("Placement by physical NUMA domain. Node domain cases samples misses local remote median_CPU median_steps/s")
for key, group in sorted(stats.items()):
    print(*key,len(group),*(sum(int(x[k]) for x in group) for k in
        ('samples','cpu_misses','local_pages','remote_pages')),
        *(round(median(float(x[k]) for x in group),5) for k in ('cpu_fraction','steps_s')))
print("No samples", [r["run"] for r in rows if not r['samples']])
print("Failures")
for r in rows:
    if r["status"]!="done" or r["ledger_pass"]!="True":
        print(r['run'],r["end_ms"],r["reason"],"ledger",r["ledger_pass"])

# These nominal comparisons were requested after scoring. They cannot change a score.
print("After scoring at the nominal plane crossing")
for shot in ("W1", "W2", "W3", "W4"):
    nominal = {r["law"]:r for r in rows if r["case"]==shot and r["run"].startswith("main/")}
    if not all(law in nominal and nominal[law].get("plane_ms") for law in ("off","vent","on")):
        continue
    for quantity in ("speed_m_s", "deg"):
        measured = float(nominal["on"]["measured_"+quantity])
        on, off, vent = [float(nominal[law]["plane_"+quantity]) for law in ("on","off","vent")]
        low, high = min(on,off,vent), max(on,off,vent)
        distance = measured - min(max(measured,low),high)
        print(shot,quantity,"measured",measured,"on",on,"off",off,"vent",vent,
              "signed distance outside range",distance)
        if quantity=="speed_m_s" and on<measured<min(off,vent):
            print("Fraction from on toward off and vent", (measured-on)/(off-on), (measured-on)/(vent-on))
