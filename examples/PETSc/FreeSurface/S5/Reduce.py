# Distributed under the Boost Software License, Version 1.0.
"""Extend the S3 reductions with clocks, independent recoil and wall sectors."""
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import median
import sys
import numpy as np
from Batch import chart, matrix
import Baseline

report = Path("report")
sectors, checks = [], []
trials = {}
observables = dict(et=('A', .825, .040), en=('A', .700, .040),
                   contact_ms=('B', 15, 2), t99_ms=('B', 15, 2),
                   load_to_plane_ms=('B', 15, 2), plane_span_ms=('B', 15, 2),
                   plane_ms=('B', 15, 2))


def write(name, rows):
    with (report/('s5-'+name+'.csv')).open('w') as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(k for r in rows for k in r)),
                                lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def process(folder):
    Baseline.reduce(folder)
    row = Baseline.shots[-1]
    case, name = row['case'], folder.parent.name
    assert (name, case) not in trials
    trials[name, case] = row
    saved = Path("checkpoint")/str(row['job'])/row['run']
    if saved.exists():
        for fn in ('trace.csv','sectors.csv','placement'):
            buf = (saved/fn).read_bytes()
            assert (folder/fn).read_bytes().startswith(buf)
        row['checkpoint_steps'] = (saved/'trace.csv').read_bytes().count(b'\n')-1
    moved = folder/'affinity.json'
    if moved.exists():
        change = json.loads(moved.read_text())
        assert (change['before'],change['domain'],change['pid'])==(row['cpu'],row['domain'],row['pid'])
        observed = np.loadtxt(folder/'placement')[:,3]
        expected = np.where(np.arange(len(observed)) < change['samples'], row['cpu'], change['after'])
        row.update(cpu_misses=int(sum(observed!=expected)), final_cpu=change['after'],
                   switch_step=change['steps'], switch_sample=change['samples'],
                   cache=change['cache'], before_steps_s=change['steps']/np.loadtxt(folder/'placement')[change['samples']-1,0])
        if 'steps' in row:
            row['after_steps_s'] = (row['steps']-change['steps'])/(row['seconds']-change['steps']/row['before_steps_s'])
    assert 'S5_CHART='+str(chart(name)) in (folder/'command').read_text().split()
    print(name, case, row['status'], *(f'{row[k]:.6g}' for k in ['end_ms','et','en','contact_ms','plane_ms','t99_ms'] if k in row),
          row.get('ledger_pass'), row.get('reason'))
    if 'steps' not in row:
        return
    a = np.genfromtxt(folder/'trace.csv', delimiter=',', names=True, ndmin=1).view(np.recarray)
    old = Path('prior')/name/(case+'.csv')
    if old.exists():
        assert old.read_bytes() == (folder/'trace.csv').read_bytes()
        row['S3_identical'] = True
    prefix = Path('interrupted')/row['run']
    if prefix.exists():
        for fn in ['trace.csv','sectors.csv','input']:
            prior = (prefix/fn).read_bytes()
            assert (folder/fn).read_bytes().startswith(prior)
        row['prefix_steps'] = (prefix/'trace.csv').read_bytes().count(b'\n')-1
    if row["status"] != "done":
        return
    radius = .0262
    speed = row['U_m_s']
    theta = math.radians(row['down_deg'])
    incident = speed*math.cos(theta)
    down = speed*math.sin(theta)
    mass = row['mass_kg']
    dt = row['dt_us']*1.e-6
    scale = 1000*radius**3*speed
    steps, = a.shape
    time = np.arange(1,steps+1)*dt
    assert np.max(abs(a.t*radius/speed-time)) < 1.e-10
    s = np.loadtxt(folder/'sectors.csv', delimiter=',', skiprows=1)
    assert np.isfinite(s).all()
    s = s.reshape(steps,12,12)
    assert np.max(abs(s[:,:,0]-a.t[:,None])) < 1.e-10
    assert (s[:,:,1] == np.arange(12)).all()
    sums = s.sum(axis=1)
    defect = max(np.max(abs(sums[:,k]-v)) for k,v in
                 [(2,a.drag),(3,a.lift),(5,a.filmLift),(7,a.loaded),(11,a.loadedAbs),(11,a.normal)])
    assert defect < 1.e-9, (name, case, defect)
    x = incident-np.cumsum(sums[:,2])*scale/mass
    z = -down-9.81*time+np.cumsum(sums[:,3])*scale/mass
    error = max(np.max(abs(x-speed*a.vx)),np.max(abs(z-speed*a.vz)))
    assert error < 1.e-6*speed
    h = np.r_[.002, radius*(a.z+a.low)]
    up = np.flatnonzero((h[1:]>=0) & (h[:-1]<0))
    entered = np.flatnonzero((h[1:]<0) & (h[:-1]>=0))
    crossing = lambda i: (i+h[i]/(h[i]-h[i+1]))*dt*1000
    if len(up) and len(entered):
        assert abs(crossing(up[0])-row['plane_ms']) < 1.e-7
        row.update(plane_entry_ms=crossing(entered[0]), plane_span_ms=crossing(up[0])-crossing(entered[0]),
                   load_to_plane_ms=crossing(up[0])-row['first_ms'],
                   last_plane_return_ms=crossing(up[-1]))
    row.update(sector_defect=defect, recoil_m_s=error, edge_frac=sums[:,10].sum()/sums[:,11].sum(),
               wet_end_R2=sums[-1,8], peak_end_fill=s[-1,:,9].max(), plane_returns=len(up))
    if 'exit_ms' not in row:
        return
    # Independent search using the sum over sectors and integer step indices.
    loaded = sums[:,11]>0
    first = np.flatnonzero(loaded)[0]
    for j in np.flatnonzero(loaded):
        quiet = int(round(.002/dt))
        if (j+quiet < steps and not np.any(loaded[j+1:j+quiet+1]) and z[j]>0
                and np.any(h[j+2:j+quiet+2]>0)):
            break
    else:
        raise AssertionError('No matching departure')
    end = j+1
    # Split the departure integral at a fixed launch time to inspect long tails.
    cut = min(end,round(.015/dt))
    row.update(after15_brake_Ns=scale*sums[cut:end,2].sum(),
               after15_front_brake_Ns=scale*s[cut:end,:3,2].sum(),
               after15_front_film_brake_Ns=scale*s[cut:end,:3,4].sum())
    scalar = np.cumsum(sums[:end,11])
    almost = np.searchsorted(scalar,.99*scalar[-1])+1
    assert abs((end-first)*dt*1000-row['contact_ms']) < 1.e-7
    assert abs((almost-first)*dt*1000-row['t99_ms']) < 1.e-7
    assert abs(x[j]/incident-row['et']) < 1.e-6 and abs(z[j]/down-row['en']) < 1.e-6
    if len(up) and first <= up[0] < end:
        i = up[0]
        # Include the crossing step only in the "through plane" part.
        tail = sums[i+1:end]
        row.update(plane_step=i+1, plane_support_N=scale*sums[i,11]/dt,
                   plane_wet_R2=sums[i,8], post_plane_abs_frac=tail[:,11].sum()/scalar[-1],
                   post_plane_brake_Ns=scale*tail[:,2].sum(),
                   post_plane_lift_Ns=scale*tail[:,3].sum(),
                   height_exit_mm=h[end]*1000)
    # A clock from the integer step count avoids drift at an inclusive limit.
    row.update(contact_ms=(end-first)*row['dt_us']/1000,
               t99_ms=(almost-first)*row['dt_us']/1000)
    row.update(loaded_steps=int(loaded.sum()), gaps=int(end-first-loaded[:end].sum()),
               late_loads=int(loaded[end:].sum()), wet_exit_R2=sums[j,8],
               peak_exit_fill=s[j,:,9].max(), wet_min_after_R2=min(sums[end:,8]),
               I_brake_Ns=scale*sum(sums[:end,2]), I_lift_Ns=scale*sum(sums[:end,3]),
               front_brake_Ns=scale*s[:end,:3,2].sum(), front_lift_Ns=scale*s[:end,:3,3].sum(),
               rest_brake_Ns=scale*s[:end,3:,2].sum(), rest_lift_Ns=scale*s[:end,3:,3].sum(),
               last_support_N=scale*sums[j,11]/dt,
               tail_brake_Ns=scale*sum(sums[almost:end,2]), tail_lift_Ns=scale*sum(sums[almost:end,3]))
    for lo,hi in [(i,i+1) for i in range(12)]+[(0,3),(3,12),(3,6),(6,12),(0,12)]:
        band = s[first:end,lo:hi,:].sum(axis=1)
        integ = band.sum(axis=0)*scale
        duration = (end-first)*dt
        item = dict(run=row['run'], case=case, setting=name, h_R=row['h_R'], dr_R=row['dr_R'],
                    dt_us=row['dt_us'], outer_min_R=row['outer_min_R'], mesh=row['mesh'],
                    eligible=row['eligible'], first_fold_ms=row.get('first_fold_ms'),
                    from_deg=15*lo, to_deg=15*hi, duration_ms=duration*1000)
        for k,key in [(2,'brake'),(3,'lift')]:
            force = band[:,k]*scale/dt
            item.update({key+'_Ns':integ[k], 'film_'+key+'_Ns':integ[k+2],
                         'pressure_'+key+'_Ns':integ[k]-integ[k+2],
                         'mean_'+key+'_N':integ[k]/duration,
                         'max_'+key+'_N':max(force), 'min_'+key+'_N':min(force)})
        item.update(mean_area_R2=band[:,6].mean(), mean_pressure_area_R2=band[:,7].mean(),
                    mean_wet_R2=band[:,8].mean(), pressure_area_time_R2_ms=band[:,7].sum()*dt*1000,
                    peak_pressure_area_R2=band[:,7].max(), pressure_steps=int(np.sum(band[:,7]>0)),
                    edge_Ns=integ[10], absolute_Ns=integ[11])
        sectors.append(item)


def common_window():
    """Compare loads at like times without any data from a folded step."""
    ready = [r for r in trials.values() if r.get('ledger_pass') and r['status']=='done']
    if not ready:
        return
    # End on the common time grid, no later than 5 ms after initialization.
    stop = min([5000]+[int((r['first_fold_step']-1)*r['dt_us']) for r in ready if r['fold_steps']])
    stop -= stop % 25
    print('Common window ends at',stop,'us')
    if not stop:
        return
    rows = []
    for r in ready:
        dt = r['dt_us']
        size = int(stop/dt)
        assert size*dt == stop and size < r.get('first_fold_step',size+1)
        data = np.loadtxt(Path('runs')/r['run']/'sectors.csv',delimiter=',',skiprows=1,max_rows=size*12)
        s = data.reshape(size,12,12)
        scale = 1000*.0262**3*r['U_m_s']
        for lo,hi in [(0,3),(3,6),(6,12),(0,12)]:
            band = s[:,lo:hi].sum(axis=1)
            integ = band.sum(axis=0)*scale
            rows.append(dict(run=r['run'], case=r['case'], end_ms=stop/1000,
                             from_deg=15*lo, to_deg=15*hi, full_run_eligible=r['eligible'],
                             brake_Ns=integ[2], lift_Ns=integ[3],
                             pressure_brake_Ns=integ[2]-integ[4], film_brake_Ns=integ[4],
                             pressure_lift_Ns=integ[3]-integ[5], film_lift_Ns=integ[5],
                             mean_brake_N=integ[2]*1.e6/stop,
                             peak_brake_N=band[:,2].max()*scale*1.e6/dt,
                             pressure_area_time_R2_ms=band[:,7].sum()*dt*.001,
                             absolute_Ns=integ[11]))
    write('early',rows)


def score():
    for key,(case,goal,tol) in observables.items():
        def q(name):
            return trials[name,case][key]
        cross = ('t40','t33','h40','joint')
        required = cross+('r10','n4','n8')
        records = [trials[n,case] for n in required]
        eligible = all(r.get('eligible') for r in records)
        item = dict(case=case,observable=key,low=goal-tol,high=goal+tol,limit=tol/2,
                    all_eligible=eligible,
                    folded_settings=' '.join(n for n in required if trials[n,case].get('fold_steps')),
                    estimate=trials['joint',case].get(key),conditional='undecided')
        checks.append(item)
        # Report sensitivity of a completed post-fold history for diagnosis only.
        if not all(r['status']=='done' and r.get('ledger_pass') and key in r for r in records):
            continue
        x = q('joint')
        item['point'] = 'below' if x<goal-tol else 'above' if x>goal+tol else 'inside'
        changes = dict(p25=q('t33')-q('t40'),p12=q('joint')-q('h40'),
                       t40=q('h40')-q('t40'),t33=q('joint')-q('t33'),
                       domain=q('joint')-q('r10'),m46=q('joint')-q('n4'),m68=q('n8')-q('joint'))
        pitch = max(abs(changes['p25']),abs(changes['p12']))
        step = max(abs(changes['t40']),abs(changes['t33']))
        outer = abs(changes['domain'])
        mesh = max(abs(changes['m46']),abs(changes['m68']))
        error = max(pitch+step+outer+mesh, .0125 if case=='B' else 0)
        span = float(np.ptp([q(n) for n in cross]))
        valid = eligible and max(error,span,outer,mesh) <= tol/2
        lo = min(x-error,*[q(n) for n in required])
        hi = max(x+error,*[q(n) for n in required])
        if valid and lo>=goal-tol and hi<=goal+tol:
            item['conditional'] = 'pass'
        if valid and (hi<goal-tol or lo>goal+tol):
            item['conditional'] = 'fail'
        item.update(error=error, pitch_error=pitch, time_error=step, domain_error=outer,
                    mesh_error=mesh, span=span, settled=valid, **changes)
    for r in checks:
        r['verdict'] = r['conditional'] if r['case']=='A' else 'undecided'
    write('decisions',checks)


def audit(final):
    rows = list(trials.values())
    done = [r for r in rows if r['status']=='done']
    print('Archived',len(rows),'completed',len(done),'eligible',sum(bool(r.get('eligible')) for r in rows))
    print('Identical S3 histories',sum(r.get('S3_identical',False) for r in rows))
    print('Reboot snapshots reproduced',sum('checkpoint_steps' in r for r in rows))
    print('Interrupted prefixes reproduced',sum('prefix_steps' in r for r in rows),
          'steps',sum(r.get('prefix_steps',0) for r in rows))
    if final:
        assert set(trials)=={(r[0],r[1]) for r in matrix()}
        assert sum('checkpoint_steps' in r for r in rows)==len(list(Path('checkpoint').glob('*/*/*/meta.json')))
        assert sum(r.get('S3_identical',False) for r in rows)==4
        assert sum('prefix_steps' in r for r in rows)==len(list(Path('interrupted').glob('*/*/result')))
    groups = defaultdict(list)
    for r in done:
        groups[r['node'],r['domain']].append(r)
    for key, group in sorted(groups.items()):
        print(*key, 'cases',len(group),'median CPU, steps/s',
              *[round(median(r[k] for r in group),5) for k in ['cpu_fraction','steps_s']])
    for key in ['samples','cpu_misses','local_pages','remote_pages','fold_steps','late_loads','repairs','bisections']:
        print('sum',key,sum(r.get(key,0) for r in done))
    if done:
        for key in ['edge_frac','recoil_m_s','sector_defect','max_combined_error','max_coupling_iterations']:
            print('max',key,max(r[key] for r in done))
        for key in ['min_J','min_capacity']:
            print('min',key,min(r[key] for r in done))
        ends = [r for r in Baseline.budgets if r['event']=='end']
        for key in ['max_dm','max_dx','max_dz','max_dE','max_over','max_defect','max_filmDefect',
                    'wall_error','fluid_error','mixing_error','projection_error','body_dp','body_de',
                    'shape_dp','shape_de','coupling','film_residual','combined_error']:
            print('max',key,max(r[key] for r in ends))
        for key in ['min_lossP','min_lossF','min_mixStep']:
            print('min',key,min(r[key] for r in ends))


if __name__ == '__main__':
    final = 'final' in sys.argv
    for result in sorted(Path('runs').glob('*/*/result')):
        process(result.parent)
    write('table',Baseline.shots)
    write('sectors',sectors)
    write('energy',Baseline.budgets)
    audit(final)
    common_window()
    if final:
        score()
