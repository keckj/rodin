# Distributed under the Boost Software License, Version 1.0.
"""Audit impulses, loads, scales, losses and the independent prescribed motion."""
import csv
import json
import math
import re
from pathlib import Path
import numpy as np
from Compare import history, measured, water, mass, g, R
from Readings import readings


def support_bound(row, nx, nz, capacity, lift, label):
    # Freeze all observed normals. At a common upper bound on pressure
    # and a prescribed lift, filling the steepest cuts first maximizes
    # brake. Intersect this piecewise linear envelope with the target ray.
    brake = row['inferred_brake_Ns']
    i = np.flatnonzero(capacity>0)
    assert np.all(nz[i]<0)
    i = i[np.argsort(nx[i]/nz[i])]
    B = np.cumsum(nx[i]*capacity[i])
    L = np.cumsum(-nz[i]*capacity[i])
    residual = B - brake/lift*L
    row[label+'_steepest_deg'] = math.degrees(math.atan2(B[0], L[0]))
    if residual[0] < 0:
        row[label+'_min_cap'] = 'infeasible'
        return
    assert residual[-1] < 0
    k = np.flatnonzero(residual<0)[0]
    frac = residual[k-1]/(residual[k-1]-residual[k])
    l = L[k-1]*(1-frac)+L[k]*frac
    b = B[k-1]*(1-frac)+B[k]*frac
    assert abs(b/l-brake/lift)<1.e-10
    row[label+'_min_cap'] = lift/l
    row[label+'_threshold_deg'] = math.degrees(math.atan2(nx[i[k]], -nz[i[k]]))


def save(name, rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with (Path('out') / ('e1-' + name + '.csv')).open('w') as stream:
        writer = csv.DictWriter(stream, list(fields), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def reference(order):
    # Direct polar quadrature of the second lab derivative of the negative
    # displacement potential. Use r = a sin(theta) for the rim singularity
    # and sqrt(t/T) for the power-law startup.
    x, w = np.polynomial.legendre.leggauss(order)
    theta = (1+x[:, None]) * np.pi/4
    azimuth = (1+x[None, :]) * np.pi
    T, U, W = 10.5e-6, 30, 10
    B = L = modified_B = modified_L = 0
    for s, weight in zip((1+x)/2, w):
        a = math.sqrt(3*R*W*T) * s
        r = a * np.sin(theta)
        dx = r*np.cos(azimuth)
        b = a*np.cos(theta)
        p = 1000/(3*np.pi*R) * ((3*R*W+2*U*dx)**2/b - 4*U**2*b)
        assert np.min(p) > 0
        measure = r*b * np.outer(w, w)*np.pi**2/4 * weight*s
        dL = p * measure
        B += np.sum(dL * dx/R)
        L += dL.sum()
        # Secondary sensitivity only. Scolan (2014), Eq. 13, with
        # the horizontal axis called x. Retain the positive part.
        dy = r*np.sin(azimuth)
        c = 2*U/(3*R)
        gx = (2/np.pi)*((W+c*dx)*dx/b-c*b)
        gy = (2/np.pi)*(W+c*dx)*dy/b
        correction = W**2 + gx**2 + gy**2 - ((gx-U)*dx + gy*dy)**2/(R**2+r**2)
        positive = np.maximum(0, p-500*correction)*measure
        modified_B += np.sum(positive*dx/R)
        modified_L += positive.sum()
    assert abs(B-.10584) < 1.e-11 and abs(L-1.47) < 1.e-11
    print('Pressure quadrature', order, 'N', B, L, 'positive MLM',
          modified_B, modified_L, flush=True)
    return B, L


def placement(path, row):
    file = path / 'placement.jsonl'
    if file.exists():
        samples = [json.loads(line) for line in file.read_text().splitlines()]
        if samples:
            last = samples[-1]
            row.update(node=last['node'], cpu=last['core'], load=last['load'],
                       throughput=last['rate'], samples=len(samples),
                       cpu_miss=sum(r['core'] != r['cpu'] for r in samples),
                       pages=sum(sum(r['pages'].values()) for r in samples),
                       remote=sum(p for r in samples for n,p in r['pages'].items()
                                  if int(n) != r['node']))


def details(path, a, row, end, zones):
    # A cut on a face shares area with other cuts on the same step
    # and face. Distribute that area in proportion to normal load.
    data = np.loadtxt(path/'cuts.csv', delimiter=',', skiprows=1, ndmin=2)
    if not data.size:
        return
    data = data[data[:, 0] <= a.step[-1]]
    k = data[:, 0].astype(int)
    start, stop = a.time[k-1], a.time[k]
    dt = stop - start
    fraction = np.clip((end-start)/dt, 0, 1)
    normal, ix, iz = data[:, 7:10].T
    nx, ny, nz = data[:, 17:20].T
    assert np.all(normal != 0) and np.allclose(nx*normal, -ix, atol=1e-16, rtol=0)
    assert np.allclose(nz*normal, -iz, atol=1e-16, rtol=0)
    _, face = np.unique(data[:, :4], axis=0, return_inverse=True)
    area = 2*data[:, 6]*abs(normal)/np.bincount(face, abs(normal))[face]
    assert np.allclose(np.bincount(k, area, minlength=len(a)), a.wet, atol=1e-16, rtol=1e-10)
    B = -2 * ix
    L = 2 * iz
    err = math.hypot(B@fraction + np.interp(end,a.time,a.ix),
                     L@fraction - np.interp(end,a.time,a.iz))
    assert err < 1.e-10
    tensile = normal < 0
    row.update(pull_B_mNs=B[tensile]@fraction[tensile]*1e3,
               pull_L_mNs=L[tensile]@fraction[tensile]*1e3,
               rear_pull_B_mNs=B[tensile & (nx<0)]@fraction[tensile & (nx<0)]*1e3)
    exposure = area*dt
    area_time = exposure@fraction
    row.update(cut_closure_Ns=err, mean_loaded_mm2=area_time/end*1e6,
               pressure_kPa=2*(normal@fraction)/area_time/1e3,
               rearward_normal_B_mNs=B[nx<0]@fraction[nx<0]*1e3,
               above_equator_L_mNs=L[nz>0]@fraction[nz>0]*1e3,
               front_above_water_B_mNs=B[(nx>0)&(data[:,5]>0)]@fraction[(nx>0)&(data[:,5]>0)]*1e3,
               max_height_mm=1e3*max(data[fraction>0,5]),
               peak_wet_mm2=max(a.wet[a.time<=end])*1e6)
    if row['event'] in ('driven','immersion','depth limit'):
        return
    peak = a.time[np.argmin(a.z)]
    cuts = [0, peak*2/3, peak+(end-peak)/3, end]
    face_axis = np.argmax(np.abs([nx,ny,nz]), axis=0)
    masks = dict(front=(face_axis==0)&(nx>=0), rear=(face_axis==0)&(nx<0),
                 sides=face_axis==1, belly=(face_axis==2)&(nz<=0), top=(face_axis==2)&(nz>0))
    total = np.zeros(2)
    for stage,t0,t1 in zip(['entry','turn','recoil'], cuts, cuts[1:]):
        overlap = np.maximum(0, np.minimum(t1,stop)-np.maximum(t0,start))/dt
        for sector, mask in masks.items():
            w = overlap*mask
            b,l = B@w, L@w
            total += (b,l)
            A = exposure@w
            zones.append(dict(run=path.name, stage=stage, sector=sector,
                              start_ms=t0*1000, end_ms=t1*1000, B_mNs=b*1000,
                              L_mNs=l*1000, mean_loaded_mm2=A/(t1-t0)*1e6,
                              pressure_kPa=2*(normal@w)/A/1e3 if A else ''))
    assert np.allclose(total,[row['brake_Ns'],row['lift_Ns']],rtol=0,atol=1.e-10)
    if row['source'] != 'D1':
        return
    dB = row['inferred_brake_Ns']-row['brake_Ns']
    observed_lift = row['inferred_lift_Ns'] or row['inferred_dpz_Ns']
    support_bound(row, nx, nz, 2*normal*fraction, observed_lift, 'load_factor')
    support_bound(row, nx, nz, exposure*fraction*1e6, observed_lift, 'pressure_MPa')
    row['flat_tilt_limit_deg'] = math.degrees(math.acos(1-row['depth_R']))
    row['above_level_needed_mm'] = 1e3*R*(1-row['depth_R']-
        observed_lift/math.hypot(observed_lift,row['inferred_brake_Ns']))
    # Best case for additional brake at constant lift. Use the
    # time-averaged support, then a separate 4 pi R² ceiling.
    speed = row['input_m_s']
    re = 2*R*speed/1.e-6
    cf = .075/(math.log10(re)-2)**2
    q = 500*speed**2
    air_Re = 2*R*speed/1.5e-5
    unit_drag = .5*1.2*speed**2*np.pi*R**2
    spin_cf = .075/(math.log10(2*re)-2)**2
    row.update(required_force_N=dB/end, delta_B_mNs=1e3*dB,
               target_tilt_deg=math.degrees(math.atan2(row['inferred_brake_Ns'],observed_lift)),
               tilt_deg=math.degrees(math.atan2(row['brake_Ns'],row['lift_Ns'])),
               required_shear_kPa=dB/area_time/1e3, extra_area_at_q_mm2=dB/(end*q)*1e6,
               shear_over_normal=dB/row['sum_normal_Ns'], Re=re, ITTC_cf=cf,
               ITTC_loaded_mNs=1e3*cf*q*area_time, ITTC_full_mNs=1e3*cf*q*4*np.pi*R**2*end,
               capillary_mNs=1e3*.072*2*np.pi*R*end, needed_line_m=dB/(.072*end),
               air_Re=air_Re,air_unit_cd_mNs=unit_drag*end*1e3,
               air_needed_cd=dB/(unit_drag*end),
               spin_unit_ITTC_loaded_mNs=1e3*spin_cf*4*q*area_time,
               shear_cap_mNs=1e3*.06*row['sum_normal_Ns'],
               vx_before=np.interp(end-.0001,a.time,a.vx)-row['exit_vx_m_s'],
               vx_after=np.interp(end+.0001,a.time,a.vx)-row['exit_vx_m_s'],
               one_frame_shift_mm=row['vx_error_m_s']*.1,
               excess_scale_pct=100*row['vx_error_m_s']/row['exit_vx_m_s'])


def budgets(path, a, row, end):
    def read(name):
        return np.atleast_1d(np.genfromtxt(path/(name+'.csv'), delimiter=',',
                                           names=True)).view(np.recarray)
    p, tr = read('projection'), read('transfer')
    n = len(a)-1
    w = np.clip((end-a.time[:-1])/np.diff(a.time), 0, 1)
    if min(len(p),len(tr)) >= n:
        for label in ('contact','pressure','projection','recoil','net','afterTransfer'):
            row[label+'_J'] = 2*p[label][:n]@w
        for label in ('mixing','total','near'):
            row[label+'_sum'] = 2*tr[label][:n]@w
        for label in ('crestCount','backtracks','gapRetries'):
            row[label+'_sum'] = int(sum(tr[label][:n][w>0]))
        assert abs(row['net_J']-row['total_sum']-row['afterTransfer_J']) < 1.e-10
    if row['event'] in ('exit','immersion','depth limit'):
        speed = row.get('exit_m_s',math.hypot(a.vx[-1],a.vz[-1]))
        row['loss_J'] = mass*(row['input_m_s']**2-speed**2)/2
    if row['event'] in ('exit','immersion','depth limit','replay','driven'):
        shifts = read('window')
        shifts = shifts[shifts.step < np.searchsorted(a.time,end)]
        row['volume_residual_m3'] = np.interp(end,a.time,a.volume)-a.volume[0]-sum(
            shifts.water_kg_change*w[shifts.step.astype(int)])/1000


def main():
    for order in (48, 96, 192):
        ref_B, ref_L = reference(order)
    rows, zones, frames = [], [], []
    for source, folder in [('D1','saved'), ('E1','runs')]:
        for path in sorted(Path(folder).iterdir()):
            if path.name.startswith(('N_', 'S_')):
                continue
            if not (path/'command').exists():
                continue
            status = (path/'code').read_text().strip() if (path/'code').exists() else 'active'
            row = dict(source=source, run=path.name, status=status, event='unavailable')
            rows.append(row)
            cmd = (path/'command').read_text().split()
            args = cmd[cmd.index('-c')+3:]
            placement(path,row)
            if status == 'active' or not (path/'history.csv').exists():
                continue
            a = history(path)
            row.update(last_time_s=a.time[-1], domain='layers', wall_s=a.wall[-1],
                       h_R=args[2], hz_R=args[3], dt_us=args[7],
                       program=Path(cmd[cmd.index('-c')+2]).name,
                       stop=re.sub(r'\x1b\[[0-9;]*m', '', (path/'log').read_text())
                             .strip().split('\n')[-1][-200:])
            end = a.time[-1]
            if path.name.startswith('W'):
                row.update(measured(int(path.name[1])))
                water(row,a,args,path)
                if row['event']=='exit':
                    end = row['exit_time_s']
                    if source == "D1" and "m1-t1" in path.name:
                        frames.append(readings(row,a))
            else:
                row.update(input_m_s=args[0],input_deg=args[1],layer_R=args[4],
                           reach_R=args[5],wall_R=args[6],spin_ratio=args[9],shear_cap=args[10],
                           initial_nodes=a.nodes[0],initial_tets=a.cells[0],
                           depth_R=1-min(a.z)/R,max_penetration_m=max(a.penetration),
                           time_at_depth_s=a.time[np.argmin(a.z)],min_quality=min(a.qmin),
                           max_nodal_mass_defect=max(a.defect),mmg_fits=int(a.fits[-1]),
                           velocity_error_m_s=max(a.velocity_error_m_s))
            if path.name.startswith(('P','T')):
                case = 'W'+path.name[1]
                source_path = (Path('runs')/(case+'-repair-00') if path.name.startswith('T')
                               else Path('saved')/(case+'-m0-t0-s0-f0-b3-l240-layers'))
                a0 = history(source_path)
                k = np.flatnonzero((a0.z[:-1]<R)&(a0.z[1:]>=R)&(a0.vz[1:]>0))[0]
                end = np.interp(R,a0.z[k:k+2],a0.time[k:k+2])
                assert max(a.velocity_error_m_s) < 1.e-12
                assert np.allclose(a.time,a0.time[:len(a)],rtol=0,atol=1.e-14)
                distance = max(np.hypot(a.x-a0.x[:len(a)],a.z-a0.z[:len(a)]))
                assert distance < 1.e-10
                row.update(event='censored', domain='replay', case=case, path_error_m=distance)
                if a.time[-1] >= end:
                    row.update(event='replay', exit_time_s=end,
                               brake_Ns=-np.interp(end,a.time,a.ix),
                               lift_Ns=np.interp(end,a.time,a.iz))
            elif path.name.startswith('R') and status in ('0','recovered'):
                assert abs(end-10.5e-6)<1e-14 and max(a.velocity_error_m_s)<1e-12
                assert max(abs(a.vx-30))+max(abs(a.vz+10))<1e-10
                b,l = -a.ix[-1]/end, a.iz[-1]/end
                row.update(event='driven', domain='driven', case='R', mean_B_N=b, mean_L_N=l,
                           brake_Ns=b*end, lift_Ns=l*end, error_B=b/ref_B-1,
                           error_L=l/ref_L-1, inside=abs(b/ref_B-1)<=.30 and abs(l/ref_L-1)<=.2)
            if row['event'] in ('exit','driven','replay'):
                details(path,a,row,end,zones)
                budgets(path,a,row,end)
            print(row['run'], status, row['event'], *(round(row[k],6) for k in (
                'vx_error_m_s','exit_deg','mean_B_N','mean_L_N','error_B','error_L') if k in row),
                  flush=True)
    save('table',rows)
    save('zones',zones)
    save('readings',frames)
    comparison(rows)


def comparison(rows):
    results = {r['run']:r for r in rows if r['source']=='E1'}
    changes = []
    second = {'sealed','bound','repair','outlet','capillary','inviscid','stock'}
    for label in sorted({k.split('-')[1] for k in results}):
        baseline = ('stock' if label in second else
                    'midpoint' if label in ('central', 'recover') else 'base')
        change = dict(change=label, control=baseline)
        for case in ('W2', 'W4', 'R'):
            suffix = '0.075-20-b2.25' if case=='R' else '00'
            a,b = [results.get(f'{case}-{j}-{suffix}', {}) for j in (baseline,label)]
            change[case+'_status'] = b.get('event','')
            if a.get('event') == b.get('event') == 'driven':
                change.update(drag_N=b['mean_B_N'], lift_N=b['mean_L_N'],
                              gain_N=b['mean_B_N']-a['mean_B_N'],
                              error_improves=abs(b['error_B'])<abs(a['error_B']),
                              inside=b['inside'])
            if a.get('event') == b.get('event') == 'exit':
                change[case+'_brake_gain_m_s'] = (b['brake_Ns']-a['brake_Ns'])/mass
                change[case+'_lift_change_mNs'] = 1e3*(b['lift_Ns']-a['lift_Ns'])
                change[case+'_angle_error_deg'] = b['angle_error_deg']
                change[case+'_mix_J'] = b['mixing_sum']
                change[case+'_depth_R'] = b['depth_R']
            elif b.get('event')=='censored':
                change[case+'_stop_ms'] = 1000*b['last_time_s']
        changes.append(change)
    if changes:
        save('changes',changes)
    for key in ('cpu_miss','pages','remote'):
        print(key,sum(r.get(key,0) for r in results.values()))
    for key in ('load','throughput','cut_closure_Ns','closure_Ns'):
        values = [r[key] for r in results.values() if key in r]
        if values:
            print(key, min(values), np.median(values), max(values))


if __name__ == '__main__':
    main()
