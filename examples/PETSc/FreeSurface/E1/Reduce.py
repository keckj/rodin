# Distributed under the Boost Software License, Version 1.0.
"""Audit impulses, loads, scales, losses and the independent prescribed motion."""
import csv
import json
import math
from pathlib import Path
import numpy as np
from Compare import history, measured, water, mass, g, R


def save(name, rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with (Path('out') / ('e1-' + name + '.csv')).open('w') as stream:
        writer = csv.DictWriter(stream, list(fields), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def reference():
    # Direct polar quadrature of the second lab derivative of the negative
    # displacement potential. Use r = a sin(theta) for the rim singularity
    # and sqrt(t/T) for the power-law startup.
    x, w = np.polynomial.legendre.leggauss(24)
    theta = (1+x[:, None]) * np.pi/4
    azimuth = (1+x[None, :]) * np.pi
    T, U, W = 10.5e-6, 30, 10
    B = L = 0
    for s, weight in zip((1+x)/2, w):
        a = math.sqrt(3*R*W*T) * s
        r = a * np.sin(theta)
        dx = r*np.cos(azimuth)
        b = a*np.cos(theta)
        p = 1000/(3*np.pi*R) * ((3*R*W+2*U*dx)**2/b - 4*U**2*b)
        assert np.min(p) > 0
        dL = p * r*b * np.outer(w, w)*np.pi**2/4 * weight*s
        B += np.sum(dL * dx/R)
        L += dL.sum()
    assert abs(B-.10584) < 1.e-11 and abs(L-1.47) < 1.e-11
    print('Independent pressure integration N', B, L, flush=True)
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
    assert np.all(normal > 0) and np.allclose(nx*normal, -ix, atol=1e-16, rtol=0)
    assert np.allclose(nz*normal, -iz, atol=1e-16, rtol=0)
    _, face = np.unique(data[:, :4], axis=0, return_inverse=True)
    area = 2*data[:, 6]*normal/np.bincount(face, normal)[face]
    assert np.allclose(np.bincount(k, area, minlength=len(a)), a.wet, atol=1e-16, rtol=1e-10)
    B = -2 * ix
    L = 2 * iz
    err = math.hypot(B@fraction + np.interp(end,a.time,a.ix),
                     L@fraction - np.interp(end,a.time,a.iz))
    assert err < 1.e-10
    exposure = area*dt
    area_time = exposure@fraction
    row.update(cut_closure_Ns=err, mean_loaded_mm2=area_time/end*1e6,
               pressure_kPa=2*(normal@fraction)/area_time/1e3,
               rearward_normal_B_mNs=B[nx<0]@fraction[nx<0]*1e3,
               above_equator_L_mNs=L[nz>0]@fraction[nz>0]*1e3,
               front_above_water_B_mNs=B[(nx>0)&(data[:,5]>0)]@fraction[(nx>0)&(data[:,5]>0)]*1e3,
               max_height_mm=1e3*max(data[fraction>0,5]),
               peak_wet_mm2=max(a.wet[a.time<=end])*1e6)
    if row['source'] != 'D1':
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
    dB = row['inferred_brake_Ns']-row['brake_Ns']
    observed_lift = row['inferred_lift_Ns'] or row['inferred_dpz_Ns']
    # Best case for additional brake at constant lift. Use the
    # load-weighted mean area, then a separate 4 pi R² ceiling.
    speed = row['input_m_s']
    re = 2*R*speed/1.e-6
    cf = .075/(math.log10(re)-2)**2
    q = 500*speed**2
    row.update(required_force_N=dB/end, delta_B_mNs=1e3*dB,
               target_tilt_deg=math.degrees(math.atan2(row['inferred_brake_Ns'],observed_lift)),
               tilt_deg=math.degrees(math.atan2(row['brake_Ns'],row['lift_Ns'])),
               required_shear_kPa=dB/area_time/1e3, extra_area_at_q_mm2=dB/(end*q)*1e6,
               shear_over_normal=dB/row['sum_normal_Ns'], Re=re, ITTC_cf=cf,
               ITTC_loaded_mNs=1e3*cf*q*area_time, ITTC_full_mNs=1e3*cf*q*4*np.pi*R**2*end,
               capillary_mNs=1e3*.072*2*np.pi*R*end, needed_line_m=dB/(.072*end),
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
        for label in ('mixing','total','near','crestCount'):
            row[label+'_sum'] = 2*tr[label][:n]@w
        assert abs(row['net_J']-row['total_sum']-row['afterTransfer_J']) < 1.e-10
    if row['event'] == 'exit':
        row['loss_J'] = mass*(row['input_m_s']**2-row['exit_m_s']**2)/2
        shifts = read('window')
        shifts = shifts[shifts.step < np.searchsorted(a.time,end)]
        row['volume_residual_m3'] = np.interp(end,a.time,a.volume)-a.volume[0]-sum(
            shifts.water_kg_change*w[shifts.step.astype(int)])/1000


def main():
    ref_B, ref_L = reference()
    rows, zones = [], []
    for source, folder in [('D1','saved'), ('E1','runs')]:
        for path in sorted(Path(folder).iterdir()):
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
                       h_R=args[2], hz_R=args[3], dt_us=args[7])
            end = a.time[-1]
            if path.name.startswith('W'):
                row.update(measured(int(path.name[1])))
                water(row,a,args,path)
                if row['event']=='exit':
                    end = row['exit_time_s']
            elif status=='0':
                assert abs(end-10.5e-6)<1e-14 and max(a.velocity_error_m_s)<1e-12
                assert max(abs(a.vx-30))+max(abs(a.vz+10))<1e-10
                b,l = -a.ix[-1]/end, a.iz[-1]/end
                row.update(event='driven', case='R', mean_B_N=b, mean_L_N=l,
                           brake_Ns=b*end, lift_Ns=l*end, error_B=b/ref_B-1,
                           error_L=l/ref_L-1, inside=abs(b/ref_B-1)<=.30 and abs(l/ref_L-1)<=.2)
            if row['event'] in ('exit','driven'):
                details(path,a,row,end,zones)
                budgets(path,a,row,end)
            print(row['run'], status, row['event'], *(round(row[k],6) for k in (
                'vx_error_m_s','exit_deg','mean_B_N','mean_L_N','error_B','error_L') if k in row),
                  flush=True)
    save('table',rows)
    save('zones',zones)


if __name__ == '__main__':
    main()
