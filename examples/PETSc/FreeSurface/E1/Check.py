# Distributed under the Boost Software License, Version 1.0.
"""Match controls, resolve the two path effects and verify the E1 archive."""
import csv
import filecmp
import itertools
from collections import Counter
from pathlib import Path
from statistics import median
import sys
import Campaign
from Compare import mass
from Reduce import save
import Series


def read(key):
    with open(f'out/e1-{key}.csv') as stream:
        return list(csv.DictReader(stream))


def original(i, grid='00'):
    return f'W{i}-m{grid[0]}-t{grid[1]}-s0-f0-b3-l240-layers'


def compare(i, variant, control, rows, category):
    p, q = rows[variant], rows[control]
    if p['event'] not in ('exit', 'replay') or q['event'] not in ('exit', 'replay'):
        return
    record = dict(case=f'W{i}', comparison=category, variant=variant, control=control)
    for k, unit, scale in [('brake_Ns','B_mNs',1000), ('lift_Ns','L_mNs',1000),
                           ('front_above_water_B_mNs','upper_front_B_mNs',1),
                           ('exit_time_s','duration_ms',1000), ('depth_R','depth_R',1),
                           ('mean_loaded_mm2','area_mm2',1), ('max_height_mm','height_mm',1),
                           ('min_quality','min_quality',1), ('exit_deg','angle_deg',1)]:
        if p[k] and q[k]:
            record['delta_'+unit] = scale*(float(p[k])-float(q[k]))
    record['delta_B_per_mass_m_s'] = record['delta_B_mNs']/(1000*mass)
    for key in ('vx_error_m_s','angle_error_deg','path_error_m'):
        if p[key]:
            record[key] = p[key]
    print(variant, control, *(round(record[k],6) for k in
                             ('delta_B_mNs','delta_L_mNs','delta_B_per_mass_m_s')))
    return record


def pairs(rows):
    out = []
    for i in (2,4):
        def pair(a, b, label):
            if a in rows and b in rows:
                result = compare(i,a,b,rows,label)
                if result:
                    out.append(result)
        for tag in ('base','stock'):
            pair(f'W{i}-{tag}-00', original(i), 'reproduce')
        for grid in ('00','01','10'):
            pair(f'W{i}-repair-{grid}', original(i,grid), 'free')
        for grid in ('00','01','10','11'):
            pair(f'W{i}-isotropic-{grid}',original(i,grid),'isotropic')
        if i==4:
            pair('W4-thin-01', original(4,'01'), 'layer')
        for p, label in [('P','base'), ('T','repair')]:
            pair(f'{p}{i}-{label}-00', f'W{i}-{label}-00', 'replay error')
            pair(f'{p}{i}-repair-00', f'{p}{i}-base-00', f'fixed {label} path')
            pair(f'T{i}-{label}-00', f'P{i}-{label}-00', f'path change at {label}')
    if out:
        save('pairs',out)


def scalar_summary(results):
    for key in ('samples','cpu_miss','pages','remote'):
        print(key,sum(int(r[key] or 0) for r in results))
    print('No sample',*[r['run'] for r in results if not r['samples']])
    for key in ('load','throughput','path_error_m','cut_closure_Ns','closure_Ns',
                'volume_residual_m3','min_trailing_clearance_R','min_quality'):
        values = [float(r[key]) for r in results if r[key]]
        if values:
            print(key,'min/median/max',min(values),median(values),max(values))
    print('Archival status',Counter(r['status'] for r in results))
    print('Outcomes',Counter(r['event'] for r in results))
    print('Domains',Counter(r['node'] for r in results))
    for k in ('W2','W3','W4'):
        d = next(r for r in data if r['run']==original(int(k[1]),'11'))
        print(k,'fine',*(round(float(d[key]),7) for key in
            ('volume_drift','loss_J','net_J','mixing_sum','near_sum','total_sum',
             'afterTransfer_J','min_quality','min_trailing_clearance_R')))
    for r in results:
        if r['event']=='censored':
            print('Stopped',r['run'],r['last_time_s'],r['stop'])


def verify(rows, results):
    batches = ['reference','controls','opening','follow','replay','cross','resolution','isotropic','confirm']
    expected = {name for batch in batches for name,args in Series.commands(batch)}
    expected.update(Series.driven('pressure', h, n)[0]
                    for h,n in itertools.product((.05,.0375),(20,40)))
    assert expected=={r['run'] for r in results}
    assert set(rows)-expected=={original(i,g) for i in (2,3,4) for g in ('00','01','10','11')}
    assert len(rows)==len(data)
    for i in (2,4):
        free = rows[original(i)]
        for label in ('base','stock'):
            test = rows[f'W{i}-{label}-00']
            for key in ('exit_vx_m_s','exit_vz_m_s','depth_R','brake_Ns','lift_Ns'):
                assert abs(float(free[key])-float(test[key]))<1.e-10
    for r in results:
        name = r['run']
        assert r['status'] in ('0','recovered','1'), name
        assert r['event'] in ('exit','driven','replay') or r['status']=='1', name
        if r['event'] in ('exit','driven','replay'):
            assert float(r['cut_closure_Ns'])<1.e-10
        local = Path('runs')/name
        dest = Campaign.archive/'runs'/name
        for file in local.iterdir():
            if file.is_file():
                assert filecmp.cmp(file,dest/file.name,shallow=False), file
    print(len(results),'E1 run directories checked byte for byte')
    print('Reproduction and impulse checks passed')


if __name__ == '__main__':
    data = read('table')
    rows = {r['run']:r for r in data}
    results = [r for r in data if r['source']=='E1']
    pairs(rows)
    scalar_summary(results)
    if '--final' in sys.argv:
        verify(rows,results)
