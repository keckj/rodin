# Distributed under the Boost Software License, Version 1.0.
"""Assemble the E1 evidence with comparable endpoints and explicit exclusions."""
from collections import Counter
import csv
from pathlib import Path
from statistics import median
import sys
from Reduce import save
from Compare import measured


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def numerical(r):
    if r['event']!='exit' or r['case'] not in ('W2','W4'):
        return False
    if r['run'].split('-')[1] in ('bound','sealed','capillary','inviscid'):
        return False
    return True


def envelope(case,scope,rows):
    best=min(rows,key=lambda r:float(r['exit_vx_m_s']))
    worst=max(rows,key=lambda r:float(r['exit_vx_m_s']))
    lo,hi=(float(r['exit_vx_m_s']) for r in (best,worst))
    target=measured(int(case[1]))['measured_vx_out_m_s']
    print(case,scope,len(rows),best['run'],worst['run'],
          *(round(x,5) for x in (target,lo,hi,lo-target,hi-target,hi-lo)))
    return dict(case=case,scope=scope,exits=len(rows),lowest=best['run'],highest=worst['run'],
                target_vx_m_s=target,low_vx_m_s=lo,high_vx_m_s=hi,
                min_excess_m_s=lo-target,max_excess_m_s=hi-target,span_m_s=hi-lo)


def main():
    first=read('out/e1-table.csv')
    extra=read('out/e1-accuracy.csv')
    soft=read('out/e1-soft.csv') if Path('out/e1-soft.csv').exists() else []
    supplement=read('d1-table.csv')
    side=[r for r in supplement if r['case'] in ('W2','W4') and
          r['run'] in (r['case']+'-m0-t0-s0-f0-b4.5-l240-layers',r['case']+'-m0-t0-s0-f0-b3-l240-walls')]
    assert len(side)==4 and all(r['event']=='exit' for r in side)
    wall=[]
    for r in side:
        wall.append({**{k:r[k] for k in ('run','case','exit_vx_m_s','vx_error_m_s','event',
                    'wall_R','spin_ratio','shear_cap','exit_deg','brake_Ns','lift_Ns','domain','dt_us',
                    'h_R','hz_R','depth_R','exit_time_s')},'source':'D1 controls','status':r['process_status']})
    all_steel=first+wall+extra
    save('all',all_steel+[{**r,'source':'soft'} for r in soft])
    limits=[]
    for c in ('W2','W4'):
        grid=[r for r in first if r['case']==c and r['source']=='D1']
        layers=grid+[r for r in first if r['case']==c and r['event']=='exit'
                     and r['run'].split('-')[1] in ('repair','thin','deep','isotropic')]
        wide=layers+[r for r in wall if r['case']==c]
        full=[r for r in all_steel if numerical(r) and r['case']==c]
        for tag,group in [('D1',grid),('layers and repair',layers),('including walls',wide),
                          ('all numerical',full)]:
            limits.append(envelope(c,tag,group))
    save('uncertainty',limits)
    angular=[r for r in extra if r['run'].startswith('N_C-')]
    for group in ('scan','iso','short','coarse'):
        data=sorted((r for r in angular if r['run'].split('-')[1]==group and r['input_deg']),
                    key=lambda r:float(r['input_deg']))
        print(group,[(float(r['input_deg']),r['event']) for r in data])
        lo=max((float(r['input_deg']) for r in data if r['event']=='exit'),default=None)
        hi=min((float(r['input_deg']) for r in data if r['event']=='immersion'),default=None)
        if lo and hi:
            print('bracket',group,lo,hi,'degrees above reference',lo-18/7.78**.5,hi-18/7.78**.5)
    save('angles',angular)
    steel=[r for r in extra if '-frozen-base-' in r['run']]
    save('frozen',steel)
    for r in steel:
        print(r['run'],r['event'],*[r.get(k,'') for k in ('exit_m_s','exit_deg','vx_error_m_s',
            'brake_Ns','lift_Ns','exit_time_s','depth_R','min_quality','last_time_s')])
    for r in first:
        if 'm1-t1' in r['run']:
            print(r['case'],'drag scales',*(r.get(k) for k in ('air_Re','air_unit_cd_mNs',
                 'air_needed_cd','spin_unit_ITTC_loaded_mNs','shear_cap_mNs')))
    results=[r for r in first+extra if r['source']=='E1']+soft
    for label,group in [('all',results),('extension',extra),('soft',soft)]:
        print(label,len(group),Counter(r['status'] for r in group),Counter(r['event'] for r in group))
    for k in ('samples','pages','remote','cpu_miss'):
        print(k,sum(int(r.get(k,0) or 0) for r in results))
    print('domains',Counter(r.get('node','') for r in results))
    for k in ('load','throughput','closure_Ns','cut_closure_Ns','volume_residual_m3'):
        x=[abs(float(r[k])) for r in results if r.get(k)]
        if x:
            print(k,min(x),median(x),max(x))
    if '--final' in sys.argv:
        assert len(steel)==7 and {r['case'] for r in soft}=={'V2','A','B'}
        assert not any(r['status']=='active' for r in results)
        assert {r['run'] for r in results}=={p.name for p in Path('runs').iterdir() if p.is_dir()}
        print('All run directories accounted for')


if __name__=='__main__':
    main()
