# Distributed under the Boost Software License, Version 1.0.
"""Assemble the E1 evidence with comparable endpoints and explicit exclusions."""
from collections import Counter
import csv
from pathlib import Path
from statistics import median
import sys
from Reduce import save
from Compare import measured, mass


def trials(extra, final):
    results={r['run']:r for r in extra}
    out=[]
    for i in (2,4):
        for family,grid in [('trial','00'),('middle','00'),('trial','10')]:
            key=f'N_W{i}-{family}-'
            control=results.get(key+'base-'+grid)
            for label in ('base','smooth','interface','focus','combined'):
                r=results.get(key+label+'-'+grid)
                if not r:
                    continue
                v={k:r[k] for k in ('run','event','h_R','last_time_s','exit_vx_m_s',
                    'exit_deg','brake_Ns','lift_Ns','depth_R','mixing_sum','volume_residual_m3',
                    'cut_closure_Ns','max_nodal_mass_defect','min_quality')}
                if control and r['event']==control['event']=='exit':
                    for field,name,scale in [('brake_Ns','gain_m_s',1/mass),
                                             ('lift_Ns','delta_L_mNs',1000),
                                             ('mixing_sum','delta_mixing_J',1),
                                             ('front_above_water_B_mNs','delta_upper_front_mNs',1)]:
                        v[name]=(float(r[field])-float(control[field]))*scale
                    assert abs(v['gain_m_s']+float(r['exit_vx_m_s'])-float(control['exit_vx_m_s']))<1e-9
                    print(r['run'], *(round(v[k],5) for k in
                          ('gain_m_s','delta_L_mNs','delta_mixing_J','delta_upper_front_mNs')))
                out.append(v)
    if final:
        assert len(out)==30
    save('trials',out)
    for label in ('base','smooth','interface','focus','combined'):
        completed=[r for r in extra if r['treatment']==label and r['event'] in ('exit','driven')
                   and ('-trial-' in r['run'] or '-middle-' in r['run'] or
                        r['run'].startswith('N_R-'+label+'-'))]
        if completed:
            print('Conservation', label,len(completed),*[max(abs(float(r[k])) for r in completed)
                  for k in ('volume_residual_m3','max_nodal_mass_defect','cut_closure_Ns')])


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def prescribed(extra):
    rows={r['run']:r for r in extra}
    for mode in ('floor','isotropic'):
        def result(h,n):
            r=rows[f'N_R-{mode}-{h}-{n}-b2.25']
            assert r['event']=='driven'
            return [float(r['error_B']),float(r['error_L'])]
        err=result(.0375,160)
        grid=[abs(x-y) for x,y in zip(err,result(.05,160))]
        time=[abs(x-y) for x,y in zip(err,result(.0375,80))]
        ok=all(abs(e)<=limit and max(g,t)<limit/2
               for e,g,t,limit in zip(err,grid,time,(.30,.20)))
        print('Prescribed',mode,'errors',err,'pitch',grid,'step',time,'passed',ok)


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
    trials(extra, '--final' in sys.argv)
    angular=[r for r in extra if r['run'].startswith('N_C-')]
    for group in ('scan','iso','short','coarse','fine'):
        data=sorted((r for r in angular if r['run'].split('-')[1]==group and r['input_deg']),
                    key=lambda r:float(r['input_deg']))
        print(group,[(float(r['input_deg']),r['event']) for r in data])
        lo=max((float(r['input_deg']) for r in data if r['event']=='exit'),default=None)
        hi=min((float(r['input_deg']) for r in data if r['event']=='immersion'),default=None)
        if lo and hi:
            assert lo < hi
            print('bracket',group,lo,hi,'degrees above reference',lo-18/7.78**.5,hi-18/7.78**.5)
        if '--final' in sys.argv and group in ('iso','short','coarse'):
            assert lo and hi and hi-lo<=.16
    save('angles',angular)
    for group in ('tall3','tall4.5'):
        valid=[r for r in angular if r['run'].split('-')[1]==group
               and r['event'] in ('exit','depth limit') and r['taper_within_radius']=='False']
        returns=[float(r['input_deg']) for r in valid if r['event']=='exit']
        descents=[float(r['input_deg']) for r in valid if r['event']=='depth limit']
        print('Deep comparison',group,'returns',sorted(returns),'descents',sorted(descents))
        if returns and descents:
            if max(returns)<min(descents):
                print('Depth bracket',group,max(returns),min(descents))
            else:
                print('Nonmonotone depth outcomes',group)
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
        assert len({r['run'] for r in results})==len(results)
        assert {r['run'] for r in results}=={p.name for p in Path('runs').iterdir() if p.is_dir()}
        assert all(r['event'] in ('immersion','exit') for r in steel+soft)
        for r in first+extra:
            if r['event'] in ('immersion','exit','replay','driven','depth limit'):
                assert abs(float(r['volume_residual_m3']))<1e-12,r['run']
                assert float(r['cut_closure_Ns'])<1e-10,r['run']
        prescribed(extra)
        print('Taper at or inside R',*[r['run'] for r in first+extra
              if r.get('min_trailing_clearance_R') and float(r['min_trailing_clearance_R'])<=1
              and r['event'] in ('immersion','exit','depth limit')])
        for group in ('W2','W4'):
            data=[r for r in first+extra if r.get('case')==group and numerical(r)]
            print('Closest taper',group,min(float(r['min_trailing_clearance_R']) for r in data))
        print('Failure messages',Counter(r.get('stop','').split(' at ')[0][:20]
              for r in results if r['event'] in ('input failure','censored')))
        print('Matching prefixes', sum(bool(r['prefix']) for r in extra),
              max(float(r['prefix_max_diff']) for r in extra if r['prefix']))
        print('All run directories accounted for')


if __name__=='__main__':
    main()
