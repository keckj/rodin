# Distributed under the Boost Software License, Version 1.0.
"""Check supplementary runs at actual crossings and full immersion."""
from pathlib import Path
import math
import re
import sys
import filecmp
import csv
import numpy as np
from Compare import history, measured, water, mass, g, R
from Campaign import root, archive
from Reduce import placement, details, budgets, save


def continuation(path, a, row):
    """Keep terminal clearance and return separate from first full immersion."""
    earlier = {
        'past':'iso', 'pastcoarse':'coarse', 'pastshort':'short',
        'through':'frozen', 'continued':'iso',
        'layered':'fallback' if row['treatment']=='carry' else 'deep'
    }
    tag = path.name.split('-')[1]
    original = path.with_name(path.name.replace('-'+tag+'-', '-'+earlier.get(tag, tag)+'-'))
    if original != path and (original/'history.csv').exists():
        b = history(original)
        k = min(len(a),len(b))
        delta = max(max(abs(a[key][:k]-b[key][:k])) for key in ('time','x','z','vx','vz','ix','iz'))
        assert delta < 1.e-10, (path,original,delta)
        row.update(prefix=original.name,prefix_steps=k-1,prefix_max_diff=delta)
    submerged = np.flatnonzero(a.z<=-R)
    if len(submerged):
        j = submerged[0]
        row['full_depth_s'] = a.time[j]
        up = np.flatnonzero(a.vz[j:]>0)
        if len(up):
            row['turn_after_full_s'] = a.time[j+up[0]]
    row['floor_clearance_R'] = min(a.z)/R+row['floor_R']-1
    if row['stop']=='limit':
        row['limit_reason'] = ('depth' if row['depth_R']>=max(4.5,row['wall_R'])-1-1.e-12 else
                               'travel' if row['last_x_R']+1>=row['reach_R'] else 'time')


def steel(path, status, row, zones):
    cmd = (path/'command').read_text().split()
    args = cmd[cmd.index('-c')+3:]
    a = history(path)
    name = path.name[2:]
    row.update(input_m_s=float(args[0]),input_deg=float(args[1]),
               mode=args[11],treatment=args[12],program=Path(cmd[cmd.index('-c')+2]).name,
               stop=re.sub(r'\x1b\[[0-9;]*m', '', (path/'log').read_text()).strip().split('\n')[-1][-200:],
               wall_s=a.wall[-1],last_time_s=a.time[-1],last_vz_m_s=a.vz[-1],
               last_z_R=a.z[-1]/R, h_R=float(args[2]),hz_R=float(args[3]),dt_us=float(args[7]),
               max_nodal_mass_defect=max(a.defect),min_quality=min(a.qmin),
               wall_R=float(args[6]),floor_R=(float(args[6]) if args[11] in ('driven','layers')
                                              else max(4.5,float(args[6]))))
    if args[11] in ('tall','drivenTall'):
        row['floor_R'] *= 2
    end = a.time[-1]
    if name.startswith('R-'):
        row.update(domain='driven', case='R',velocity_error_m_s=max(a.velocity_error_m_s))
        if status not in ('0','recovered'):
            return
        assert abs(end-10.5e-6)<1.e-14 and max(a.velocity_error_m_s)<1.e-12
        b,l = -a.ix[-1]/end, a.iz[-1]/end
        row.update(event='driven',mean_B_N=b,mean_L_N=l,brake_Ns=b*end,lift_Ns=l*end,
                   error_B=b/.10584-1,error_L=l/1.47-1,
                   inside=abs(b/.10584-1)<=.3 and abs(l/1.47-1)<=.2,
                   volume_residual_m3=a.volume[-1]-a.volume[0])
    else:
        row.update(domain='layers',case='angle')
        if name.startswith('W'):
            row.update(measured(int(name[1])))
            assert abs(float(args[0])-row['input_m_s'])<1.e-12
        water(row,a,args,path)
        if 'min_trailing_clearance_R' in row:
            row['taper_within_radius']=row['min_trailing_clearance_R']<=1
        if row['mode'] in ('through','tall'):
            continuation(path,a,row)
        if row['event']=='exit':
            end=row['exit_time_s']
        elif status in ('0','recovered') and row['stop']=='immersed':
            k=np.flatnonzero(a.time<=end-.0001+1.e-13)[-1]
            assert min(-a.z[k:])>=R-1.e-12 and max(a.vz[k:])<0
            assert min(a.z)/R+max(4.5,float(args[6]))>2
            row.update(event='immersion',brake_Ns=-a.ix[-1],lift_Ns=a.iz[-1],
                       floor_clearance_R=min(a.z)/R+max(4.5,float(args[6]))-1)
        elif status in ('0','recovered') and row.get('limit_reason')=='depth':
            assert a.vz[-1]<0 and a.z[-1]/R<=2-max(4.5,row['wall_R'])+1e-12
            row.update(event='depth limit',brake_Ns=-a.ix[-1],lift_Ns=a.iz[-1])
        else:
            row['event']='censored'
            return
        ix,iz=np.interp(end,a.time,a.ix),np.interp(end,a.time,a.iz)
        assert math.hypot(mass*(np.interp(end,a.time,a.vx)-a.vx[0])-ix,
                          mass*(np.interp(end,a.time,a.vz)-a.vz[0]+g*end)-iz)<1.e-10
    details(path,a,row,end,zones)
    budgets(path,a,row,end)


def main():
    rows,zones=[],[]
    for path in sorted((root/'runs').glob('N_*')):
        dest=archive/'runs'/path.name
        status=(dest/'code').read_text().strip() if (dest/'code').exists() else 'active'
        row=dict(source='E1',run=path.name,status=status,event='unavailable')
        rows.append(row)
        placement(path,row)
        if status=='active':
            continue
        if (path/'history.csv').exists():
            row['event']='censored'
            steel(path,status,row,zones)
        else:
            cmd = (path/'command').read_text().split()
            row.update(event='input failure',stop=(path/'log').read_text().strip(),
                       program=Path(cmd[cmd.index('-c')+2]).name,
                       arguments=' '.join(cmd[cmd.index('-c')+3:]))
            print(row['run'],row['event'],row['stop'])
        if row['event']=='driven':
            print(row['run'],*(round(row[k],6) for k in ('mean_B_N','mean_L_N','error_B','error_L',
                 'mixing_sum','volume_residual_m3')),flush=True)
        elif row['event']=='exit':
            print(row['run'],row['event'],*(round(row[k],5) for k in ('exit_m_s','exit_deg','exit_time_s',
                  'exit_vx_m_s','depth_R','mixing_sum')),flush=True)
        elif 'last_time_s' in row:
            print(row['run'],row['stop'][:60],row['last_time_s'],row['last_z_R'],row['last_vz_m_s'],flush=True)
        if '--verify' in sys.argv:
            for file in path.iterdir():
                if file.is_file():
                    assert filecmp.cmp(file,dest/file.name,shallow=False),file
    save('accuracy',rows)
    save('continued',[r for r in rows if r.get('mode') in ('through','tall')])
    if zones:
        save('accuracy-zones',zones)
    print('Total',len(rows),'pending',sum(r['status']=='active' for r in rows))
    for k in ('max_nodal_mass_defect','closure_Ns','volume_residual_m3','cut_closure_Ns','max_penetration_m'):
        print(k,max((abs(r[k]) for r in rows if k in r),default=0))
    if '--verify' in sys.argv:
        assert all(r['status']!='active' for r in rows)
        print('Archive check passed')


if __name__=='__main__':
    main()
