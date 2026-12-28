# Distributed under the Boost Software License, Version 1.0.
"""Repeat the nominal half-ball shots and score each at its own observation."""
import filecmp
import math
from pathlib import Path
import sys
import Campaign
from Campaign import root, archive

settings = {'V2':(21.32,31.9),'A':(16.35,15.6),'B':(13.2,24.2)}


def commands(batch):
    dt = float(sys.argv[2]) if len(sys.argv)>2 else 100.
    for case in sys.argv[3:] or settings:
        u, angle = settings[case]
        yield f'S_{case}-{dt:g}', ['PETSc_Soft',root/'mesh/ball4h.mesh','skip',
              .2,dt,30000,u,0,2,6,12.5,-1,1,0,0,angle,'off','G',1,'bisect']


def score():
    import csv
    import numpy as np
    from Compare import history
    from Reduce import placement, save
    rows = []
    for path in sorted((root/'runs').glob('S_*')):
        dest = archive/'runs'/path.name
        case,dt = path.name[2:].split('-')
        u,angle = settings[case]
        row = dict(run=path.name,case=case,speed=u,angle_deg=angle,dt_us=dt,
                   status='active',event='unavailable')
        rows.append(row)
        placement(path,row)
        if not (dest/'code').exists():
            continue
        row.update(status=(dest/'code').read_text().strip(),event='failed')
        for file in path.iterdir():
            if file.is_file():
                assert filecmp.cmp(file,dest/file.name,shallow=False),file
        if not (path/'history.csv').exists():
            continue
        a = history(path)
        x0,z0=u*math.cos(math.radians(angle)),u*math.sin(math.radians(angle))
        m=a.ballmass[0]
        assert abs(a.vx[0]-x0)+abs(a.vz[0]+z0)<1.e-9
        assert abs(a.bottom[0]-.002)<1.e-10
        t=a.time*1000
        row.update(last_ms=t[-1],wall_s=a.wall[-1],min_J=min(a.jmin),
                   volume_drift=max(abs(a.volume/a.volume[0]-1)),
                   closure_Ns=m*max(np.hypot(a.vx-x0-a.ix/m,a.vz+z0+9.81*a.time-a.iz/m)))
        if row['status']!='0' or abs(t[-1]-30)>1.e-7:
            row['stop']=(path/'log').read_text().strip()[-150:]
            continue
        assert row['closure_Ns']<1.e-9
        row['event']='unresolved'
        wet=np.flatnonzero(a.wet>0)
        if not len(wet):
            continue
        groups=np.split(wet,np.flatnonzero(np.diff(wet)>1)+1)
        for i,group in enumerate(groups):
            k=group[-1]
            last=groups[i+1][0]-1 if i+1<len(groups) else len(t)-1
            if t[last]-t[k]<2-1.e-7 or a.vz[k]<=0 or max(a.bottom[k+1:last+1])<=0:
                continue
            start=t[wet[0]-1]
            load=np.zeros((len(a),3))
            with open(path/'cuts.csv') as stream:
                for cut in csv.DictReader(stream):
                    j=int(cut['step'])
                    load[j]+=[abs(float(cut['normal'])),float(cut['ix']),float(cut['iz'])]
            total=load[:k+1].cumsum(axis=0)
            cut_error=math.hypot(total[-1,1]-a.ix[k],total[-1,2]-a.iz[k])
            assert cut_error<1.e-9
            row.update(event='exit',et=a.vx[k]/x0,en=a.vz[k]/z0,
                       exit_m_s=math.hypot(a.vx[k],a.vz[k]),
                       exit_deg=math.degrees(math.atan2(a.vz[k],a.vx[k])),
                       duration_ms=t[k]-start,later_touches=len(groups)-i-1,
                       t99_ms=t[np.searchsorted(total[:,0],.99*total[-1,0])]-start,
                       cut_closure_Ns=cut_error)
            if case=='V2':
                tau=4/(z0+math.sqrt(z0*z0+.004*9.81))
                grid=tau+np.linspace(16,28,25)
                assert t[-1]>=grid[-1]
                vx,vz=[np.polyfit(grid,np.interp(grid,t,q*1000),1)[0] for q in (a.x,a.z)]
                row.update(fit_vx=vx,fit_vz=vz,fit_et=vx/x0,fit_en=vz/z0,
                           fit_m_s=math.hypot(vx,vz),fit_deg=math.degrees(math.atan2(vz,vx)))
            break
    for r in rows:
        print(r)
    save('soft',rows)


if __name__=='__main__':
    if sys.argv[1]=='soft':
        Campaign.commands=commands
        Campaign.main()
    else:
        score()
