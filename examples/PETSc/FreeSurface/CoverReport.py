"""Recompute the signed ledger and V2 projection from accepted steps only."""
import csv, filecmp, json, math, sys
from pathlib import Path
import numpy as np

def table(d, name):
    return np.atleast_1d(np.genfromtxt(d/(name+'.csv'), delimiter=',', names=True)).view(np.recarray)

def compare(a, b):
    def fields(d):
        with (d/'history.csv').open() as f:
            return [r[:31]+r[32:] for r in csv.reader(f)]
    left, right = fields(a), fields(b)
    unequal = [(i,j,x,y) for i,(l,r) in enumerate(zip(left,right))
               for j,(x,y) in enumerate(zip(l,r)) if x!=y]
    names = ['cuts.csv','faces.csv','peak.csv','projection.csv','transfer.csv','skin.dat']
    names += [p.name for p in a.glob('step-*.mesh')]
    diff = [p for p in names if not (b/p).exists() or not filecmp.cmp(a/p,b/p,shallow=False)]
    print('compare',a.name,b.name,len(left),len(right),'first',unequal[:1],'files',len(names),'diff',diff[:5])
    return int(len(left)==len(right) and not unequal and not diff)

def angle(v):
    return math.degrees(math.atan2(v[1],v[0]))

def norm(v):
    return math.hypot(*v)

def band(v):
    return 10.72 <= norm(v) <= 11.04 and 36.61 <= angle(v) <= 37.61

def measure(d):
    info = json.loads((d/'spec.json').read_text())
    for k in ('pid','cpus','command'):
        info.pop(k)
    info.update(batch=d.parent.name, status='stopped')
    if (d/'exit').read_text().strip() != '0':
        print(d, 'stopped', (d/'log').read_text()[-250:])
        return info
    h = table(d,'history')
    assert abs(h.time[-1]-.03)<1e-10
    m = h.ballmass
    assert abs(h.bottom[0]-.002)<1e-10
    tau = .004/(-h.vz[0]+math.sqrt(h.vz[0]**2+.004*9.81))
    t = h.time - tau
    cut = table(d,'cuts')
    def total(a):
        return np.bincount(cut.step.astype(int), weights=a, minlength=len(h))
    scalar = total(abs(cut.normal))
    p99 = np.searchsorted(np.cumsum(scalar), .99*scalar.sum())
    k = np.flatnonzero(scalar>0)[-1]+1
    final = np.array([h.ix,h.iz])
    normal = np.array([total(-cut.normal*a) for a in (cut.nx,cut.nz)])
    drag = np.zeros_like(normal)
    if (d/'traction.csv').exists():
        tr = table(d,'traction')
        drag[:,1:] = [tr.ix,tr.iz]
        info.update(dragB=-tr.ix.sum()/m[0],dragZ=tr.iz.sum()/m[0],
                    dragShare=tr.applied.sum()/tr.requested.sum(),splitNs=max(abs(tr.balance)))
    # The supported reserve has zero momentum. Only previously attached water falls.
    weight = 9.81*np.r_[0,np.cumsum(m[:-1]*np.diff(h.time))]
    change = np.array([m*h.vx-m[0]*h.vx[0],m*h.vz-m[0]*h.vz[0]+weight])
    mx = lambda a: np.max(np.abs(a))
    ledger = mx(np.cumsum(normal+drag,axis=1)-final)
    body = mx(change-final)
    system = max(mx(h.px),mx(h.pz))
    x,z = h.x,h.z
    if (d/'cover.csv').exists():
        c = table(d,'cover')
        assert len(c)==len(h)
        info.update(added_g=c.addedKg[-1]*2000,energy_J=2*max(c.energyJ),
                    capture_J=2*c.captureJ[-1])
        if info['mechanism']=='pickup':
            assert mx(m+c.reserveKg-m[0]-c.reserveKg[0])<1e-12
            assert np.all(np.diff(m)>=-1.e-14)
            dm=c.addedKg[-1]
            info.update(wet_cm2=2e4*dm/info['value'],
                        capacity_used=dm/c.reserveKg[0],
                        halfPickup_ms=1e3*t[np.searchsorted(c.addedKg,.5*dm)],
                        lastPickup_ms=1e3*t[np.flatnonzero(np.diff(m)>0)[-1]+1])
            x,z = c.coreX,c.coreZ
    neg = cut.normal<0
    if np.any(neg):
        assert info['mechanism']=='bridge' and np.all(cut.nx[neg]<0)
        su=table(d,'suction')
        assert np.all(su.step==h.step[1:])
        tensile = total(-cut.normal*neg)[1:]
        limit = 99000*su.tensile*np.diff(h.time)
        assert np.max(tensile-limit)<1.e-12
        assert mx(total(cut.ix*neg)[1:]-su.ix)<1.e-12
        assert mx(total(cut.iz*neg)[1:]-su.iz)<1.e-12
        assert max(cut.exactOld[neg])*1000<=info['value']+1e-9
        info.update(pullB=-cut.ix[neg].sum()/m[0],pullZ=cut.iz[neg].sum()/m[0],
                    maxBridge_mm=1000*max(cut.exactOld[neg]),
                    tensile_mm2_ms=2e9*np.dot(su.tensile,np.diff(h.time)),
                    overlap=su.mixed.sum()/su.tensile.sum(),
                    pullFraction=tensile.sum()/limit.sum())
    info.update(halfNs=system,bodyNs=body,assemblyNs=ledger,kg0=2*m[0],
                bulkB=-h.ix[-1]/m[0],bulkZ=h.iz[-1]/m[0],
                last_ms=1000*t[k-1],t99_ms=1000*t[p99],wall_s=h.wall[-1],
                retries=len((d/'bisect.csv').read_text().splitlines()) if (d/'bisect.csv').exists() else 0,
                maxGap_um=h.penetration.max()*1e6)
    if (d/'placement.csv').exists():
        q=np.atleast_2d(np.loadtxt(d/'placement.csv',delimiter=','))
        if len(q)>1:
            delta=q[-1,:3]-q[0,:3]
            info.update(cores=delta[1]/delta[0],steps_s=delta[2]/delta[0],cpuMiss=max(q[:,5]),
                        localPages=max(q[:,6]),remotePages=max(q[:,7]))
    if info['retries']:
        steps=np.atleast_2d(np.loadtxt(d/'bisect.csv',delimiter=','))
        info.update(retrySteps=len(np.unique(steps[:,0])),minCap_us=12.5*steps[:,2].min()/1024)
    info['status']='loaded'
    if k>=len(t) or h.vz[k]<=0 or h.bottom[-1]<=0:
        return info
    dry = [h.vx[k],h.vz[k]]
    info.update(dryU=norm(dry),dryAngle=angle(dry))
    info['status']='ok' if max(body,system,ledger)<1e-7 else 'balance'
    if info['shot'] in ['A','B']:
        return info
    times=np.arange(16.,28.01,.5)*.001
    def fit(grid, axes):
        return np.polyfit(grid,np.column_stack([np.interp(grid,t,a) for a in axes]),1)[0]
    v=fit(times,(x,z))
    post=times[times>=t[k]]
    u=fit(post,(x,z)) if len(post)>=2 else [np.nan,np.nan]
    b=h.vx[0]-v[0]
    lift=v[1]-h.vz[0]+9.81*(.022+tau)
    info.update(vx=v[0],vz=v[1],B=b,Z=lift,U=norm(v),angle=angle(v),
                dB_film=b-9.50,dZ_film=lift-17.94,dU_film=norm(v)-10.749,
                dAngle_film=angle(v)-36.89,err=norm(v-[8.597,6.453]),
                dryPoints=len(post),postU=norm(u),postAngle=angle(u),
                match=int(info['status']=='ok' and band(v) and band(u)))
    if info['mechanism']=='pickup':
        w=fit(times,(h.x,h.z))
        info.update(carriedU=norm(w),carriedAngle=angle(w))
    return info

rows=[]
for batch in sys.argv[1:]:
    root=Path(batch)
    off=root/'off'
    cases=sorted(p.parent for p in root.glob('*/exit'))
    control=measure(off) if off.exists() else None
    for d in cases:
        r=measure(d) if d!=off else control
        if d.name.startswith('zero-') or d.name=='reference':
            if r['status']=='ok':
                r['identical']=compare(off,d)
        if 'U' in r and control is not None and 'U' in control:
            for k in ('B','Z','U','angle'):
                r['delta_'+k]=r[k]-control[k]
            r['gain']=control['err']-r['err']
            r['promote']=int(r['status']=='ok' and r['shot']=='V2' and
                (r['gain']>=.30 or r['delta_angle']>=1 or r['match']))
            print(batch,d.name,*(f'{r[k]:.5g}' for k in ('B','Z','U','angle','err','halfNs')),r['promote'])
        rows.append(r)
fields='batch id binary shot n h dt_us mechanism value speed_in angle_in status B Z U angle delta_B delta_Z delta_U delta_angle dB_film dZ_film dU_film dAngle_film err gain match promote'.split()
fields+=sorted(set().union(*(set(r) for r in rows))-set(fields))
with open('c1-table.csv','w') as f:
    out=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
    out.writeheader()
    for r in rows:
        out.writerow({k:f'{v:.10g}' if isinstance(v,float) else v for k,v in r.items()})
print('promote',sorted(set(r['mechanism'] for r in rows if r.get('promote') and r['n']==4)))
print('matches',[(r['batch'],r['id']) for r in rows if r.get('match')])
for batch in sys.argv[1:]:
    group=[r for r in rows if r['batch']==batch and r['status']=='ok']
    if not group:
        continue
    print(batch,'complete',len(group))
    for k in ('assemblyNs','bodyNs','halfNs','cpuMiss','remotePages','cores','steps_s','wall_s',
              'maxGap_um','retries','dryPoints'):
        values=[r[k] for r in group if k in r]
        if values:
            print(k,min(values),max(values))
