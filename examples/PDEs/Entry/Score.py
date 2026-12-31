# Distributed under the Boost Software License, Version 1.0.
"""Assess completed runs against the frozen comparisons in z1-plan.md."""
import csv
import numpy as np
from Reduce import root, write, features

references = {
    'theory': [.9339538, .8748300, .5530061, .2871210, .1175898, .5533001],
    '6': [.8467968, .8013230, .4779515, .3156154, .2696384, .5422650],
    '4': [.8694490, .8059064, .4708945, .2717857, .1954473, .5226966]
}


clock = []


def verify():
    for name, ref in references.items():
        theory = name == 'theory'
        path = 'shiffman_corrected_dmdx.csv' if theory else f'V{name}_rigid_R2223.csv'
        x,y = np.loadtxt('r1-ref/'+path, delimiter=',', skiprows=1,usecols=(0,1)).T
        if not theory:
            speed = float(name)
            x *= speed/.02223
            y *= .578*9.81*2/(1000*np.pi*(.02223*speed)**2)
        assert np.all(np.diff(x)>0) and x[0]<=0 and x[-1]>=1
        def avg(a,b):
            t = np.r_[a,x[(a<x)&(x<b)],b]
            z = np.interp(t,x,y)
            return np.dot(z[1:]+z[:-1], np.diff(t))/(2*(b-a))
        measured = [avg(i/5,(i+1)/5) for i in range(5)] + [avg(0,1)]
        print(name, ' '.join(f'{v:.8f}' for v in measured))
        assert np.max(abs(np.array(ref)-measured)) < 5.1e-8
        if not theory:
            # Positive shift samples the record later. Never extend the data.
            for sample,ratio in ((-1,1.),(0,1.),(1,1.),(0,.975),(0,1.025)):
                shift = sample * (x[1]-x[0])
                def response(i):
                    a,b = i/(5*ratio)+shift, (i+1)/(5*ratio)+shift
                    if a<x[0] or b>x[-1]:
                        return None
                    return avg(a,b)/ratio**2
                clock.append(dict(speed=speed,shiftUs=sample*50,assumedSpeed=speed*ratio,
                                  **{f'L{i+1}':response(i) for i in range(5)}))
        if name == '4':
            print('4 late',avg(.5,1))
            assert abs(avg(.5,1)-.26706757)<1.e-8
            ref.extend([1.05,.26706757])


verify()
write("z1-clock.csv",clock)
rows = {r['id']:r for r in csv.DictReader((root/'z1-table.csv').open())}
scores = []
controls = []
for case,law in ((case,law) for case in ('600','601','610','611','410','411')
                 for law in ('released','attached','wetted')):
    def get(stage='fine', n=640, steps=8000, radial=640, box=6, mode='water', growth=.1):
        if law == "attached":
            if stage == "radius":
                stage = "signedwide" if box>6 else "attached"
            elif stage == "fine":
                stage = "signedfine" if radial==n==640 else "signedaxes"
            elif stage == "controls":
                stage = "signedgrade"
            mode = "attached"
        if law == "wetted":
            if stage == "fine":
                stage = "wetfine"
            elif stage == "radius" and box==6:
                stage = "wetsurface"
            else:
                stage = "wetwide"
            mode = "wetted"
        key = f'{stage}-{case}-{n}-{steps}-{box}-{mode}-{radial}-{growth}'
        return rows.get(key, {})
    def complete(r):
        return r.get('accepted')=='1' and float(r['end'])>=1-1.e-11
    def vals(row):
        return np.array([float(row[k]) for k in features])
    def base(n,steps=4000):
        return get('radius',n,steps,n)
    coarse = base(320)
    if not complete(coarse):
        continue
    for mode in (('air','vent','jet','grading','angular','normal','release','stress','outer12','outer8','growth025') if law=='released' else ('outer12','outer8','grading')):
        alt = get('controls',160 if mode=='angular' else 320,4000,160 if mode=='normal' else 320,
                  mode=mode if mode in ('air','vent','jet') else 'water',
                  growth=.05 if mode=='grading' else .1)
        if mode in ('release','stress'):
            alt=get('model',320,4000,320,mode=mode)
        if mode=='jet':
            alt=get('repair',320,4000,320,mode=mode)
        if mode=='growth025':
            alt=get('grading',320,4000,320,growth=.025)
        if mode=='outer8':
            alt=get('radius',320,4000,320,box=8)
        if mode=='outer12':
            alt=get('wider' if law=='released' else 'signedwide',320,4000,320,box=12)
        if complete(alt):
            diff = vals(alt)-vals(coarse)
            controls.append(dict(case=case,law=law,control=mode, **dict(zip(features,diff)),
                                 lost=float(alt['removed']),cutEnergy=float(alt['cutEnergy']),
                                 airImpulse=float(alt['air'])))
    for tag in ('minmod','tall','wetdry'):
        if (tag=='minmod' and law=='released') or (tag!='minmod' and law=='wetted'):
            alt=rows.get(f'wetextra-{case}-320-4000-6-{tag}-320-0.1',{})
            if complete(alt):
                controls.append(dict(case=case,law=law,control=tag,
                                     **dict(zip(features,vals(alt)-vals(coarse))),
                                     lost=float(alt['removed']),cutEnergy=float(alt['cutEnergy']),
                                     airImpulse=float(alt['air'])))
    if not all(complete(r) for r in (base(80),base(160),base(160,2000),
                                     base(320,2000),get('radius',320,4000,320,8))):
        continue
    fine = get()
    neighbours = {'angular':get(n=320),'normal':get(radial=320),
                  'time':get(steps=4000),'width':get(box=8),
                  'space':get(n=320,radial=320)}
    if not all(complete(r) for r in (fine,*neighbours.values())):
        print('outstanding',case)
        continue
    f = vals(fine)
    delta = {k:f-vals(r) for k,r in neighbours.items()}
    trend = [vals(base(n)) if complete(base(n)) else [None]*len(f) for n in (40,80,160,320)] + [vals(get(steps=4000))]
    uncertainty = (np.maximum(abs(delta['space']),abs(delta['angular'])+abs(delta['normal']))+
                   abs(delta['time'])+abs(delta['width']))
    grade = get('controls',320,4000,320,growth=.05)
    gradeDelta = vals(grade)-vals(coarse) if complete(grade) else np.full(len(features),np.nan)
    combined = uncertainty+abs(gradeDelta)
    losses = ('projectionGross','mixingGross')
    falling = all(float(fine[k]) < float(coarse[k]) < float(base(160,2000)[k]) for k in losses)
    print(case,law,'L',' '.join(f'{v:.6f}' for v in f),'U',' '.join(f'{v:.5f}' for v in uncertainty))
    print('grading', ' '.join(f'{v:.6f}' for v in gradeDelta),'losses fall',falling)
    for name in (['6','theory'] if case[1]=='0' else [case[0]]):
        for i,ref in enumerate(references[name]):
            tol = max(.08,.2*ref) if i<5 else (.15 if i==5 else .25)*ref
            change = max(.05,.1*ref) if i<5 else (None if i==5 else .125*ref)
            error = f[i]-ref
            passed = abs(error)<=tol
            matched = (change is None or
                       all(abs(x[i])<=change for x in delta.values()))
            def verdict(u):
                if not np.isfinite(u):
                    return 'missing'
                if not matched or not falling:
                    return 'no resolution pass'
                if abs(error)+u<=tol:
                    return 'inside'
                if abs(error)-u>tol:
                    return 'outside'
                return 'edge'
            scores.append(dict(case=case,law=law,comparator=name,quantity=features[i],target=ref,
                **{f'n{n}_cap4000':v[i] for n,v in zip((40,80,160,320,640),trend)},
                finest=f[i],error=error,tolerance=tol,pointWithin=int(passed),changeLimit=change,
                **{k:v[i] for k,v in delta.items()},changesWithin=int(matched),
                uncertainty=uncertainty[i],resolutionVerdict=verdict(uncertainty[i]),
                grading=gradeDelta[i],withGrading=combined[i],verdictWithGrading=verdict(combined[i])))
    print('body',fine['depth'],fine['steepNs'],'maxAngle',fine['maxAngleDeg'])
    print('control signs',*(f'{k} '+','.join(f'{v:.5f}' for v in values[:5])
                              for k,values in delta.items()))
if scores:
    write('z1-scores.csv', scores)
if controls:
    write('z1-controls.csv',controls)
    for mode in ('air','jet','vent','grading','normal','angular'):
        tests = [x for x in controls if x['control']==mode]
        if tests:
            print(mode,len(tests),'max bin',max(abs(x[k]) for x in tests for k in features[:5]),
                  'removed',max(x['lost'] for x in tests))
for stage in sorted(set(r['stage'] for r in rows.values())):
    data=[r for r in rows.values() if r['stage']==stage]
    valid=[r for r in data if r.get('code')=='0']
    print(stage,len(data),len(valid),sum(int(r['ledgerPass']) for r in valid))
    for r in valid:
        if r['ledgerPass']=='0':
            print('Gate failed',r['id'],[(k,v) for k,v in r.items() if v and (
                (k.endswith('Min') and float(v)<-1.e-9) or
                (k.endswith(('Max','AbsSum','Residual')) and float(v)>1.e-7))])
