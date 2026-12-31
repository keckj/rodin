# Distributed under the Boost Software License, Version 1.0.
"""Integrate step impulses, splitting steps exactly at each time boundary."""
from pathlib import Path
import math
import csv
import json
import statistics
import os
import numpy as np

root = Path(os.environ["Z1"])
bins = [f'L{i+1}' for i in range(5)]
wave = ['peak', 'late']
features = bins + ['mean'] + wave
mass = .578 / (1000*.02223**3)


def reduce(path):
    phase,case,n,steps,box,mode,radial,growth = path.name.split('-')
    speed = int(case[0])
    row = dict(id=path.name, stage=phase, speed=speed, free=int(case[1]),
               shape=('sphere','cylinder')[int(case[2])], n=int(n), hrad=1.6/int(radial),
               ht=math.pi/(2*int(n)), growth=float(growth), cap=1/int(steps),
               outer=int(box), mode=mode, code=int((path/'code').read_text()),
               seconds=float((path/'seconds').read_text()))
    a = np.atleast_1d(np.genfromtxt(path/'history.csv',delimiter=',',names=True))
    row['steps'] = len(a)
    if not len(a):
        return row
    t = np.r_[0,a['t']]
    u = np.r_[0,np.cumsum(a['J'])]*2/np.pi
    assert np.all(np.diff(t)>0) and max(abs(np.diff(t)-a['dt']))<1e-12
    row.update(end=t[-1],depth=a['depth'][-1],speedRatio=a['V'][-1],minStep=min(a['dt']))
    row['shortened'] = sum(a['dt'] < row['cap']*(1-1.e-7))
    def avg(x,y):
        return (np.interp(y,t,u)-np.interp(x,t,u))/(y-x)
    for i,k in enumerate(bins):
        if t[-1]+1e-11>=(i+1)/5:
            row[k] = avg(i/5,(i+1)/5)
    if t[-1]+1e-11>=1:
        row['mean'] = avg(0,1)
        assert abs(np.mean([row[k] for k in bins])-row['mean'])<1e-11
        # The maximum of a moving integral of a step function occurs at a knot.
        x = np.clip(np.r_[t,t-.05],0,.95)
        row.update(peak=max(avg(x,x+.05)),late=avg(.5,1))
        for i in range(1,5):
            row['jmse'+str(i)] = avg(i/10-.05,i/10+.05)
    if row['free']:
        b = mass*(1+.02223*9.81/speed**2*a['t']-a['V'])
        row['bodyResidual'] = max(abs(b-np.cumsum(a['J']+a['air'])))
    row['J']=sum(a['J'])
    row['JGross']=sum(abs(a['J']))
    row['impulseNs']=row['J']*1000*.02223**3*speed
    row['steepNs'] = sum(a['steep'])*1000*.02223**3*speed
    row['maxAngleDeg'] = max(a['contactAngle'])*180/math.pi
    row['maxSpeed'] = max(a['umax'])
    for k in ('projection','mixing','removed','cutEnergy','air','gravityWork',
              'wallWork','portMass','portEnergy','farWork'):
        row[k] = np.sum(a[k])
        row[k+'Gross'] = np.sum(abs(a[k]))
    for k in ('projection','mixing'):
        row[k+'Min'] = min(a[k])
    for k in ('massError','momentumError','transpose','energyError',
              'projectionError','mixError','residual'):
        row[k+'Sum'] = sum(a[k])
        row[k+'Max'] = max(abs(a[k]))
        row[k+'AbsSum'] = sum(abs(a[k]))
    row['reconstructedEnergy'] = abs(row['wallWork']+row['gravityWork']+row['portEnergy']
                                    -row['cutEnergy']-row['mixing']-row['projection']-a['K'][-1])
    row['volumeDrift'] = max(abs(a['wetVolume']-np.cumsum(a['portMass']-a['removed'])
                                 -a['wetVolume'][0]+a['portMass'][0]-a['removed'][0]))
    if "closure" in a.dtype.names:
        for k in ("wetGas","slack","clipping","mobility","headWork","headPower",
                  "pressureNorm","capacityResidual","closure"):
            row[k] = np.sum(a[k])
            row[k+'Gross'] = np.sum(abs(a[k]))
        row['closureMax'] = max(abs(a['closure']))
    if 'turnGap' in a.dtype.names:
        row['turnLossMin']=min(a['turnLoss'])
        row['volumeLossMin']=min(a['projection']-a['turnLoss'])
        row['gapMax']=max(abs(a['turnGap']))
        for k in ('turnJ','turnLoss','turnWork','restore','surfaceRows'):
            row[k]=np.sum(a[k])
        row['wallMinKPa']=min(a['wallMin'])*speed**2
    for j in (4,5):
        if t[-1]<j/5-1e-10:
            continue
        overlap = np.maximum(0,np.minimum(t[1:],j/5)-np.maximum(t[:-1],(j-1)/5))
        def mean(x):
            return 5*np.dot(overlap,x)
        row[f'positive{j}Deg']=mean(np.rad2deg(a['contactAngle']))
        row[f'level{j}Deg']=mean(np.rad2deg(np.arccos(1-a['depth'])))
        if 'turnGap' in a.dtype.names and mode in ('wetted','wetdry','tall'):
            row[f'continuous{j}Deg']=mean(np.rad2deg(a['wetArc']))
            row[f'half{j}Deg']=mean(np.rad2deg(a['halfArc']))
            row[f'turnL{j}']=mean(2/np.pi*a['turnJ']/a['dt'])
            row[f'wallMin{j}KPa']=min(a['wallMin'][overlap>0])*speed**2
    # Work of the water force in L units, averaged over both body kicks.
    row['workL']=np.sum(a['J']*(a['V']+.5*a['J']/mass*int(case[1])))*2/np.pi
    row['ledgerPass'] = int(min(row['projectionMin'],row['mixingMin'],
                                row.get('turnLossMin',0),row.get('volumeLossMin',0))>=-1.e-9 and
                            max(v for k,v in row.items() if k.endswith(('Max','AbsSum','Residual'))
                                or k in ('reconstructedEnergy','volumeDrift'))<1.e-7)
    row['accepted']=int(row['ledgerPass'] and row['code']==0 and
                        phase not in ('wetcheck','wetbase','wetdiff') and
                        abs(t[-1]-(.2 if phase.startswith('early') else 1))<1e-10)
    return row


def write(name,items):
    with (root/name).open('w') as stream:
        writer=csv.DictWriter(stream, list(dict.fromkeys(k for row in items for k in row)),
                              lineterminator='\n')
        writer.writeheader()
        writer.writerows(items)


if __name__ == '__main__':
    items=[reduce(path) for path in sorted(Path('runs').glob('*')) if (path/'code').exists()]
    write('z1-table.csv',items)
    for row in items:
        if row['stage'].startswith('early'):
            continue
        print(row['id'],row['steps'],row.get('ledgerPass'), ' '.join(
            f"{row.get(k,float('nan')):.5f}" for k in features+['projection','mixing','removed']))
    samples = [json.loads(line) for path in (root/'logs').glob('*.jsonl')
               for line in path.read_text().splitlines()]
    print('Affinity',len(samples),sum(s['observed']!=s['cpu'] for s in samples))
    for node in sorted(set(s['node'] for s in samples)):
        local = [s for s in samples if s['node']==node]
        print('node',node,'pages',sum(s['pages'].get(f'N{node}',0) for s in local),
              sum(v for s in local for k,v in s['pages'].items() if k!=f'N{node}'),
              'load',statistics.median(s['load'] for s in local),
              'steps/s',statistics.median(s['rate'] for s in local))
