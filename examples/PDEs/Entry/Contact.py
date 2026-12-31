# Distributed under the Boost Software License, Version 1.0.
"""Measure full-to-partial transitions and profile the wall on matched histories."""
from Reduce import np, Path, root, write
import sys, csv

def load(r,k):
    return np.atleast_1d(np.genfromtxt(r/(k+'.csv'), delimiter=',',names=True))


recorded={r['id'] for r in csv.DictReader((root/'z1-table.csv').open()) if r['accepted']=='1'}
summary = []
wall = []
for r in sorted(Path('runs').glob('*')):
    if r.name not in recorded or not (r/'wall.csv').exists() or not (r/'code').exists() or (r/'code').read_text()!='0':
        continue
    stage, label = r.name.split('-',1)
    if stage in ("wetcheck","wetbase","wetdiff"):
        continue
    if len(sys.argv)>1 and stage not in sys.argv[1:]:
        continue
    a = load(r,'contact')
    b = load(r,'wall')
    c = load(r,'history')
    t = a['t']
    replay = ''
    if stage in ('profile','diagnose'):
        old = load(Path('runs')/('radius-'+label),'history')
        replay = max(np.max(abs(old[k]-c[k])) for k in old.dtype.names)
    for j in (4,5):
        start,end = (j-1)/5,j/5
        dt = np.maximum(0,np.minimum(t,end)-np.maximum(t-a['dt'],start))
        assert abs(dt.sum()-.2)<1.e-10
        row=dict(id=r.name,bin=j,replayError=replay,closure=max(abs(c['closure'])),
                 minPressure=min(a['minP'][dt>0]))
        for k in ('fullAngle','wetAngle','loadedAngle'):
            row[k] = dt@a[k]/.2
        for k in ('bulk','wall','partial','sealedBulk','sealedWall','partialWall'):
            area = a[k+'Area']
            swept = a[k+'Void']
            mask = (dt>0)&(area>0)
            row[k+'Area']=dt@area/.2
            row[k+'Steps']=np.count_nonzero(mask)
            row[k+'First']=min(a[k+'First'][mask],default='')
            row[k+'Last']=max(a[k+'Last'][mask],default='')
            row[k+'Volume']=sum(swept[mask]*dt[mask]/a['dt'][mask])
        wallset=b[b['bin']==j]
        wallForce = np.dot(wallset['pressure'],wallset['projection'])*2/np.pi
        s = c['t']
        interval = np.maximum(0,np.minimum(s,end)-np.maximum(s-c['dt'],start))
        row['traceError'] = abs(wallForce-(interval@((c['J']-c['wetGas'])/c['dt']))*10/np.pi)
        row['pressureQuadrature']='nodal turn' if stage.startswith('wet') else 'integrated area'
        lower=wallset[wallset['angle']<90-1.e-9]
        signed=lower['pressure']
        row['negativeFront']=np.dot(np.minimum(0,signed),lower['projection'])*2/np.pi
        row['positiveFront']=np.dot(np.maximum(0,signed),lower['projection'])*2/np.pi
        row['rear']=wallForce-row['negativeFront']-row['positiveFront']
        row['firstNegative']=min(lower['angle'][signed<0],default='')
        # Contiguous extent of the wall with mean fill above each level.
        for f in (.1,.5,.9):
            above=np.cumprod(wallset['fill']>=f)>0
            row[f'covered{int(f*100)}']=max(wallset['angle'][above],default=0.)
        summary.append(row)
        if stage in ('profile','diagnose','attached','wetsurface','wetextra') or (
            stage in ('signedfine','wetfine') and '-640-8000-6-' in label):
            for z in range(0,181 if stage.startswith('wet') else 120,5):
                ring=wallset[(wallset['angle']>=z-1.e-9)&(wallset['angle']<z+5-1.e-9)]
                if not len(ring):
                    continue
                wall.append(dict(id=r.name,bin=j,startDeg=z,endDeg=z+5,
                                 **{k:np.average(ring[k],weights=ring['area'])
                                    for k in ('pressure','full','fill','clip','sealedClip','tension')}))
        print(r.name,j,'replay',replay,'angle',round(row['fullAngle'],3),round(row['wetAngle'],3),
              'Pmin',round(row['minPressure'],4),'closure',f"{row['closure']:.1e}",
              'active (bulk wall sealedBulk sealedWall) ',
              *(f"{row[k+'Area']:.4g}/{row[k+'Steps']}" for k in ('bulk','wall','sealedBulk','sealedWall')))
if summary:
    write('z1-contact.csv',summary)
if wall:
    write('z1-wall.csv',wall)
