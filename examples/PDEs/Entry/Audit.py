# Distributed under the Boost Software License, Version 1.0.
"""Independent checks on archived coverage, impulse, work and placement."""
import collections
import math
import sys
import json
import statistics
from Reduce import csv, Path, root, np, bins, features, write

check = '--complete' in sys.argv
rows = {r['id']:r for r in csv.DictReader((root/'z1-table.csv').open())}
stages = collections.Counter(r['stage'] for r in rows.values())
expect = dict(earlyA=8,earlyDiag=8,earlyB=12,radius=42,controls=36,fine=36,profile=6,
              diagnose=6,wider=6,grade=6,grading=6,repair=6,attached=36,signedgrade=6,
              signedfine=18,signedaxes=18,signedwide=12,model=12,wetcheck=3,wetbase=36,
              wetdiff=3,wetsurface=36,wetextra=7,wetwide=18,wetfine=36,match=6)
failed = [r for r in rows.values() if r['code']!='0']
if check:
    assert stages==expect, stages
    assert {p.name for p in (root/'runs').iterdir()}==rows.keys()
    assert len(list(csv.DictReader((root/'z1-scores.csv').open())))==156
    assert len(list(csv.DictReader((root/'z1-controls.csv').open())))==109
print('Attempts',len(rows),'failed',len(failed))
for row in failed:
    log=(root/'runs'/row['id']/'log').read_text()
    print(row['id'], row['steps'], row.get('end'),log.splitlines()[-1])
finished=[r for r in rows.values() if r['code']=='0']
passed=[r for r in finished if r['accepted']=='1']
for stage in sorted(stages):
    cases=[r for r in finished if r['stage']==stage]
    bad=[r for r in cases if r['ledgerPass']=='0']
    omitted=[r for r in cases if r['accepted']=='0']
    print(stage,stages[stage],'completed',len(cases),'ledger failed',len(bad),'omitted',len(omitted))
    for r in bad:
        print('Rejected ledger',r['id'],r['projectionMin'],r['energyErrorMax'])
    if check and stage not in ('wetcheck','wetbase','wetdiff'):
        assert not omitted, omitted[0]['id']
if check:
    assert len(failed)==16 and len(passed)==367

print('Complete',len(passed),'accepted steps',sum(int(r['steps']) for r in passed))
for r in passed:
    assert abs(float(r['end'])-(.2 if r['stage'].startswith('early') else 1))<1e-10
    if r['ledgerPass']!='1':
        print('Ledger failure',r['id'])
for k in ('projectionMin','mixingMin','energyErrorMax','energyErrorAbsSum','massErrorMax',
          'massErrorAbsSum','momentumErrorMax','volumeDrift','transposeMax','bodyResidual',
          'residualMax','gapMax','reconstructedEnergy','closureMax','closureGross','capacityResidualGross'):
    select = min if k.endswith('Min') else max
    print(k,*select((float(r[k]),r['id']) for r in passed if r.get(k)))
profiles=list(csv.DictReader((root/'z1-contact.csv').open()))
if check:
    assert all(r['id'] in rows for r in profiles)
profiles=[r for r in profiles if r['id'] in rows]
print('Largest replay difference',max(float(r['replayError']) for r in profiles if r['replayError']))
for law in ('nodal turn','integrated area'):
    print(law,'largest wall reintegration error',max((float(r['traceError']),r['id'])
          for r in profiles if r['pressureQuadrature']==law))
signed = [r for r in profiles if rows[r['id']]['mode']=='attached']
if signed:
    print('Minimum late gauge kPa',min((float(r['minPressure'])*float(rows[r['id']]['speed'])**2,
                                        r['id']) for r in signed))
    print('Sealed openings',sum(int(r['sealedBulkSteps'])+int(r['sealedWallSteps']) for r in signed))
# Reintegrate every released and attached finest trace, with clipping of each
# step to its physical intersection with each bin independent of interpolation.
worst = 0.
for r in passed:
    if int(r['n'])!=640 or float(r['cap'])!=.000125:
        continue
    hist=root/'runs'/r['id']/'history.csv'
    integral=[0.]*5
    with hist.open() as stream:
        for record in csv.DictReader(stream):
            t,dt,j = map(float,(record['t'],record['dt'],record['J']))
            for i in range(5):
                intersect=max(0.,min(t,(i+1)/5)-max(t-dt,i/5))
                integral[i] += j * intersect / dt
    for v,k in zip(integral,bins):
        worst=max(worst,abs(v*10/math.pi-float(r[k])))
print('Largest independent bin difference',worst)
assert worst<1e-9
# Build the matched differences without folding the physics spread into
# the inferred discretization uncertainty.
by_key = {}
for r in passed:
    if r['stage'] not in ('radius','fine','attached','signedfine','signedaxes','controls',
                           'wider','signedwide','signedgrade','match','wetsurface','wetwide','wetfine'):
        continue
    if r['mode'] not in ('water','attached','wetted'):
        continue
    _,case,n,steps,box,mode,radial,growth = r['id'].split('-')
    by_key.setdefault((case,n,steps,box,radial,growth),{})[mode] = r
pairs = []
for key,match in by_key.items():
    if 'water' not in match or 'attached' not in match:
        continue
    a,b=match['water'],match['attached']
    pairs.append(dict(case=key[0],n=key[1],stepsCap=key[2],outer=key[3],radial=key[4],growth=key[5],
                      **{k:float(b[k])-float(a[k]) for k in features},
                      **{'wetted'+k:float(match['wetted'][k])-float(a[k]) for k in features
                         if 'wetted' in match}))
write('z1-law.csv',pairs)
print('Law pairs',len(pairs))
for n in ('80','160','320','640'):
    joined=[r for r in pairs if r['n']==n and r['radial']==n and r['outer']=='6' and r['growth']=='0.1']
    if joined:
        print(n,len(joined),'largest change by bin',*(max(abs(p[k]) for p in joined) for k in bins))
# Placement samples and case throughput are computed separately. Steps/s
# for a job do not include the interval after the last sample.
samples=[json.loads(line) for path in (root/'logs').glob('*.jsonl')
         for line in path.read_text().splitlines() if line.endswith('}')]
print('Samples, mismatches',len(samples),sum(s['observed']!=s['cpu'] for s in samples))
for node in sorted(set(s['node'] for s in samples)):
    local = [s for s in samples if s['node']==node]
    print('node',node,'cores',len({s['cpu'] for s in local}),
          'local',sum(s['pages'].get(f'N{node}',0) for s in local),
          'other',sum(v for s in local for k,v in s['pages'].items() if k!=f'N{node}'),
          'load',statistics.median(s['load'] for s in local),
          'steps/s',statistics.median(s['rate'] for s in local))
if check:
    assert all(s['observed']==s['cpu'] for s in samples)
    assert all(s['cpu'] in range(144,192) and s['node'] in (6,7) for s in samples)
print('All monitoring samples match worker CPU',all(s['observed']==s['cpu'] for s in samples))
print('PASS coverage and independent impulse checks' if check else 'Interim coverage')
