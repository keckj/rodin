# Distributed under the Boost Software License, Version 1.0.
"""Read one snapshot of the reductions. Report impact, wetting and controls."""
from Reduce import csv, bins, features, np, root, write


def table(tag):
    return list(csv.DictReader((root/f'z1-{tag}.csv').open()))


data={r['id']:r for r in table('table') if r['accepted']=='1'}
profiles={(r['id'],int(r['bin'])):r for r in table('contact')}


def compact(row, keys, digits=5):
    return ' '.join(f'{float(row[k]):.{digits}f}' if row.get(k) else '-' for k in keys)


def summary(row):
    return compact(row, features+['depth','speedRatio','steepNs','projection','mixing'])


angles=[]
for r in data.values():
    stage,case,n,cap,box,mode,radial,growth=r['id'].split('-')
    if stage not in ('radius','fine','match','attached','signedfine','signedaxes',
                     'wetsurface','wetfine','wetextra','wider','signedwide','wetwide'):
        continue
    if n!=radial or growth!='0.1' or mode=='tall':
        continue
    law={'water':'released'}.get(mode,mode)
    for j in (4,5):
        suffix=str(j)+'Deg'
        replay=r['id']
        if stage=='radius':
            replay=('profile' if n=='320' else 'diagnose')+replay[6:]
        c=profiles.get((replay,j),{})
        angles.append(dict(case=case,law=law,n=n,inverseCap=cap,outer=box,bin=j,
                           force=r[f'L{j}'],level=r['level'+suffix],positive=r['positive'+suffix],
                           half=r.get('half'+suffix) or c.get('wetAngle'),full=c.get('fullAngle'),
                           continuous=r.get('continuous'+suffix),turnL=r.get(f'turnL{j}'),
                           projection=r['projection'],mixing=r['mixing'],umax=r['maxSpeed'],
                           **{k:c.get(k) for k in ('negativeFront','positiveFront','rear',
                             'firstNegative','covered10','covered50','covered90','minPressure')}))
write('z1-angles.csv',angles)
for r in sorted(angles,key=lambda x:(x['law'],int(x['n']),int(x['inverseCap']),x['bin'])):
    if r['case']!='611' or r['outer']!='6' or r['inverseCap']!='4000' and (r['n'],r['inverseCap'])!=('640','8000'):
        continue
    print(r['law'],r['n'],r['inverseCap'],r['bin'],compact(r,
          ['force','level','positive','half','full','continuous','covered10','covered50',
           'covered90','firstNegative','negativeFront','rear','turnL','projection','mixing'],4))
for stage in ('fine','signedfine','wetfine','wetsurface','wetextra'):
    for r in data.values():
        if r['stage']!=stage or float(r['outer'])!=6:
            continue
        if stage in ('wetextra','wetsurface'):
            if float(r['cap'])!=.00025 or int(r['n'])!=320:
                continue
        elif int(r['n'])!=640 or float(r['hrad'])!=.0025 or float(r['cap'])!=.000125:
            continue
        print(r['id'],summary(r),compact(r,['gapMax','wallMinKPa','wallMin4KPa','wallMin5KPa','removed','maxSpeed']))
for stage in ('wetfine','wetsurface','wetwide','wetextra'):
    a = [r for r in data.values() if r['stage']==stage and r['mode']!='minmod']
    if not a:
        continue
    print(stage,'worst wall minima', *(min((float(r[k]),r['id']) for r in a)
          for k in ('wallMinKPa','wallMin4KPa','wallMin5KPa')))
for law in ('released','attached','wetted'):
    scores=[r for r in table('scores') if r['law']==law]
    for case in sorted({r['case'] for r in scores}):
        for comparator in sorted({r['comparator'] for r in scores if r['case']==case}):
            s=[r for r in scores if r['case']==case and r['comparator']==comparator]
            print(law,case,comparator,*(''.join(r[k][0] for r in s)
                  for k in ('pointWithin','resolutionVerdict','verdictWithGrading')))
    controls=[r for r in table('controls') if r['law']==law]
    for tag in sorted({r['control'] for r in controls}):
        s=[r for r in controls if r['control']==tag]
        print(law,tag,len(s),'maximum',f'{max(abs(float(x[k])) for x in s for k in bins):.5g}',
              'free6',*(compact(r,bins,6) for r in s if r['case']=='611'))
for stage in ('profile','attached','wetsurface','wetfine'):
    for (name,j),r in profiles.items():
        if not name.startswith(stage+'-611-') or not ('-320-4000-6-' in name or '-640-8000-6-' in name):
            continue
        print(name,j,'pressure',r['minPressure'])
        for key in ('bulk','wall','partial','sealedBulk','sealedWall','partialWall'):
            print(key,r[key+'Steps'],compact(r,[key+k for k in ('Area','First','Last')],6))
for n in (40,80,160,320):
    h=np.genfromtxt(root/'logs'/f'wetrest{n}.csv',names=True,delimiter=',')
    print('rest',n,sum(h['J'])/.01-2*np.pi/3*9.81*.02223/16,
          max(h['umax']),max(abs(h['wallWork'])),max(abs(h['energyError'])),max(h['turnGap']))

# Compare work, allowing the acceleration in the record to alter body speed.
# Integral of the linearly interpolated force and its first time moment.
work=[]
for speed in (4,6):
    x,y=np.loadtxt(f'r1-ref/V{speed}_rigid_R2223.csv',delimiter=',',skiprows=1,usecols=(0,1)).T
    x*=speed/.02223
    t=np.r_[0,x[(x>0)&(x<1)],1]
    G=9.81*.02223/speed**2
    m=.578/(1000*.02223**3)
    a=G*np.interp(t,x,y)
    dt=np.diff(t)
    impulse=dt@(a[1:]+a[:-1])/2
    first=dt@((2*t[:-1]+t[1:])*a[:-1]+(2*t[1:]+t[:-1])*a[1:])/6
    v=1+G-impulse
    d=1+.5*G-impulse+first
    reference=m*((1-v*v)/2+G*d)
    for r in data.values():
        if r['stage'] not in ('radius','fine','wetsurface','wetfine','wetextra') or (
                r['free']!='1' or r['speed']!=str(speed) or r['shape']!='cylinder'):
            continue
        if r['outer']!='6' or float(r['hrad'])!=1.6/int(r['n']):
            continue
        total=float(r['projection'])+float(r['mixing'])
        computed=float(r['wallWork'])
        assert abs(float(r['workL'])*np.pi/2-computed)<1.e-10
        work.append(dict(id=r['id'],speed=speed,referenceV=v,referenceDepth=d,referenceWork=reference,
                         calculatedWork=computed,excessWork=computed-reference,loss=total,
                         waterImpulseNs=(1-float(r['speedRatio'])+G)*.578*speed))
        if (r['n'],r['cap']) in (('640','0.000125'),('320','0.00025')):
            print('work',r['id'],compact(work[-1],['referenceWork','calculatedWork','excessWork','loss','waterImpulseNs']))
write('z1-work.csv',work)
