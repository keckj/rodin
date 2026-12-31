# Distributed under the Boost Software License, Version 1.0.
"""Readable summaries from the frozen error estimates and pressure profiles."""
from Reduce import csv, bins, root, np


def read(key):
    return list(csv.DictReader((root/f'z1-{key}.csv').open()))


data={r['id']:r for r in read('table') if r['accepted']=='1'}
scores=read('scores')
wall=read('wall')
lines=[]
out=lines.append


def table(head):
    out('')
    out('|'+head+'|')
    out('|---|'+'---:|'*head.count('|'))


def row(*args):
    out('|'+'|'.join(map(str,args))+'|')


def case_label(k):
    return ('Free ' if k[1]=='1' else 'Fixed ')+k[0]+(' cylinder' if k[2]=='1' else ' sphere')


def fmt(v,k=4):
    return f'{float(v):.{k}f}'


laws=('released','attached','wetted')
cases=('600','601','610','611','410','411')
labels='0–.2|.2–.4|.4–.6|.6–.8|.8–1'
out('# Numerical resolution and reference comparisons')
out('')
out('Fixed means prescribed speed. Free means rigid recoil. Speed is in m/s. Cylinder denotes a hemisphere continued by a straight cylinder. Attached means signed pressure in sealed full supports. Only wetted also imposes the signed normal constraint on partial wall supports. All times use initial U.')
out('')
out('## Finest coefficients and estimated uncertainty')
out('')
out('Each entry is the result at n=640, first normal pitch .0025 R, cap .000125 and nominal outer radius 6 R, plus or minus the empirical estimate including grading. Use the larger of the last absolute joint spatial change and the sum of absolute separate coordinate changes. Add the absolute cap and 6 to 8 R changes, then the absolute growth .10 to .05 change measured at n=320. [Full scores](z1-scores.csv) also show the protocol estimate before adding the grading control. These estimates have no statistical confidence level.')
table('Motion and geometry|Law|'+labels+'|Mean')
for k in cases:
    for law in laws:
        s=[r for r in scores if r['case']==k and r['law']==law and r['comparator']==k[0]]
        assert len(s) in (6,8)
        row(case_label(k),law,*(fmt(r['finest'])+' ± '+fmt(r['withGrading']) for r in s[:6]))
out('')
out('## Decisions including grading')
out('')
out('Inside and outside mean the entire estimated interval lies inside or outside the frozen band. Edge means it intersects a band edge. Point decisions before accounting for numerical uncertainty are available in [the score table](z1-scores.csv).')
table('Motion and geometry|Law|Reference|'+labels+'|Mean|Peak|Late half')
for k in cases:
    for law in laws:
        for ref in (['6','theory'] if k[1]=='0' else [k[0]]):
            s=[r for r in scores if r['case']==k and r['law']==law and r['comparator']==ref]
            row(case_label(k),law,ref if ref=='theory' else 'rigid '+ref,
                *(r['verdictWithGrading'] for r in s),*(['—']*(8-len(s))))
out('')
out('## Refinement at a common cap')
out('')
out('The cap is .00025 in R/U. Accepted steps can be shorter. Losses P and T are the gross pressure projection (including turning) and momentum transfer losses through τ=1 in ρR³U². The next table checks the last joint refinement with a reduced cap.')
table('Motion and geometry|Law|n|'+labels+'|P|T')
for k in cases:
    for law in laws:
        for n in (80,160,320,640):
            mode='water' if law=='released' else law
            stage={'released':'radius','attached':'attached','wetted':'wetsurface'}[law]
            if n==640:
                stage={'released':'fine','attached':'signedfine','wetted':'wetfine'}[law]
            r=data[f'{stage}-{k}-{n}-4000-6-{mode}-{n}-0.1']
            row(case_label(k),law,n,*(fmt(r[q]) for q in bins+['projectionGross','mixingGross']))
out('')
out('## Accepted losses, recoil and steep-wall loading')
out('')
out('Joint sequence n=160, 320, 640 at caps .0005, .00025, .000125. The remaining columns give finest final depth and speed in R and U, integrated upward water impulse and signed normal impulse on slopes past 45° in N s. Peak uses a moving window of .05 and late means [.5,1].')
table('Motion and geometry|Law|P sequence|T sequence|Depth|Speed|Up|Steep|Peak|Late')
for k in cases:
    for law in laws:
        mode='water' if law=='released' else law
        stages={'released':('radius','fine'),'attached':('attached','signedfine'),
                'wetted':('wetsurface','wetfine')}[law]
        group=[data[f'{stages[int(n==640)]}-{k}-{n}-{steps}-6-{mode}-{n}-0.1']
               for n,steps in ((160,2000),(320,4000),(640,8000))]
        row(case_label(k),law,*(' → '.join(fmt(r[q]) for r in group)
            for q in ('projectionGross','mixingGross')),
            *(fmt(group[-1][q],5) for q in ('depth','speedRatio','impulseNs','steepNs','peak','late')))
out('')
out('## Wall pressure on the free 6 m/s cylinder')
out('')
out('Area and time averages in ρU² over the last fifth. The released profile is an exact n=320 replay. The n=640 sealed profile includes gas access. Compare wetted pressure and liquid fill in the same angular intervals. The wall control volume shrinks with pitch.')
table('Ring|Released 320|Sealed 640|Wetted 160|Wetted 320|Wetted 640|Released fill 320|Wetted fill 640')
for z in (0,15,30,40,45,50,55,60,65,70,75,80,85,90,95,100):
    profiles=[]
    for tag in ('profile-611-320-4000-6','signedfine-611-640-8000-6','wetsurface-611-160-4000-6',
                'wetsurface-611-320-4000-6','wetfine-611-640-8000-6'):
        p,=[r for r in wall if r['id'].startswith(tag+'-') and r['bin']=='5'
             and r['id'].split('-')[2]==r['id'].split('-')[6] and int(r['startDeg'])==z]
        profiles.append(p)
    row(f'{z}–{z+5}°',*(fmt(r['pressure'],5) for r in profiles),
        fmt(profiles[0]['fill']),fmt(profiles[-1]['fill']))
(root/'z1-resolution.md').write_text('\n'.join(lines)+'\n')
for law in laws:
    s=[r for r in scores if r['law']==law and r['quantity'] in bins]
    print(law,'largest absolute changes, U, U including grading')
    print(*(f"{k} {max(abs(float(r[k])) for r in s):.5f}" for k in (
        'space','normal','angular','time','width','grading','uncertainty','withGrading')))
