# Distributed under the Boost Software License, Version 1.0.
"""Show where brake and lift accumulate on the fine, smaller-step steel shots."""
from pathlib import Path
from html import escape
import csv
import xml.etree.ElementTree as ET

ink, muted, line = '#192f46', '#475d70', '#d2dde7'
palette = dict(front='#3159ac', belly='#0d837c', sides='#e08721')
doc = ['<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="628" '
       'viewBox="0 0 1030 628" font-family="Manrope, sans-serif">',
       '<title>Steel water impulses by phase and dominant contact normal</title>']


def text(x, y, label, size=15, color=ink, align='start', weight=400):
    doc.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" '
               f'font-weight="{weight}" fill="{color}">{escape(str(label))}</text>')


def rect(x,y,w,h,fill):
    doc.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h}" fill="{fill}"/>')


with open('out/e1-zones.csv') as f:
    data = [r for r in csv.DictReader(f) if '-m1-t1-' in r['run']]
with open('out/e1-table.csv') as f:
    cases = {r['case']:r for r in csv.DictReader(f) if '-m1-t1-' in r['run']}

text(20,33,'Braking peaks near maximum depth',26,weight=700)
text(20,61,'Computed impulse by region on the sphere, fine mesh and smaller step',16,muted)
for i, (name, color) in enumerate(palette.items()):
    x = 706+i*100
    rect(x,29,14,14,color)
    text(x+21,42,name.title())
for j,(field,title) in enumerate([('B_mNs','Brake'),('L_mNs','Lift')]):
    x = 168+432*j
    text(x,102,title+'  (mN s)',18,weight=700)
    for k in range(0,9,2):
        rect(x+43*k,140,1,411,line)
        text(x+43*k,130,k,14,muted,'middle')
    for m,case in enumerate(('W2','W3','W4')):
        y = 161 + 143*m
        if not j:
            text(20,y+4,case,19,weight=700)
        for i,(phase,name) in enumerate([('entry','Entry'),('turn','Turn'),('recoil','Recoil')]):
            yt = y+30*i
            if not j:
                text(x-14,yt+5,name,15,muted,'end')
            rows = {r['sector']:float(r[field]) for r in data if r['run'].startswith(case)
                    and r['stage']==phase}
            assert rows['rear']==0 and rows['top']==0
            start = x
            for key, color in palette.items():
                width = 43*rows[key]
                rect(start,yt-9,width,18,color)
                start += width
            text(start+9,yt+5,f'{sum(rows.values()):.2f}')
        record = cases[case]
        total = float(record['lift_Ns' if j else 'brake_Ns'])*1000
        target = float((record['inferred_lift_Ns'] or record['inferred_dpz_Ns'])
                       if j else record['inferred_brake_Ns'])*1000
        star = '*' if j and case!='W2' else ''
        text(x+8,y+96,f'Total  {total:.2f}     Inferred  {target:.2f}{star}',15,weight=700)
        if m<2:
            rect(x-4,y+111,390,1,line)
text(20,588,'Turn spans the final third of descent and the first third of ascent. Rear and upper sectors contribute zero.',15,muted)
text(20,613,'Inferred from Lyu et al., Table 1.  * Vertical momentum change only. W3 and W4 durations are unknown.',15,muted)
out = Path('out/e1-impulse.svg')
out.write_text('\n'.join(doc+['</svg>']))
ET.parse(out)

# Compare the two water treatments both freely and on each prescribed path.
doc = [doc[0].replace('628','623'),
       '<title>Effect of tangential quality repair on the trajectory and brake</title>']
base, changed, loss = '#3159ac', '#0d837c', '#ba5424'
text(21,34,'The extra braking depends on the change in trajectory',25,weight=700)
text(21,62,'Coarse Rodin simulations at the original time step',16,muted)
for i,(name, color) in enumerate([('Original',base),('Tangential repair',changed)]):
    x = 711 + 115*i
    rect(x,53,19,3,color)
    text(x+26,60,name,15)
with open('out/e1-table.csv') as f:
    rows = {r['run']:r for r in csv.DictReader(f)}
text(21,136,'Penetration',16,weight=700)
text(21,158,'in sphere radii',15,muted)
text(21,185,'Time in ms',15,muted)
text(21,356,'Brake change',16,weight=700)
text(21,378,'in mN s',15,muted)
for j, label in enumerate(['Free motion', 'Fixed original path', 'Fixed deeper path']):
    text(21,438+j*51,label,15)
for column,case in enumerate(('2','4')):
    x = 206 + column*412
    text(x,105,'W'+case,19,weight=700)
    for k in range(6):
        xx = x+130*.5*k
        rect(xx,126,.75,155,line)
        text(xx,303,f'{.5*k:g}',13,muted,'middle')
    for k in range(5):
        y = 126+k*38
        rect(x,y,338,.75,line)
        text(x-9,y+5,f'{.2*k:g}',13,muted,'end')
    for mode,color in [('base',base),('repair',changed)]:
        name = f'W{case}-{mode}-00'
        end = float(rows[name]['exit_time_s'])
        with open(Path('runs')/name/'history.csv') as f:
            points = [(x+130000*float(r['time']),126+190*(1-float(r['z'])/.0035))
                      for r in csv.DictReader(f) if float(r['time'])<end]
        points.append((x+130000*end,126))
        points = points[:-1:4] + points[-1:]
        for (u,v),(s,t) in zip(points,points[1:]):
            doc.append(f'<line x1="{u:.2f}" y1="{v:.2f}" x2="{s:.2f}" y2="{t:.2f}" '
                       f'stroke="{color}" stroke-linecap="round" stroke-width="2.7"/>')
        doc.append(f'<circle cx="{points[-1][0]:.2f}" cy="126" r="4" fill="{color}"/>')
    text(x,356,'W'+case,19,weight=700)
    zero = x+86
    for k in (-1,0,1,2,3):
        xx = zero+82*k
        rect(xx,394,1 if k else 1.8,165,line if k else muted)
        text(xx,385,str(k),13,muted,'middle')
    for j,key in enumerate('WPT'):
        a,b = [float(rows[f'{key}{case}-{mode}-00']['brake_Ns'])*1000
               for mode in ('base','repair')]
        width = 82*(b-a)
        y = 433+j*51
        rect(zero+min(0,width),y-9,abs(width),18,changed if width>0 else loss)
        text(zero+width+(8 if width>0 else -8),y+5,f'{b-a:+.3f}',15,ink,
             'start' if width>0 else 'end',700)
text(21,587,'Each bar subtracts the original water calculation from the one with tangential mesh repair.',15,muted)
text(21,610,'In each fixed-path pair, both water calculations use the same sphere displacements and crossing time.',15,muted)
out = Path('out/e1-paths.svg')
out.write_text('\n'.join(doc+['</svg>']))
ET.parse(out)
