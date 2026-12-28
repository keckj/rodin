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
