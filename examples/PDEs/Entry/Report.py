# Distributed under the Boost Software License, Version 1.0.
"""Produce a compact vector figure directly from scored, complete rows."""
from xml.etree import ElementTree as ET
from Reduce import csv, bins, root

rows = list(csv.DictReader((root/'z1-scores.csv').open()))
ink, muted, line = '#142f43', '#496175', '#d2dee6'
water, wet, reference = '#205c9d', '#a23f16', '#19322a'
svg = ET.Element('svg', xmlns="http://www.w3.org/2000/svg", viewBox="0 0 1100 485",
                 width='1100',height='485')
ET.SubElement(svg,'title').text='Vertical force on the hemispherical nose with cylindrical continuation'
ET.SubElement(svg,'desc').text=('Measured and calculated coefficients over successive fifths of Ut/R. '
    'In the last two fifths both calculations lie above the acceptance bands at both speeds.')


def draw(tag, **kw):
    return ET.SubElement(svg,tag,{k.replace('_','-'):str(v) for k,v in kw.items()})


def label(x,y,content,size=15,weight=400,color=ink,anchor='start'):
    draw('text',x=x,y=y,font_family='DejaVu Sans, sans-serif',font_size=size,
         font_weight=weight,fill=color,text_anchor=anchor).text=content


def rule(x,y,u,v,color=line,width=1):
    assert x==u or y==v
    draw('rect',x=min(x,u)-width/2,y=min(y,v)-width/2,width=abs(x-u)+width,
         height=abs(y-v)+width,fill=color)


def mark(x,y,kind,delta=0):
    color={'released':water,'wetted':wet,'measured':reference}[kind]
    if delta:
        rule(x,y-delta,x,y+delta,color,1.8)
        for z in (y-delta,y+delta):
            rule(x-6,z,x+6,z,color,1.45)
    if kind=='released':
        draw('circle',cx=x,cy=y,r=3.4 if delta else 5,fill=color)
    elif kind=='wetted':
        r=3 if delta else 4.5
        draw('rect',x=x-r,y=y-r,width=2*r,height=2*r,fill=color)
    else:
        draw('polygon',points=f'{x-6},{y} {x},{y+6} {x+6},{y} {x},{y-6}',fill=color)


draw('rect',width=1100,height=485,fill='white')
label(35,38,'Free entry of a hemispherical nose',24,700)
label(35,65,'Cylindrical body   •   Upward force divided by ½ρπR²U²',16,400,muted)
for x,tag in [(567,'measured'),(725,'released'),(857,'wetted')]:
    mark(x,34,tag)
    label(x+15,39,tag.capitalize(),15,600)
draw('rect',x=562,y=52,width=20,height=13,fill='#deebe5')
label(592,64,'Allowed error about the measured value',14,400,muted)
for start,speed in ((74,6),(605,4)):
    label(start,100,f'{speed} m/s',20,700)
    def y(q):
        return 397-236*q
    for j in range(7):
        h=y(j*.2)
        rule(start,h,start+448,h)
        label(start-10,h+5,f'{j*.2:.1f}',14,400,muted,'end')
    for j,k in enumerate(bins):
        x=start+(j+.5)*89.6
        label(x,422,['0–.2','.2–.4','.4–.6','.6–.8','.8–1'][j],14,400,muted,'middle')
        for tag,offset in (('released',0),('wetted',19)):
            rec,=[r for r in rows if r['case']==str(speed)+'11' and r['quantity']==k and r['law']==tag]
            if not offset:
                value=float(rec['target'])
                tol=float(rec['tolerance'])
                draw('rect',x=x-33,y=y(value+tol),width=66,height=472*tol,fill='#deebe5')
                mark(x-19,y(value),'measured')
            mark(x+offset,y(float(rec['finest'])),tag,236*float(rec['withGrading']))
    rule(start,397,start+448,397,muted)
label(550,463,'Time intervals in Ut/R     •     Whiskers show estimated numerical uncertainty including grading.',15,400,muted,'middle')
file=root/'z1-force.svg'
ET.ElementTree(svg).write(file,encoding='utf-8',xml_declaration=True)
assert len(ET.parse(file).findall('.//{*}polygon'))==11  # The legend has another measured diamond.
