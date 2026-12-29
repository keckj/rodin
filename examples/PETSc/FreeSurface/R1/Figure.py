# Distributed under the Boost Software License, Version 1.0.
"""Force-depth comparison and angular load estimates on the planned grid."""
from collections import defaultdict
import csv
from html import escape
from pathlib import Path
import shutil
import numpy as np
from Campaign import archive


def read(key):
    with open(f"out/r1-{key}.csv") as stream:
        return list(csv.DictReader(stream))


colors = ["#005f73","#d15a21","#6d54a0","#2d7950"]
ink = "#142e43"
ref = {r["source"]:[float(v) for v in list(r.values())[1:-1]] for r in read("reference")}
data = defaultdict(list)
for r in read("bins"):
    data[r["run"]].append(r)
press = defaultdict(list)
for r in read("pressure"):
    if r["depth_lo"]=="0.8" and r["polar_hi_deg"] and float(r["polar_hi_deg"])<=90:
        press[r["run"],r["part"]].append(float(r["Cp"]))

svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1150" height="800" viewBox="0 0 1150 800">',
       '<title>Late entry force stays above the vertical references</title>',
       '<rect width="1150" height="800" fill="#ffffff"/>']


def line(x,y,u,v,c,width=1,dash=""):
    if dash:
        for i in np.arange(x,u,8):
            line(i,y,min(u,i+5),v,c,width)
    elif v==y:
        svg.append(f'<rect x="{x}" y="{y-width/2}" width="{u-x}" height="{width}" fill="{c}"/>')
    else:
        svg.append(f'<path fill="none" stroke="{c}" stroke-width="{width}" d="M {x} {y} L {u} {v}"/>')


def label(x,y,t,size=14,w=400,a="start",c=ink):
    svg.append(f'<text x="{x}" y="{y}" text-anchor="{a}" font-family="DejaVu Sans,sans-serif" '
               f'font-size="{size}" font-weight="{w}" fill="{c}">{escape(t)}</text>')


def axes(x,y,title,step,n,labels):
    width, height = 300, 204
    label(x,y-16,title,17,600)
    Y = lambda t: y+height-height*t/(n*step)
    X = lambda i: x+width*i/len(labels)
    for j in range(n+1):
        a = j*step
        line(x,Y(a),x+width,Y(a),"#ccdbe1" if j else ink)
        label(x-10,Y(a)+5,f"{a:g}",13,400,"end")
    for j,a in enumerate(labels):
        label(X(j+.5),Y(0)+21,a,12,400,"middle")
    def draw(series,index):
        assert len(series)==len(labels)
        for i,v in enumerate(series):
            if v<0 or v>n*step:
                raise ValueError((title,i,v))
            left,right = X(i)+3,X(i+1)-3
            line(left,Y(v),right,Y(v),colors[index],3 if index<2 else 2.5,"5 2" if index==3 else "")
            if i:
                line(X(i)-3,Y(series[i-1]),left,Y(v),colors[index],1)
    return draw


def legend(x,y,index,t):
    line(x,y-5,x+30,y-5,colors[index],3,"5 2" if index==3 else "")
    label(x+38,y,t,14)


def series(angle,method,key):
    return [float(r[key]) for r in data[f"steep-{method}-{angle}-0.1-200"]]


label(32,40,"Force through the first radius of entry",25,700)
label(32,69,"Depth intervals of 0.2 R, labelled at their centres. Forces are divided by ½ρV²πR². Pitch 0.10 R, 200 steps.",15)
legend(32,102,0,"Donor")
legend(174,102,1,"Central")
legend(316,102,2,"Vertical sphere model  /  literal Miloh at 60°")
legend(737,102,3,"Rigid drops at 6 m/s  /  half Miloh at 60°")
for x,angle,component,title,model,other in (
    (65,90,"L","Vertical drag","sphere","rigid6"),
    (438,60,"B","60° backward force","oblique_B","half_B"),
    (811,60,"L","60° upward force","oblique_L","half_L")):
    draw = axes(x,151,title,.2,6,["0.1","0.3","0.5","0.7","0.9"])
    draw(series(angle,"base",component),0)
    draw(series(angle,"central",component),1)
    draw(ref[model],2)
    draw(ref[other],3)

label(32,428,"Normal pressure in the last fifth of a radius",25,700)
label(32,456,"Each line spans a 10° band measured from the downward pole. Cₚ uses the entire band area, including dry portions.",15)
ch = [(65,90,"all","Vertical"),(438,60,"front","60° front half"),(811,60,"rear","60° rear half")]
peak = max(max(press[f"steep-{m}-{a}-0.1-200",p]) for x,a,p,t in ch for m in ("base","central"))
step = max(.5, np.ceil(peak)/4)
for x,angle,part,title in ch:
    draw = axes(x,505,title,step,4,[str(i)+"°" for i in range(5,90,10)])
    for i,method in enumerate(("base","central")):
        draw(press[f"steep-{method}-{angle}-0.1-200",part],i)
label(32,772,"Pressure is inferred from calculated normal impulses. Miloh gives a plane-surface model with an ambiguous scale.",14)
svg.append("</svg>")
dest = Path("out/r1-force.svg")
dest.write_text("\n".join(svg)+"\n")
shutil.copyfile(dest,archive/dest.name)
