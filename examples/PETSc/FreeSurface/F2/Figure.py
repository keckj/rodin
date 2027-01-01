# Distributed under the Boost Software License, Version 1.0.
"""Plain SVG from the same unrounded histories and fifths as the tables."""
import numpy as np
from xml.sax.saxutils import escape

def figure(out,curves,bins,traces,v2):
    ink = "#142f42"
    teal = "#00766f"
    fire = "#b54927"
    purple = "#6751a6"
    muted = "#4a6171"
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="1620" viewBox="0 0 1180 1620">',
             '<title>F2 water contact and validation</title>',
             '<rect width="1180" height="824" fill="white"/>',
             '<g font-family="DejaVu Sans, sans-serif">']
    def label(x,y,msg,size=15,color=ink,anchor="start",weight=400):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{weight}" font-size="{size}" fill="{color}">{escape(str(msg))}</text>')
    def line(x1,y1,x2,y2,color="#d4dee3",width=1):
        parts.append(f'<path d="M{x1:.2f} {y1:.2f} L{x2:.2f} {y2:.2f}" fill="none" stroke="{color}" stroke-width="{width}"/>')
    def key(x,y,msg,color):
        line(x,y-5,x+22,y-5,color,3)
        label(x+28,y,msg,14,color)
    def axes(left,top,title,xticks,yticks,caption):
        w,h = 456,205
        label(left,top-59,title,18,ink,weight=700)
        def X(x):
            return left+w*(x-xticks[0])/(xticks[-1]-xticks[0])
        def Y(y):
            return top+h-h*(y-yticks[0])/(yticks[-1]-yticks[0])
        for y in yticks:
            line(left,Y(y),left+w,Y(y))
            label(left-10,Y(y)+5,f"{y:g}",13,muted,"end")
        for x in xticks:
            line(X(x),top+h,X(x),top+h+5,muted)
            label(X(x),top+h+24,f"{x:g}",13,muted,"middle")
        line(left,top+h,left+w,top+h,muted)
        label(left+w/2,top+h+48,caption,14,muted,"middle")
        def draw(x,y,col,dots=False,width=2.5):
            points = [(X(a),Y(b)) for a,b in zip(x,y)]
            points = [(a,b) for a,b in points if left-1.e-7<=a<=left+w+1.e-7]
            path = " ".join(f"{a:.2f},{b:.2f}" for a,b in points)
            parts.append(f'<polyline points="{path}" stroke="{col}" fill="none" stroke-width="{width}" stroke-linejoin="round"/>')
            if dots:
                for a,b in points:
                    parts.append(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="3.6" fill="{col}"/>')
        return draw
    label(50,43,"F2   /   Water contact and the folded ball",27,ink,weight=700)
    label(50,72,"One liquid fraction per tetrahedron. Pressure acts on a whole wall face.",16,muted)
    line(50,92,1130,92,ink,1.4)
    plot = axes(91,184,"A   Column impulse before contact",[8,16,32,48,64],[0,.04,.08,.12,.16],"Cells per column length   ·   Δt/h = 1/32")
    key(91,154,"Any touch",fire)
    key(235,154,"Centroid",purple)
    key(374,154,"Full cell",teal)
    for rule,col in [("touch",fire),("centroid",purple),("full",teal)]:
        data = curves["column_ls_"+rule+"_0.5_0",32]
        n = sorted(data)
        plot(n,[data[i][0]["early"] for i in n],col,True)
    plot = axes(660,184,"B   Cap impulse through first entry",[.1,.125,.15,.175,.1875],[0,.02,.04,.06,.08,.1],"Time in R/U   ·   contact at 0.125")
    key(660,154,"Full, n = 16",purple)
    key(812,154,"Full, n = 96",teal)
    key(972,154,"S2, n = 96",fire)
    for tag,n,col in [("S2",96,fire),("cap_full",16,purple),("cap_full",96,teal)]:
        _,a = curves[tag,8][n]
        plot(a["time"],a["cumulative"],col)
    plot = axes(91,553,"C   Sharp cap at 6 m/s",[.1,.5,1,1.5,2,2.5],[0,.25,.5,.75,1,1.25],"Midpoint of each fifth in tU/R")
    key(91,523,"Measured L and allowed error",ink)
    key(375,523,"F2 full",teal)
    b = [v for v in bins if v["U"]==6]
    for r in b:
        x = r["right"]-.1
        plot([x,x],[r["measured"]-r["band"],r["measured"]+r["band"]],"#b8c6ce",False,7)
    for k,color in [("measured",ink),("computed",teal)]:
        plot([r["right"]-.1 for r in b],[r[k] for r in b],color,True)
    pair = [r for r in traces if r["run"].startswith("runs/split/A-prism-4-25-0.05-4-")]
    assert pair
    plot = axes(660,553,"D   Shot A ratios, N4, 0.05 R, 25 μs",[0,5,10,15,20,25,30],[-1,-.5,0,.5,1],"Time from launch in ms   ·   values along the path")
    key(660,523,"F2 horizontal",teal)
    key(841,523,"F2 upward",purple)
    key(1001,523,"S3",muted)
    for k,color in [("en3",muted),("et3",muted),("et",teal),("en",purple)]:
        plot([v["ms"] for v in pair],[v[k] for v in pair],color,width=1.6 if color==muted else 2.7)
    from Section import draw
    line(50,836,1130,836,ink,1.3)
    for n,left,code in [(4,91,"E"),(6,660,"F")]:
        r, = [r for r in v2 if r["mesh"]==n and r["h"]==.0625 and r["dt_us"]==25 and r["eligible"]]
        draw(parts,label,r["run"],int(r["fold_step"])+20,left,919,code)
    key(91,1220,"Reversed skin",fire)
    key(287,1220,"Other skin",ink)
    key(448,1220,"Water","#52aabb")
    key(579,1220,"Ray through reversed face",purple)
    key(880,1220,"Still water level",muted)
    line(50,1248,1130,1248,ink,1.3)
    label(91,1287,"G   First three-hit ray in V2",18,ink,weight=700)
    key(91,1317,"N4",teal)
    key(187,1317,"N6",fire)
    label(328,1317,"Time from launch in ms",14,muted)
    def dot(x,y,c,size=5):
        parts.append(f'<circle cx="{x}" cy="{y}" r="{size}" fill="{c}" stroke="white" stroke-width="1"/>')
    def tx(ms):
        return 246+(ms-3.75)*180
    for t in (3.75,4,4.5,5,5.25):
        line(tx(t),1345,tx(t),1550)
        label(tx(t),1571,f"{t:g}",13,muted,"middle")
    selected = {(r["mesh"],r["h"],r["dt_us"]):r for r in v2 if r["eligible"]}
    assert len(selected)==8
    for i,(h,k) in enumerate([(.0625,50),(.0625,25),(.05,50),(.05,25)]):
        y = 1368+51*i
        label(91,y+5,f"{h:g} R  /  {k} μs",14,ink)
        a = selected[4,h,k]["fold_ms"]
        b = selected[6,h,k]["fold_ms"]
        line(tx(a),y-6,tx(b),y+6,"#859aa5",2)
        dot(tx(a),y-6,teal)
        dot(tx(b),y+6,fire)
        label(tx(a)+9,y-2,f"{a:.3f}",12,teal)
        label(tx(b)-9,y+10,f"{b:.3f}",12,fire,"end")
    plot = axes(660,1345,"H   V2 ratios from the optical fit",[.4,.45,.5,.55,.6,.65,.7],
                [.46,.50,.54,.58,.62,.66],"Horizontal ratio   ·   upward ratio on vertical axis")
    key(660,1317,"N4",teal)
    key(761,1317,"N6",fire)
    key(860,1317,"Measured and bounds",ink)
    def px(x):
        return 660+456*(x-.4)/.3
    def py(y):
        return 1550-205*(y-.46)/.20
    parts.append(f'<rect x="{px(.439)}" y="{py(.650)}" width="{px(.517)-px(.439)}" height="{py(.533)-py(.650)}" stroke="{ink}" fill="#dbe8f0" fill-opacity=".72"/>')
    dot(px(.475),py(.573),ink,5.5)
    for r in selected.values():
        dot(px(r["et"]),py(r["en"]),teal if r["mesh"]==4 else fire)
    parts.append("</g></svg>")
    (out/"f2-force.svg").write_text("\n".join(parts)+"\n")
