# Distributed under the Boost Software License, Version 1.0.
"""Plot fifth-interval averages for the verification report."""
from pathlib import Path
import csv
import os
import shutil
import xml.etree.ElementTree as ET

with open("l1-steep.csv") as f:
    data=list(csv.DictReader(f))

def series(batch,run,key):
    rows=[r for r in data if r["batch"]==batch and r["run"]==run
          and abs(float(r["end_tU_R"])-float(r["start_tU_R"])-.2)<1.e-6]
    assert len(rows)==5
    return [float(r[key]) for r in rows]

values=[
    series("finalV","steep_.05_400_2_35_0_8","measured_mean_CF"),
    series("verticalD","steep_.06667_200_1_3_0_4","computed_mean_CF"),
    series("finalV","steep_.05_400_2_35_0_8","computed_mean_CF")]
colors=["#173456","#c88142","#00837a"]
labels=["Experiment","Early calculation (P3)","Slip with release at equator (P13)"]
svg=ET.Element("svg",xmlns="http://www.w3.org/2000/svg",viewBox="0 0 960 470",width="960",height="470")
ET.SubElement(svg,"title").text="Mean force coefficient in successive fifths of the first radius of vertical travel time"
def label(x,y,content,size=16,align="start",color="#18354b",weight="400"):
    node=ET.SubElement(svg,"text",x=str(x),y=str(y),fill=color,
                       **{"font-family":"DejaVu Sans, sans-serif","text-anchor":align,"font-size":str(size),"font-weight":weight})
    node.text=content
def rect(x,y,w,h,color):
    ET.SubElement(svg,"rect",x=str(x),y=str(y),width=str(w),height=str(h),fill=color)
rect(0,0,960,470,"#ffffff")
label(38,39,"Vertical entry at 4 m/s",25,weight="700")
label(38,67,"Mean force coefficient over each interval of scaled time",17)
for j,x in enumerate([45,265,562]):
    rect(x,91,16,16,colors[j])
    label(x+25,105,labels[j],16)
for j in range(6):
    y=390-50*j
    rect(76,y,854,1,"#d1dce4")
    label(64,y+5,f"{j/5:.1f}",15,"end")
for j in range(5):
    x=161+171*j
    for i,vals in enumerate(values):
        h=250*vals[j]
        rect(x+37*(i-1)-16,390-h,32,h,colors[i])
    label(x,416,f"{j/5:.1f} – {(j+1)/5:.1f}",15,"middle")
label(503,451,"Scaled time   t U₀ / R",17,"middle")
ET.ElementTree(svg).write("l1-vertical.svg",encoding="utf-8",xml_declaration=True)
ET.parse("l1-vertical.svg")
shutil.copy2("l1-vertical.svg",os.environ["STORE"])
print("Fifth means",values)

# Compare the two water calculations at the same physical time.
def series_rows(file):
    with open(file) as f:
        return list(csv.DictReader(f))

svg=ET.Element("svg",xmlns="http://www.w3.org/2000/svg",viewBox="0 0 1060 760",width="1060",height="760")
ET.SubElement(svg,"title").text="Horizontal speed and penetration at the same elapsed time for W2 and W4"
def line(x1,y1,x2,y2,color,width=1,dash="none"):
    if dash=="none":
        rect(x1 if x1!=x2 else x1-width/2,y1 if y1!=y2 else y1-width/2,x2-x1 or width,y2-y1 or width,color)
        return
    on,off=map(int,dash.split(","))
    length=max(x2-x1,y2-y1)
    for k in range(0,int(length),on+off):
        hi=min(length,k+on)
        if x1==x2:
            line(x1,y1+k,x2,y1+hi,color,width)
        else:
            line(x1+k,y1,x1+hi,y2,color,width)
def draw(points,color):
    outline=[(x,y-1.9) for x,y in points]+[(x,y+1.9) for x,y in reversed(points)]
    ET.SubElement(svg,"polygon",points=" ".join(f"{x:.2f},{y:.2f}" for x,y in outline),fill=color)
    x,y=points[-1]
    ET.SubElement(svg,"circle",cx=str(x),cy=str(y),r="5",fill=color)

rect(0,0,1060,760,"white")
label(38,42,"Where the extra braking occurs",28,weight="700")
label(38,73,"From first touch to the first upward return of the sphere bottom to the still plane",17)
for x,col,title in [(42,colors[0],"E1 fitted surface"),(289,colors[2],"L1 captured surface"),(567,colors[1],"Measured exit component")]:
    line(x,109,x+35,109,col,3,"6,5" if col==colors[1] else "none")
    label(x+46,115,title,16)
rect(864,98,27,19,"#e2f4ee")
label(901,114,"After E1 exit",16)
for j,case in enumerate(("W2","W4")):
    row=next(r for r in series_rows("l1-frozen.csv") if r["case"]==case and r["h_R"]=="0.03333" and r["dt_U_R"]=="0.005")
    e1=next(r for r in series_rows("e1-frozen.csv") if r["case"]==case)
    old=series_rows(Path("frozen")/e1["run"]/"history.csv")
    new=series_rows(Path("runs")/row["batch"]/(row["run"]+".csv"))
    u=float(e1["input_m_s"])
    end1,end2=map(float,(row["E1_time_ms"],row["time_ms"]))
    left=89+j*516
    right=left+413
    maxt=(2.25,4)[j]
    label(left,160,case,22,weight="700")
    def x(t):
        return left+(right-left)*t/maxt
    for level in range(2):
        top=211+266*level
        bottom=top+180
        if level==0:
            low,high=(50,60) if j==0 else (36,60)
            ticks=[50,52,54,56,58,60] if j==0 else [36,42,48,54,60]
            title="Horizontal velocity (m/s)"
        else:
            low,high=1,0
            ticks=[0,.25,.5,.75,1]
            title="Bottom depth (radii, positive down)"
        def y(v):
            return bottom-180*(v-low)/(high-low)
        label(left,top-16,title,16)
        rect(x(end1),top,x(end2)-x(end1),180,"#e2f4ee")
        for tick in ticks:
            line(left,y(tick),right,y(tick),"#d5e0e5")
            label(left-12,y(tick)+5,str(tick),14,"end")
        for k in range(5):
            tick=k*(.5 if j==0 else 1)
            line(x(tick),bottom,x(tick),bottom+5,"#798e9b")
            label(x(tick),bottom+23,f"{tick:g}",14,"middle")
        line(x(end1),top,x(end1),bottom,"#627786",1,"3,4")
        if not level:
            v=float(row["measured_vx_m_s"])
            line(left,y(v),right,y(v),colors[1],2.5,"6,5")
        a=[(x(float(r["time"])*1000),y(1-float(r["z"])/.0035 if level else float(r["vx"])))
            for r in old[::4] if float(r["time"])*1000<end1]
        b=[a[0]]+[(x(float(r["t"])*3.5/u),y(1-float(r["z"]) if level else float(r["vx"])*u))
            for r in new[::10] if float(r["t"])*3.5/u<end2]
        draw(a+[(x(end1),y(0 if level else float(row["E1_vx_m_s"])))],colors[0])
        draw(b+[(x(end2),y(0 if level else float(row["vx_m_s"])))],colors[2])
    label((left+right)/2,709,"Elapsed time (ms)",16,"middle")
label(38,745,"Dashed horizontal lines show speeds inferred from measured exit speed and angle. They carry no timing information.",14)
ET.ElementTree(svg).write("l1-paths.svg",encoding="utf-8",xml_declaration=True)
ET.parse("l1-paths.svg")
shutil.copy2("l1-paths.svg",os.environ["STORE"])

