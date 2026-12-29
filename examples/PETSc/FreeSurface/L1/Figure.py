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
