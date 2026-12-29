# Distributed under the Boost Software License, Version 1.0.
"""Integrate measured accelerations and the independent prescribed sphere model."""
import csv
import math
import os
from pathlib import Path
import shutil

def records(path):
    with open(path) as stream:
        return list(csv.reader(stream))[1:]

def means(points):
    assert points[0][0] == 0 and points[-1][0] >= 1
    assert all(t < s for (t,_),(s,_) in zip(points,points[1:]))
    for lo,hi in [(i/5,(i+1)/5) for i in range(5)] + [(0,1),(.5,1)]:
        area = 0
        for (t,a),(s,b) in zip(points, points[1:]):
            x,y = max(t,lo), min(s,hi)
            if y > x:
                area += (y-x)*(a+(b-a)*((x+y)/2-t)/(s-t))
        yield area/(hi-lo)

def references():
    for speed in [4,6]:
        scale = .578*9.81/(500*math.pi*.02223**2*speed**2)
        points = [(float(t)*speed/.02223,float(a)*scale)
                  for t,a,_ in records(f"V{speed}_rigid_R2223.csv")]
        yield ("steep" if speed == 4 else "drop6"), list(means(points))
    points = [(float(t),float(a)) for t,a in records("shiffman_corrected_dmdx.csv")]
    yield "fixed6", list(means(points))

if __name__ == "__main__":
    for key,ref in references():
        print(key,ref)
    with open("prior.csv") as f:
        data = list(csv.DictReader(f))
    out = Path("v1-prior.csv")
    keys = "batch case binary scheme skin h_R dr_R dt_U_R outer_R status event vx_m_s CF_mean_peak CF_late CF_integral".split()
    with out.open("w") as stream:
        rows = csv.DictWriter(stream,keys,extrasaction="ignore",lineterminator="\n")
        rows.writeheader()
        for row in data:
            if row["case"] in ("W2","W4","steep"):
                rows.writerow(row)
                if row["case"] != "steep" or float(row["CF_late"] or 1) <= .34:
                    print(*(row[k] for k in keys))
    shutil.copy2(out,os.environ["STORE"])
