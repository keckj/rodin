# Distributed under the Boost Software License, Version 1.0.
"""Compare published accelerometry with the existing vertical histories."""
import csv
import math
import os
from pathlib import Path
import shutil

R, U, M = .02223, 4., .578
scale = M*9.81/(.5*1000*math.pi*R**2*U**2)
with open("V4_rigid_R2223.csv") as f:
    series = list(csv.reader(f))[1:]
data = [(float(t)*U/R,float(a)*scale) for t,a,_ in series]
assert data[0][0]==0 and data[-1][0]>1
assert all(x[0]<y[0] for x,y in zip(data,data[1:]))
print("Measured mean record peak",max(a for t,a in data if t<=1))
with open("l1-steep.csv","w") as f:
    out=csv.writer(f,lineterminator="\n")
    out.writerow(["batch","run","start_tU_R","end_tU_R","measured_mean_CF","computed_mean_CF","difference_pct","normal_past45_rhoR3U"])
    for path in sorted(Path("runs").glob("*/steep*.csv")):
        with path.open() as stream:
            rows=list(csv.DictReader(stream))
        step=float(rows[0]["t"])
        for lo,hi in [(i/5,(i+1)/5) for i in range(5)]+[(.5,1),(0,1)]:
            force=0
            for (p,a),(q,b) in zip(data,data[1:]):
                x,y=max(p,lo),min(q,hi)
                if y>x:
                    force+=(y-x)*(a+(b-a)*((x+y)/2-p)/(q-p))
            part=rows[round(lo/step):round(hi/step)]
            simulated=sum(float(a["lift"]) for a in part)*2/math.pi
            steep=sum(float(a["steep"]) for a in part)
            result=[path.parent.name,path.stem,lo,hi,force/(hi-lo),simulated/(hi-lo),100*(simulated/force-1),steep]
            out.writerow(result)
            if path.parent.name.startswith(os.getenv("BATCH","boundsM")) and lo==.5 and "suction" in rows[0]:
                print(path.stem,*(round(a,6) for a in result[5:]),round(sum(float(a["suction"]) for a in part)*2/math.pi/(hi-lo),6))
shutil.copy2("l1-steep.csv",os.environ["STORE"])
shutil.copy2("V4_rigid_R2223.csv",os.environ["STORE"])

