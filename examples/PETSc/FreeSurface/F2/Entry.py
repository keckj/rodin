# Distributed under the Boost Software License, Version 1.0.
"""Run a prescribed approach and save the complete impulse history."""
import csv
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

node,cpu = map(int,Path("slot").read_text().split())
assert os.sched_getaffinity(0)=={cpu}
Path("ready").write_text(f"{node} {cpu}\n")
started = time.monotonic()
root = Path(os.environ["Q1"])
base = "examples/PETSc/FreeSurface"
sys.path.insert(0,str(root/"src"/base/"F1"))
case,method,n,k,*extra = sys.argv[1:]
n,k = int(n),int(k)
dt = 1/(k*n)
cap = case in ("cap","tank")
gap = .125 if cap else .25
end = .1875 if cap else .5

def approach():
    assert cap
    step = 1/n
    # S2's wall support goes to the first radial midpoint.
    line = f"{gap} 10 early .0262 10 90 0 {step} {2*step} 3 {end} {dt} 35 0\n"
    Path("input").write_text(line)
    env = dict(os.environ,LD_LIBRARY_PATH=os.environ["FOLD_LIBS"])
    program = "FoldExtended" if extra==["extended"] else "FoldApproach"
    with subprocess.Popen([root/"build"/base/program],env=env,stdin=subprocess.PIPE,text=True) as proc:
        print("Approach",proc.pid,flush=True)
        proc.communicate(line)
        assert proc.returncode==0
    history = []
    total = 0.
    for row in csv.DictReader(open("trace.csv")):
        x = {name:float(v) for name,v in row.items()}
        total += x["lift"]
        history.append(dict(time=x["t"],impulse=x["lift"],cumulative=total,volume=abs(x["dm"]),
            momentum=max(abs(x["dx"]),abs(x["dz"])),ledger=abs(x["dE"]),over=x["over"],
            projection=x["lossP"]+x["lossF"],mixing=x["mixStep"],pressure_loss=x["lossP"],
            film_loss=x["lossF"],pull=x["pull"],wet=x["wet"],loaded=x["loaded"]))
    return history

try:
    if method=="s2":
        history = approach()
    else:
        if case in ("cut","glide"):
            from Cut import simulate
        elif case in ("ram","gate","harmonic"):
            from Controls import simulate
            gap = end = 1.
        elif case in ("A","V2"):
            from Shot import simulate
            gap = end = .030*(21.32 if case=="V2" else 16.35)/.0262
        elif case=="tow":
            from Tow import simulate
            gap = end = 10.
        elif case=="early":
            from Early import simulate
            gap = end = .03
        elif case=="drop":
            from Nose import simulate
            gap = end = (2*int(extra[0])+1)/5
        elif case=="tank":
            from Cap import simulate
        elif case=="window":
            from Window import simulate
        elif case in ("fold","crease"):
            from Fold import simulate
            gap,end = .5,1.
        elif case=="solid":
            from Step import simulate
            gap = end = k*1.e-6*10/.0262
        else:
            from Fraction import simulate
        history = simulate(case,method,n,k,gap,end,*extra)
    with open("history.csv","w") as f:
        writer = csv.DictWriter(f,history[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(history)
    pre = [r for r in history if r["time"]<=gap+1.e-12]
    assert abs(pre[-1]["time"]-gap)<1.e-12 and abs(history[-1]["time"]-end)<1.e-12
    print("summary",case,method,n,k,"early",pre[-1]["cumulative"],"total",history[-1]["cumulative"])
    print("maxima", {key:max(abs(x[key]) for x in history) for key in ("ledger","momentum","volume","over")})
finally:
    elapsed = time.monotonic()-started
    usage = [resource.getrusage(scope) for scope in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN)]
    charge = sum(a.ru_utime+a.ru_stime for a in usage)
    with open("worker","w") as f:
        print(elapsed,charge,os.sched_getaffinity(0)=={cpu},file=f)
