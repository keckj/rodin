# Distributed under the Boost Software License, Version 1.0.
"""Paired experiments. Install the momentum replacement before importing F2 drivers."""
import csv
import os
from pathlib import Path
import resource
import sys
import time

node,cpu = map(int,Path("slot").read_text().split())
assert os.sched_getaffinity(0)=={cpu}
Path("ready").write_text(f"{node} {cpu}\n")
started = time.monotonic()
base = Path(os.environ["Q1"])/"src/examples/PETSc/FreeSurface"
sys.path.extend(str(base/s) for s in ("F2","F1"))
case,rule,n,k,*extra = sys.argv[1:]
n,k = int(n),int(k)
method = "anderson" if case=="solid" else "prism"
gap,end = .25,.5
try:
    import Fraction
    if rule!="donor" or case=="smooth":
        import Momentum
        Momentum.rule = rule
        Fraction.geometric = Momentum.geometric
    if case=="smooth":
        from Smooth import simulate
        gap = end = .25
    elif case=="glide":
        from Cut import simulate
    elif case=="tank":
        from Cap import simulate
        gap,end = .125,.1875
    elif case=="window":
        from Window import simulate
    elif case in ("fold","crease"):
        from Fold import simulate
        gap,end = .5,1.
    elif case=="solid":
        from Step import simulate
        gap = end = k*1.e-6*10/.0262
    elif case=="drop":
        from Nose import simulate
        gap = end = (2*int(extra[0])+1)/5
    elif case=="early":
        from Early import simulate
        gap = end = .03
    elif case=="tow":
        from Tow import simulate
        gap = end = 10.
    elif case in ("A","V2"):
        from Shot import simulate
        gap = end = .030*(21.32 if case=="V2" else 16.35)/.0262
    else:
        raise ValueError(case)
    history = simulate(case,method,n,k,gap,end,*extra)
    with open("history.csv","w") as f:
        writer = csv.DictWriter(f,history[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(history)
    pre = [r for r in history if r["time"]<=gap+1.e-12]
    assert abs(pre[-1]["time"]-gap)<1.e-12 and abs(history[-1]["time"]-end)<1.e-12
    print("summary",case,rule,n,k,"early",pre[-1]["cumulative"],"total",history[-1]["cumulative"])
    print("maxima",{key:max(abs(x[key]) for x in history) for key in ("ledger","momentum","volume","over")})
finally:
    elapsed = time.monotonic()-started
    usage = [resource.getrusage(scope) for scope in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN)]
    charge = sum(a.ru_utime+a.ru_stime for a in usage)
    with open("worker","w") as f:
        print(elapsed,charge,os.sched_getaffinity(0)=={cpu},file=f)
