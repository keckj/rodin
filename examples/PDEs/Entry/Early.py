# Distributed under the Boost Software License, Version 1.0.
"""Independent integrals for early and static tests."""
from pathlib import Path
import math
import csv
import os
import numpy as np

root = Path(os.environ["Z1"])
def read(p):
    return np.atleast_1d(np.genfromtxt(p, delimiter=",", names=True))


def order(v):
    return ' '.join(f'{math.log2(abs(i/j)):.2f}' for i,j in zip(v,v[1:]))


def report():
    x,y = np.loadtxt('r1-ref/shiffman_corrected_dmdx.csv',delimiter=',',skiprows=1).T
    ends = (.005,.01,.02,.05,.1,.2)
    print("Cumulative means on", *ends)
    print("Wagner",*[round(8*math.sqrt(3*t)/math.pi,6) for t in ends])
    def ss(t):
        grid = np.r_[x[x<t],t]
        val = np.interp(grid,x,y)
        return np.dot(np.diff(grid),val[:-1]+val[1:])/(2*t)
    print("SS",*[round(ss(t),6) for t in ends])
    for path in sorted(Path('runs').glob('earlyB-*')):
        a = read(path/'history.csv')
        cf = np.interp(ends,np.r_[0,a['t']],np.r_[0,a['J'].cumsum()])*2/np.pi/ends
        print(path.name,len(a),*[round(v,6) for v in cf], "proj mix removed",
              *[f"{a[k].sum():.6g}" for k in ('projection','mixing','removed')])
    for n,steps in ((320,8000),(640,4000),(640,8000)):
        path=Path(f'runs/fine-600-{n}-{steps}-6-water-{n}-0.1/history.csv')
        if not path.exists():
            continue
        a=read(path)
        cf=np.interp(ends,np.r_[0,a['t']],np.r_[0,a['J'].cumsum()])*2/np.pi/ends
        print('Follow-up',n,steps,*[f'{v:.6f}' for v in cf])
    logs = root/'logs'
    errors = {}
    for line in (logs/'remesh.txt').read_text().splitlines():
        if line.startswith("layer "):
            key = tuple(line.split()[2:4])
            errors.setdefault(key,[]).append(float(line.split()[-1]))
    for line in (logs/'mass.txt').read_text().splitlines():
        errors.setdefault('mass'+line.split()[2],[]).append(float(line.split()[-2]))
    for n in (40,80,160,320):
        a = read(logs/f'rest{n}.csv')
        errors.setdefault("maxSpeed",[]).append(max(a['umax']))
        errors.setdefault("restForce",[]).append(a['J'].sum()/a['t'][-1]-2*math.pi/3*.02223*9.81/16)
    for k,v in errors.items():
        print(k,*[f'{s:.6g}' for s in v],order(v))


report()
