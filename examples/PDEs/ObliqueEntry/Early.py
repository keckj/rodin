# Distributed under the Boost Software License, Version 1.0.
"""Independent disk integration and first failures of the frozen gates."""
from pathlib import Path
import csv
import numpy as np
from numpy.polynomial.legendre import leggauss

def disk(n):
    x,w=leggauss(n)
    s=(x[:,None,None]+1)/2
    a=np.sqrt(3*.0035*10*10.5e-6)*s
    theta=(x[None,:,None]+1)*np.pi/4
    azimuth=(x[None,None,:]+1)*np.pi
    r=a*np.sin(theta)
    b=a*np.cos(theta)
    dx=r*np.cos(azimuth)
    p=1000*((3*.0035*10+60*dx)**2/b-4*30**2*b)/(3*np.pi*.0035)
    measure=s*w[:,None,None]*np.pi/4*w[None,:,None]*np.pi*w[None,None,:]*r*b
    return np.array([(p*dx/.0035*measure).sum(),(p*measure).sum()])

def budget(a):
    keep=(abs(a["dm"])<=.005)&(abs(a["dx"])<=.02)&(abs(a["dz"])<=.02)&(abs(a["de"])<=.02)&(a["slope"]<6)&(a["residual"]<=1e-7)
    before=np.logical_and.accumulate(keep)
    good=before&(np.hypot(a["dx"],a["dz"])<=.10*np.hypot(a["B"],a["L"]))&(abs(a["de"])<=.15*a["absWork"])&(a["absWork"]>0)
    return int(before.sum()),np.flatnonzero(good)

def rows():
    for phase in ["early","moving"]:
        for path in sorted(Path("runs",phase).glob("*/history.csv")):
            name=path.parent.name
            a=np.genfromtxt(path,delimiter=",",names=True)
            end=a[-1]
            isdisk=name.startswith("E1")
            args=(path.parent/"args").read_text().split()
            ref=1.225/.03 if isdisk else 2/np.pi/.2
            k,good=budget(a)
            B,L=end["B"]*ref,end["L"]*ref
            band=(abs(B-.10584)<=.30*.10584 and abs(L-1.47)<=.20*1.47) if isdisk else abs(L-(.9381 if name.startswith("Z2") else .9204))<=.08
            yield dict(run=name,h=args[3],dt=args[1],width=args[5],order=args[8] if len(args)>8 else 0,steps=len(a),B=B,L=L,forcePass=band,firstFail=a["t"][k] if k<len(a) else "",lastAbsolute=a["t"][k-1] if k else 0,lastAll=a["t"][good[-1]] if len(good) else 0,relMomentum=np.hypot(end["dx"],end["dz"])/np.hypot(end["B"],end["L"]),relEnergy=end["de"]/end["absWork"],**{q:end[q] for q in ["dm","dx","dz","de","work","E","kick","pressure","trace","geometry","dofs"]},**{"max"+q:max(abs(a[q])) for q in ["dm","dx","dz","de","residual","slope"]},**{f"L{t}":a["L"][np.argmin(abs(a["t"]-t))]*2/np.pi/t for t in [.01,.02,.05,.1] if not isdisk})

if __name__=="__main__":
    for n in [24,48,96]:
        print(n,disk(n))
        assert np.allclose(disk(n),[.10584,1.47],rtol=0,atol=1e-11)
    records=list(rows())
    with open("out/z6-early.csv","w") as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in records for k in row)),lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    for r in records:
        print(r["run"],*[round(float(r[k]),6) for k in ["B","L","firstFail","lastAbsolute","lastAll","relMomentum","relEnergy","de","maxresidual"]])
