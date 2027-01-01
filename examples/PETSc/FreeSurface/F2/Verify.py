# Distributed under the Boost Software License, Version 1.0.
"""Independent reductions of the primary scores. Use in fresh node scratch."""
from collections import Counter
import csv
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from Report import read,write

def rows(name):
    with open(f"report/f2-{name}.csv") as f:
        return list(csv.DictReader(f))

def close(x,y,tol=1.e-10):
    assert np.max(abs(np.array(x,float)-np.array(y,float)))<tol,(x,y)

def verify_v2():
    speed = 21.32
    up = speed*np.sin(np.deg2rad(31.91))
    right = speed*np.cos(np.deg2rad(31.91))
    t0 = (np.sqrt(up*up+.004*9.81)-up)*1000/9.81
    g = t0+np.arange(16.,28.01,.5)
    weights = (g-g.mean())/np.sum((g-g.mean())**2)
    for r in rows("V2"):
        if not r.get("steps"):continue
        p = Path(r["run"])
        a = read(p/("history.csv" if (p/"history.csv").exists() else "partial.csv"))
        dt = int(r["dt_us"])*.001
        ms = dt*np.arange(1,len(a["ms"])+1)
        close(a["ms"],ms)
        close(r["tangent_ms"],t0)
        mass = a["bodyMass"][0]
        vx = right-speed*a["brake"]/mass
        vz = -up-9.81*.001*ms+speed*np.cumsum(a["impulse"])/mass
        close(vx,a["vx"],1.e-7)
        close(vz,a["vz"],1.e-7)
        # Film is applied after moving the mesh and centre.
        close(26.2*a["centre_z"],28.2+dt*np.cumsum(vz-2*speed*a["film_z"]/mass),1.e-7)
        close(26.2*a["centre_x"],dt*np.cumsum(vx-2*speed*a["film_x"]/mass),1.e-7)
        close(a["loss"],2*np.cumsum(a["projection"]+a["mixing"]+a["film_loss"]+a["reflection"]),1.e-7)
        close(a["water"]+a["loss"],a["work"],1.e-7)
        assert len(list(p.glob("frame-*.npz")))>=len(ms)+1
        if r["eligible"]=="1":
            assert r["ledger_pass"]=="1" and abs(ms[-1]-30)<1.e-9 and not r["stop"]
            x = np.interp(g,ms,dt*np.cumsum(vx))
            z = np.interp(g,ms,26.2*a["centre_z"])
            close(r["et"],weights@x/right)
            close(r["en"],weights@z/up)
            pts = [s for s in rows("V2-fit") if s["run"]==r["run"]]
            assert len(pts)==25
            close([s["x_s3_mm"] for s in pts],x,1.e-7)
            close([s["z_mm"] for s in pts],z,1.e-7)
    print("V2 histories verified")

def verify():
    table = rows("table")
    assert set(r["run"] for r in table)==set(map(str,Path('runs').glob('*/*')))
    assert len(table)==len({r['run'] for r in table})
    print("attempts",Counter(r["status"] for r in table))
    groups = []
    for node in sorted(set(r['node'] for r in table)):
        group = [r for r in table if r['node']==node]
        local,remote = [sum(int(r[key]) for r in group) for key in ("local_pages","remote_pages")]
        load = [float(r['cpu_fraction']) for r in group if float(r["seconds"])>3]
        group_row = dict(domain=node,workers=len(group),distinct_cores=len({r['cpu'] for r in group}),
                         samples=sum(int(r['samples']) for r in group),misses=sum(int(r['cpu_misses']) for r in group),
                         local=local,remote=remote,local_pct=100*local/(local+remote),median_load=np.median(load))
        for key in ["rotate","split","zfull","efull","dfull","v2"]:
            rates = [float(r["steps_s"]) for r in group if r["batch"]==key and r.get("steps_s")]
            if rates:
                group_row["median_steps_s_"+key] = np.median(rates)
        groups.append(group_row)
        print(group_row)
    assert sum(r['misses'] for r in groups)==0
    write("placement",groups)
    for r in rows("contact"):
        a = read(Path(r["run"])/"history.csv")
        t0 = .125 if "cap" in r["run"] or "tank" in r["run"] else .25
        close(r["early"],a["impulse"][a["time"]<=t0+1.e-12].sum())
        close(r["terminal"],a["impulse"].sum())
    for U in [2,4,6]:
        data = [r for r in rows("z4") if int(r["U"])==U]
        assert len(data)==2*U+1
        hist = read(Path(data[0]["run"])/"history.csv")
        t = hist["time"]
        old = np.r_[0.,t[:-1]]
        body = .537/(1000*.02964**3)
        accel = 9.81*.02964/U**2-np.diff(np.r_[1.,hist["speed"]])/(t-old)
        means = []
        for i,r in enumerate(data):
            width = np.maximum(0,np.minimum(t,(i+1)/5)-np.maximum(old,i/5))
            L = 10*body*(width@accel)/np.pi
            means.append(float(r["measured"]))
            close(r["computed"],L)
            assert abs(L-means[-1])<=max(.08,.2*means[-1])
            assert max(abs(float(r["d_"+k])) for k in ("coarse","fine","step","width"))<=max(.05,.1*means[-1])
        for length in (5,len(data)):
            err = np.mean([float(r['computed']) for r in data[:length]])/np.mean(means[:length])-1
            assert abs(err)<=.15
            print("Z4",U,length,err)
    for r in rows("e1"):
        if not r["run"].startswith("runs/efull/"):continue
        a = read(Path(r['run'])/'history.csv')
        for k,key in (("X","brake"),("Z","lift")):
            impulse = sum(a["pressure"+k]+a["film"+k])*1000*(.0035**3)*10
            close(r[key],impulse/10.5e-6)
        assert r['levels']=='1' and abs(float(r['d_brake']))<.015876 and abs(float(r['d_lift']))<.147
    for r in rows("drag"):
        a = read(Path(r['run'])/'history.csv')
        close(r['drag'],2*sum(a['impulse'][a["time"]>7+1.e-10])/(3*np.pi))
    for r in rows("A"):
        if not r.get("steps"):continue
        p = Path(r["run"])
        a = read(p/("history.csv" if (p/"history.csv").exists() else "partial.csv"))
        theta = np.deg2rad(15.6)
        speed = 16.35
        mass = a['bodyMass'][0]
        normal = speed*np.sin(theta)
        horizontal = speed*np.cos(theta)
        close(a['vx'],horizontal-speed*a["brake"]/mass,1.e-7)
        close(a['vz'],-normal-9.81*a["ms"]*.001+speed*a["cumulative"]/mass,1.e-7)
        close(a['loss'],2*np.cumsum(a["projection"]+a["mixing"]+a["film_loss"]+a["reflection"]),1.e-7)
        if p.parent.name in ("rotate","split"):
            # A nonzero net vertical component proves strictly positive local
            # support even when part of the film impulse opposes pressure.
            assert np.array_equal(a["support"]>0,a["impulse"]!=0),p
        hit = None
        for i in range(len(a["ms"])):
            if a["support"][i]<=0 or a["vz"][i]<=0:continue
            j = i+1
            while j<len(a["ms"]) and a["support"][j]==0:
                j += 1
            if a["ms"][j-1]>=a["ms"][i]+2-1.e-9 and np.any(a["clearance"][i+1:j]>0):
                hit = i
                break
        assert (hit is None)==(r['exit_ms']==''),p
        if r['eligible']=='1':
            close(r['exit_ms'],a["ms"][hit])
            close(r['et'],a['vx'][hit]/horizontal)
            close(r['en'],a['vz'][hit]/normal)
            assert r['ledger_pass']=='1' and len(a["ms"])*int(r['dt_us'])==30000
    if any(r["case"]=="V2" for r in table):
        verify_v2()
    svg = ET.parse("report/f2-force.svg")
    paths = [p for p in svg.iter() if p.tag.endswith("polyline")]
    assert len(paths)>=25 and all(len(p.attrib["points"].split())>=2 for p in paths)
    print("Checks passed")

if __name__=="__main__":
    verify()
