# Distributed under the Boost Software License, Version 1.0.
"""Check node-local archives and the end-to-end balances with independent normalizations."""
from pathlib import Path
import math
import sys
import shutil
import csv
from Reduce import data,store,save

def verify_files():
    for binary in ("Audit1","Audit2"):
        if Path(binary).exists():
            assert Path(binary).read_bytes() == (store/binary).read_bytes()
    for folder in sorted(Path("runs").iterdir()):
        if not (store/folder).is_dir():
            print("pending",folder)
            continue
        files = [p for p in folder.rglob("*") if p.is_file()]
        for path in files:
            assert path.read_bytes() == (store/path).read_bytes(),path
        print("verified",folder,len(files))
    for name in ("V4_rigid_R2223.csv","V6_rigid_R2223.csv","shiffman_corrected_dmdx.csv",
                 "e1-frozen.csv","e1-accuracy-zones.csv"):
        assert Path(name).read_bytes() == (store/name).read_bytes()

def local_checks():
    for folder in sorted(Path("runs").iterdir()):
        if folder.name == "smoke" or not (store/folder).is_dir():
            continue
        for line in (folder/"inputs").read_text().splitlines():
            name,mode,r,u,angle,m,h,dr,extent,tend,dt,scheme,skin = line.split()
            r,u,angle,m,tend,dt = map(float,(r,u,angle,m,tend,dt))
            status = (folder/(name+".status")).read_text()
            if not status.startswith("done"):
                print("failed attempt",folder,name,status)
                continue
            rows = data(folder/(name+".csv"))
            x,z = math.cos(math.radians(angle)),-math.sin(math.radians(angle))
            if mode=="still":
                x,z = 0,0
            unit = 1000*r**3
            worst = dict(momentum=0,energy=0,split=0,position=0)
            previous_t,previous_z = 0,1
            floor = {36:101325,37:101325,38:0}.get(int(scheme),2325)
            for rec in rows:
                a = {k:float(v) for k,v in rec.items()}
                step = a["t"]-previous_t
                assert step>0 and abs(step-min(dt,tend-previous_t))<1e-10
                worst["position"] = max(worst["position"],abs(a["z"]-previous_z-step*a["vz"]))
                if m:
                    x -= unit*a["drag"]/m
                    z += unit*a["lift"]/m - step*9.81*r/u**2
                    worst["momentum"] = max(worst["momentum"],m/unit*max(abs(x-a["vx"]),abs(z-a["vz"])))
                if not int(skin):
                    worst["split"] = max(worst["split"],abs(a["pressureB"]+a["filmB"]-a["drag"]))
                worst["energy"] = max(worst["energy"],abs(a["work"]-a["projection"]-a["mixing"]-a["energy"]-a["exportK"]))
                assert min(a["minStagePa"],a["minTotalPa"])>=floor-1e-5, (name,a["t"])
                assert a["wallError"] < 1e-10 and a["filmDissipation"] > -1e-10
                if scheme == "40":
                    assert a["film"]==0 and a["filmB"]==0
                if mode=="shot":
                    assert a["t"] == float(rows[-1]["t"]) or -.25<a["z"]<1
                previous_t,previous_z = a["t"],a["z"]
            if mode!="shot":
                assert abs(previous_t-tend)<1e-10
            if mode=="still":
                assert max(float(a["umax"]) for a in rows)<1e-9
                assert max(abs(float(a["dm"])) for a in rows)<1e-10
            for key in ("dm","dx","dz","dE","over"):
                assert max(abs(float(a[key])) for a in rows)<1e-7,(name,key)
            assert max(worst.values())<1e-7,(name,worst)
            yield dict(batch=folder.name,run=name,steps=len(rows),**worst)

def final():
    table = data("v1-table.csv")
    shots = data("v1-shots.csv")
    print("attempts",len(table),"shots",len(shots))
    assert len(shots)==32
    assert len({r["run"] for r in shots})==len(shots)
    for name in ("table","shots","placement","gates","force"):
        path = Path("v1-"+name+".csv")
        assert path.read_bytes()==(store/path).read_bytes()
    checks = data(store/"v1-checks-walls.csv")+data(store/"v1-checks-alternatives.csv")
    known = {(r["batch"],r["run"],r["steps"]) for r in checks}
    assert known=={(r["batch"],r["run"],r["steps"]) for r in table
                   if r["status"]=="done" and r["binary"]=="Audit2"}
    for key in ("momentum","energy","split","position"):
        print("independent",key,max(float(r[key]) for r in checks))
    for name in ("walls","alternatives","refine","holdout","check","transfer"):
        assert any(r["batch"]==name for r in table)
    for r in table:
        if r["case"]=="tangent":
            assert max(abs(float(r[k])) for k in ("spurious_dvx","spurious_dvz")) < .1
        if r["case"]=="drop6":
            assert abs(float(r["mean_lateral"]))<=.03
    for case in ("W2","W4"):
        base = next(r for r in shots if r["case"]==case and r["use"]=="frozen" and r["outer_R"]=="4")
        assert base["event"]=="exit"
        for k in ("pressureB_mNs","filmB_mNs","filmPullB_mNs","mixedB_mNs","pullB_mNs"):
            print(case,k,"%",100*float(base[k])/float(base["B_mNs"]))
        print(case,"export+stored J",float(base["energy_J"])+float(base["export_J"]))
    save("v1-checks.csv",checks)
    groups = data("v1-placement.csv")
    print("placement",len(groups),"without samples",sum(r["samples"]=="0" for r in groups),
          "max remote",max(int(r["peak_remote"] or 0) for r in groups))

if __name__ == "__main__":
    if sys.argv[1]=="final":
        final()
    else:
        verify_files()
        checks = list(local_checks())
        print("full histories checked",len(checks))
        for key in ("momentum","energy","split","position"):
            print(key,max(r[key] for r in checks))
        save("v1-checks-"+sys.argv[1]+".csv",checks)
