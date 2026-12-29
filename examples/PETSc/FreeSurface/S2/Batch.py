# Distributed under the Boost Software License, Version 1.0.
"""Run independent entries in domain groups and preserve every attempt."""
import csv
import fcntl
import math
import os
from collections import defaultdict, Counter
from pathlib import Path
import shutil
import subprocess
import sys
import time
from placement import slots, bind

root = Path(os.environ["Q1"])
archive = Path(os.environ["STORE"])/"runs"
name, stage, program, *cases = sys.argv[1:]
dest = root/"runs"/name
dest.mkdir()
(archive/name).mkdir()
jobs = []

def add(label, exe, args=(), line=""):
    jobs.append((label, [str(root/exe), *map(str,args)],line))

def entry(tag,mode,law,phase,solver,h,dt,end,r=.0262,u=10,a=90,m=0,outer=4):
    name = f"{tag}-{law}-{phase}-{solver}-{h:.5f}-{dt:.7f}-{outer}"
    add(name,program,line=" ".join(map(str,(mode,law,phase,solver,u,mode,r,u,a,m,h,2*h,outer,end,dt,35,0)))+"\n")

if stage in ("original","donor","energy","step","finer","fine"):
    solver = stage if stage in ("original","donor") else "dual"
    law = cases[0] if cases else "bound"
    rows={"original":[(.125,.01)],"donor":[(.125,.01)],
          "energy":[(.125,.01),(.0625,.005)],"step":[(.125,.005)],
          "fine":[(.0625,.005)],"finer":[(.03125,.0025)]}[stage]
    for h,dt in rows:
        for mode in ("translate","oscillate","stretch"):
            for phase in ("both","pressure","film"):
                entry(mode,mode,law,phase,solver,h,dt,1,a=math.degrees(math.atan2(.8,.6)))
        if stage!="step":
            entry("sweep","sweep",law,"both",solver,h,dt,4,a=12)
            entry("free","free",law,"both",solver,h,dt,.5,a=60,m=.068)
elif stage in ("release","prewet"):
    for law in cases or ("on","bound","off","vent"):
        for h,dt in [(.125,.01),(.0625,.005)]:
            for tag,end in ([( "prewet",2.1)] if stage=="prewet" else [("withdraw",2),("brake",2.6)]):
                entry(tag,tag,law,"both","dual",h,dt,end)
elif stage=="probe":
    for h,dt in [(.125,.01),(.0625,.005)]:
        for phase in ("film","pressure","both"):
            entry("stretch","stretch","bound",phase,"probe",h,dt,1,a=math.degrees(math.atan2(.8,.6)))
elif stage=="basic":
    entry("still","still","off","both","dual",.12,.01,1,r=.0035,u=1)
    entry("tangent","tangent","off","both","dual",.1,.01,2,r=.0035,u=58.41,a=0)
elif stage=="references":
    for law in cases:
        for h,n in [(1/30,80),(.025,40),(.025,80)]:
            end=10.5e-6*math.sqrt(1000)/.0035
            entry("early","early",law,"both","dual",h,end/n,end,r=.0035,u=math.sqrt(1000),a=math.degrees(math.atan(1/3)),outer=3)
        for u in (4,6):
            for h,n,L in [(1/15,400,8),(.05,200,8),(.05,400,8),(.05,400,4),(.04,100,4)]:
                entry("drop"+str(u),"drop",law,"both","dual",h,1/n,1,r=.02223,u=u,m=.578,outer=L)
elif stage in ("solid","paired"):
    for law in cases:
        for h in ((.125,.1) if stage=='solid' else (.0625,.05)):
            for us in ((50,25) if stage=='solid' else (25,)):
                dt=us*1.e-6*10/.0262
                tag=f"balance-{law}-{h}-{us}"
                add(tag,program,line=f"trace balance .0262 10 90 0 {h} {2*h} 4 1.2 {dt} 35 0\n")
elif stage in ("steel","replay"):
    for law in cases:
        for tag,u,a in [("W2",58.41,2.60),("W4",56.69,4.53)]:
            entry(tag,"shot",law,"both","dual" if stage=="steel" else "original",.04,.01,.05*u/.0035,r=.0035,u=u,a=a,m=.001397)
else:
    raise ValueError(stage)

groups = defaultdict(list)
locks = []
for node,cpu in slots():
    lock = (root/f"slot-{cpu}").open("a")
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
        continue
    groups[node].append(cpu)
    locks.append(lock)
    if len(locks)==len(jobs):
        break
if len(locks)<len(jobs):
    raise RuntimeError("Insufficient free physical cores")
print("groups",dict(groups))
workers = {}
for k,(node,cores) in enumerate(groups.items()):
    for cpu,(label,cmd,line) in zip(cores,jobs[k::len(groups)],strict=True):
        folder = dest/label
        folder.mkdir()
        (folder/"input").write_text(line)
        env=dict(os.environ,OMP_PROC_BIND="true")
        env.pop("S2_LAW",None)
        if stage in ("solid","paired"):
            env["S2_LAW"]=label.split("-")[1]
        prefix="S2_LAW="+env["S2_LAW"]+" " if "S2_LAW" in env else ""
        (folder/"command").write_text(prefix+" ".join(cmd))
        with (folder/"input").open() as stdin,(folder/"log").open("w") as log:
            proc = subprocess.Popen(bind(node,cpu)+cmd,cwd=folder,stdin=stdin,stdout=log,
                       stderr=subprocess.STDOUT,env=env)
        workers[proc] = folder,node,cpu,time.monotonic()
        print(label,proc.pid,node,cpu)
failed = False
while workers:
    for proc,(folder,node,cpu,start) in list(workers.items()):
        elapsed = time.monotonic()-start
        if proc.poll() is None:
            base = Path(f"/proc/{proc.pid}")
            try:
                pages = Counter()
                for line in (base/"numa_maps").read_text().splitlines():
                    if "anon=" in line:
                        for word in line.split():
                            if word.startswith("N") and "=" in word:
                                pages[int(word[1:].split("=")[0])] += int(word.split("=")[1])
                stat = (base/"stat").read_text().split()
                ticks = int(stat[13])+int(stat[14])
                size = sum(p.stat().st_size for p in folder.glob("*.csv"))
                if elapsed>.02:
                    with (folder/"placement").open("a") as f:
                        print(elapsed,node,cpu,stat[38],pages[node],sum(pages.values())-pages[node],
                              ticks/os.sysconf("SC_CLK_TCK")/elapsed,size/elapsed,file=f)
            except (OSError,ValueError,IndexError):
                pass
            continue
        del workers[proc]
        for lock in locks:
            if lock.name.endswith(f"slot-{cpu}"):
                lock.close()
        status = folder/"trace.status"
        result = status.read_text().strip() if status.exists() else ""
        code = proc.returncode
        failed |= code!=0 or result.startswith("failed")
        (folder/"result").write_text(f"{code} {elapsed} {result}\n")
        print(folder.name,code,elapsed,result,(folder/"log").read_text()[-320:])
        for path in folder.glob("*.csv"):
            with path.open() as f:
                rows = list(csv.DictReader(f))
            if rows and "t" in rows[-1]:
                print("last",*list(rows[-1].values())[:3],
                      "max",*(max(abs(float(x[k])) for x in rows) for k in ("dm","dx","dz","dE","umax")))
        shutil.copytree(folder,archive/name/folder.name)
    if workers:
        time.sleep(.25 if elapsed<5 else 3)
sys.exit(int(failed))
