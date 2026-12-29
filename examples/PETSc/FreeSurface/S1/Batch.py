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

def entry(label, exe, mode, r, u, a, m, h, end, dt, outer=4):
    add(label,exe,line=" ".join(map(str,("trace",mode,r,u,a,m,h,2*h,outer,end,dt,35,0)))+"\n")

if stage == "geometry":
    add("gcl",program)
elif stage == "severe":
    add("gcl",program)
    add("gcl-severe",program,["severe"])
elif stage == "checks":
    entry("still","PhaseEntry","still",.0035,1,0,0,.12,1,.01)
    for tag in ("p1","q2"):
        args = ["../../../ball4h.mesh" if tag=="p1" else "../../../a4.mesh",
                "mode-half",25.e-6,1600,.001,0,64,0,0,6]
        add(tag,"Dry",args+([] if tag=="p1" else ["../../../a4.hex"]))
    for h in (.1,.05):
        add(f"added{h}","ShellChecks",[h])
elif stage == "wet":
    coeff = (root/"runs"/cases[0]/"added0.05/log").read_text().splitlines()[-1].split(",")[2]
    for tag,alpha in [("dry",0),("analytic",1/3),("flooded",coeff)]:
        add(tag,program,[alpha])
elif stage == "derivative":
    add("tangent",program,line="trace tangentCheck .0035 58.41 2.6 .001397\n")
elif stage == "rigid":
    for tag in cases:
        for exe in ("Original",program):
            label = f"{tag}-{exe}"
            if tag=="early":
                end = 10.5e-6*math.sqrt(1000)/.0035
                entry(label,exe,"early",.0035,math.sqrt(1000),math.degrees(math.atan(1/3)),
                      0,.025,end,end/80,3)
            else:
                h = float(tag)
                entry(label,exe,"shot",.0035,58.41,2.60,.001397,h,.05*58.41/.0035,h/4)
elif stage == "balance":
    entry("balance",program,"balance",.0262,10,90,0,.1,.4,.01)
elif stage == "stress":
    for h in (.125,.1):
        for dt in (50,25):
            entry(f"vertical-{h}-{dt}",program,"balance",.0262,10,90,0,h,1.2,dt*1.e-6*10/.0262)
elif stage in ("shots","repair"):
    for tag in (cases or ["V2","A","B"]):
        u,a = {"V2":(21.32,31.91),"A":(16.35,15.6),"B":(13.2,24.2)}[tag]
        for h in ((.1,) if stage=="repair" else (.125,.1)):
            for dt in (50,25):
                entry(f"{tag}-{h}-{dt}",program,"soft",.0262,u,a,0,h,.03*u/.0262,dt*1.e-6*u/.0262)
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
        (folder/"command").write_text(" ".join(cmd))
        with (folder/"input").open() as stdin,(folder/"log").open("w") as log:
            proc = subprocess.Popen(bind(node,cpu)+cmd,cwd=folder,stdin=stdin,stdout=log,
                       stderr=subprocess.STDOUT,env=dict(os.environ,OMP_PROC_BIND="true"))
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
                print("last",*list(rows[-1].values())[:6],
                      "max",*(max(abs(float(x[k])) for x in rows) for k in ("dm","dx","dz","dE","umax")))
        shutil.copytree(folder,archive/name/folder.name)
    if workers:
        time.sleep(.25 if elapsed<5 else 3)
sys.exit(int(failed))
