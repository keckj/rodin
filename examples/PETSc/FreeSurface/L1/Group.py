# Distributed under the Boost Software License, Version 1.0.
"""Bind one Kokkos team per usable domain and archive complete and failed histories."""
from collections import defaultdict, Counter
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from placement import slots
from Spread import cache

root = Path(os.environ["Q1"])
archive = Path(os.environ["STORE"])
program, batch, *specs = sys.argv[1:]
dest = root/"runs"/batch
dest.mkdir()
shutil.copytree(root/"src/examples/PETSc/FreeSurface/L1", dest/"source")
domains = defaultdict(list)
for node, cpu in slots()[int(os.getenv("COMPILE_OFFSET","0")):]:
    domains[node].append(cpu)
print("physical cores", dict(domains))
cases = [(58.58,1.04),(58.41,2.60),(58.66,3.69),(56.69,4.53),
         (57.88,5.89),(57.68,6.01),(56.78,10.23)]
jobs = []
for spec in specs:
    case, pitch, steps, ratio, scheme, skin, extent = spec.split("/")
    if not scheme.isdecimal() or skin not in ("0","1"):
        raise ValueError(f"Invalid numerical scheme or skin variant in {spec}")
    h = float(pitch)
    r, speed, angle, mass = .0035, math.sqrt(1000), math.degrees(math.atan(1/3)), 0
    mode, duration = case, 10.5e-6*speed/r
    if case == "still":
        speed, duration = 1, 1
    elif case == "tangent":
        speed, angle, duration = 58, 0, 30
    elif case == "balance":
        angle, mass, duration = 90, .001397, .2
    elif case == "steep":
        r, speed, angle, mass, duration = .02223, 4, 90, .578, 1
    elif case in ("drop6", "fixed6"):
        r, speed, angle, mass, duration = .02223, 6, 90, .578 if case == "drop6" else 0, 1
        mode = "steep"
    elif case == "miloh":
        r, speed, angle, mass, duration = .02223, 6, 60, 0, 2/math.sqrt(3)
    elif case.startswith("W"):
        speed,angle = cases[int(case[1:])-1]
        mass, mode, duration = .001397, "shot", .05*speed/r
    if case == "earlyDt":
        mode = "early"
    dt = float(steps) if mode=="shot" or case=="earlyDt" else duration/int(steps)
    name = spec.replace("/", "_")
    jobs.append(" ".join(map(str,(name,mode,r,speed,angle,mass,h,h*float(ratio),extent,duration,dt,scheme,skin))))
(dest/"inputs").write_text("\n".join(jobs)+"\n")
(dest/"program").write_text(program)
teams = []
for j,(node,cores) in enumerate(domains.items()):
    group = jobs[j::len(domains)]
    if not group:
        continue
    caches=defaultdict(list)
    for cpu in cores:
        caches[cache(cpu)].append(cpu)
    order=[g[i] for i in range(max(map(len,caches.values()))) for g in caches.values() if i<len(g)]
    start_slot = int(os.getenv("TEAM_OFFSET", "0"))
    use = order[start_slot:start_slot+len(group)]
    if len(use) != len(group):
        raise ValueError(f"{batch} needs one distinct physical core per case on domain {node}")
    cpu_list = ",".join(map(str,use))
    env = dict(os.environ, OMP_NUM_THREADS=str(len(use)), OMP_PLACES=",".join("{%d}"%c for c in use), OMP_PROC_BIND="close")
    command = ["hwloc-bind","--physical","--cpubind",*[f"pu:{c}" for c in use],
               "--membind",f"node:{node}","--strict","--","taskset","-c",cpu_list,root/program]
    data = dest/f"group-{node}"
    data.write_text("\n".join(group)+"\n")
    proc = subprocess.Popen(command, env=env, cwd=dest, stdin=data.open(),stdout=(dest/f"log-{node}").open("w"),stderr=subprocess.STDOUT)
    teams.append((proc,node,use))
    print("running",proc.pid,node,use)
start = time.monotonic()
with (dest/"placement").open("w") as log:
    sample = 0
    while any(p.poll() is None for p,_,_ in teams):
        time.sleep(.15 if sample==0 else 2)
        for p,node,use in teams:
            try:
                base=Path(f"/proc/{p.pid}")
                threads=[(t/"stat").read_text().split() for t in (base/"task").iterdir()]
                pages=Counter()
                for line in (base/"numa_maps").read_text().splitlines():
                    if "anon=" not in line:
                        continue
                    for word in line.split():
                        if word.startswith("N") and "=" in word:
                            pages[word.split("=")[0]]+=int(word.split("=")[1])
                t=time.monotonic()-start
                ticks=sum(int(s[13])+int(s[14]) for s in threads)
                cpus=[int(s[38]) for s in threads]
                print(t,p.pid,node,cpus,pages,ticks/os.sysconf("SC_CLK_TCK")/t,
                      sum(f.stat().st_size for f in dest.glob("*.csv"))/t,file=log,flush=True)
            except (OSError,ValueError,IndexError):
                pass
        sample+=1
for p,node,use in teams:
    print("return",p.returncode,(dest/f"log-{node}").read_text()[-500:])
print((dest/"placement").read_text().splitlines()[-1:])
for job in jobs:
    name=job.split()[0]
    f=dest/(name+".status")
    print(name, f.read_text().strip() if f.exists() else "interrupted")
    if (dest/(name+".csv")).exists():
        rows=list(csv.DictReader((dest/(name+".csv")).open()))
        if rows:
            r,speed=map(float,job.split()[2:4])
            print("means", *(1000*r*r*speed**2*sum(float(a[k]) for a in rows)/float(rows[-1]["t"]) for k in ("drag","lift")))
            print("last",*list(rows[-1].values())[:4])
            print("max",*(f"{max(abs(float(a[k])) for a in rows):.5g}" for k in ("dm","dx","dz","dE","umax","over","iter")))
shutil.copytree(dest,archive/"runs"/batch)
if any(p.returncode for p,_,_ in teams):
    sys.exit("A team failed, inspect archived histories")

