# Distributed under the Boost Software License, Version 1.0.
"""Run independent checks on available physical cores, with local first touch."""
from collections import Counter
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
sys.path.insert(0,os.environ["Q1"])
from placement import slots,bind

root = Path(os.environ["Q1"])
store = Path(os.environ["STORE"])
tag = sys.argv[1]
cases = [c.split(",") for c in sys.argv[2:]]
out = root/"runs"/tag
out.mkdir()
dest = store/"runs"/tag
dest.mkdir(parents=True)
free = []
for node,cpu in slots():
    lock = (root/f"slot-{cpu}").open("a")
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
        lock.close()
        continue
    free.append((node,cpu,lock))
    if len(free)==len(cases):
        break
assert len(free)==len(cases)
live = {}
for args,(node,cpu,lock) in zip(cases,free):
    path = out/"-".join(args)
    path.mkdir()
    for name in ["Entry.py","Fraction.py","Cut.py","Cap.py","Window.py","Vent.py","Fold.py","Step.py","Nose.py","Controls.py","Early.py","Tow.py","Shot.py"]:
        shutil.copyfile(Path(__file__).parent/name,path/name)
    (path/"slot").write_text(f"{node} {cpu}\n")
    with (path/"log").open("w") as f:
        proc = subprocess.Popen(bind(node,cpu)+["python3","-u","Entry.py",*args],
                                cwd=path,stdout=f,stderr=subprocess.STDOUT,
                                preexec_fn=lambda: os.sched_setaffinity(0,{cpu}))
    (path/"pid").write_text(f"{proc.pid}\n")
    live[proc] = path,node,cpu,lock,time.monotonic()
    print(path.name,proc.pid,node,cpu,flush=True)
bad = 0
while live:
    time.sleep(.32)
    for p,(path,node,cpu,lock,start) in list(live.items()):
        elapsed = time.monotonic()-start
        if p.poll() is not None:
            del live[p]
            lock.close()
            (path/"result").write_text(f"{p.returncode} {elapsed}\n")
            shutil.copytree(path,dest/path.name)
            print(path.name,p.returncode,(path/"log").read_text()[-450:],flush=True)
            bad += int(p.returncode!=0)
            continue
        try:
            if not (path/"ready").exists():
                continue
            prefix = Path("/proc")/str(p.pid)
            pages = Counter()
            for line in (prefix/"numa_maps").read_text().splitlines():
                if "anon=" in line:
                    for part in line.split():
                        if part.startswith("N") and "=" in part:
                            pages[int(part[1:].split("=")[0])] += int(part.split("=")[1])
            stat = (prefix/"stat").read_text().split()
            cpu_load = sum(map(int,stat[13:17]))/os.sysconf("SC_CLK_TCK")/elapsed
            with (path/"placement").open("a") as f:
                print(elapsed,node,cpu,stat[38],pages[node],sum(pages.values())-pages[node],
                      cpu_load,(path/"log").stat().st_size/elapsed,file=f)
        except (OSError,ValueError,IndexError):
            pass
sys.exit(bool(bad))
