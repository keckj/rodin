# Distributed under the Boost Software License, Version 1.0.
"""Assign serial continuations to allowed physical cores, log placement and throughput."""
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from placement import slots, bind

phase, *options = sys.argv[1:]
dest = Path("runs",phase)
dest.mkdir(exist_ok=False)
src = dest/"src"
shutil.copytree("code", src)
cases = []
speeds = [5,6,4,2,3,0]
tags = "base slow fine start cut wide step mid coarse".split()


def enqueue(name, u, tag, law, end, resume="-", *extra):
    cases.append((name, list(map(str,[u,tag,law,end,resume,*extra]))))


if phase == "prefix":
    for tag in tags:
        for u in speeds:
            enqueue(f"{u}-{tag}",u,tag,"P",.2)
elif phase in ("main","sensitivity","extend"):
    for tag in (tags if phase != "sensitivity" else "late early later last guard patch".split()):
        for u in speeds:
            for law in ("A","R"):
                if law == "A" and tag in ("patch","guard"):
                    continue
                name = f"{u}-{tag}-{law}"
                if phase == "extend":
                    enqueue(name,u,tag,law,6,f"runs/main/{name}/state-end")
                else:
                    key = "base" if phase == "sensitivity" else tag
                    enqueue(name,u,tag,law,1,f"runs/prefix/{u}-{key}/state-end")
else:
    raise ValueError(phase)
pool = slots()
print(pool)
active = {}
path = Path("logs",phase+".jsonl")
while active or cases:
    for node, cpu in pool[2:]:
        if not cases or cpu in active:
            continue
        lock = open(Path(os.environ["Q1"]) / f"slot-{cpu}", "a")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.close()
            continue
        name, args = cases.pop(0)
        if args[4] != "-":
            previous = Path(args[4]).parent
            if not (previous / "code").exists():
                cases.append((name,args))
                lock.close()
                continue
            if not Path(args[4]).exists():
                print(name,"missing parent",previous)
                lock.close()
                continue
        env = dict(os.environ)
        run = dest / name
        run.mkdir()
        (run / "args").write_text(" ".join(args))
        with (run / "history.csv").open("w") as out, (run / "log").open("w") as log:
            proc = subprocess.Popen(
                bind(node, cpu) + ["python3", "-Bu", str(src / "Series.py"), *args],
                stdout=out,
                stderr=log,
                env=dict(env, SNAP=str(run / "state")),
            )
        active[cpu] = node, run, proc, time.monotonic(), lock
    time.sleep(2)
    for cpu, (node, run, proc, start, lock) in list(active.items()):
        code = proc.poll()
        elapsed = time.monotonic() - start
        hist = run / "history.csv"
        with hist.open("rb") as raw:
            raw.seek(max(0, hist.stat().st_size - 2048))
            lines = raw.read().decode().splitlines()
        last = lines[-1].split(",") if len(lines) > 1 else ["0", "0"]
        if code is None:
            try:
                base = Path("/proc") / str(proc.pid)
                stat = (base / "stat").read_text().split()
                pages = {}
                for line in (base / "numa_maps").read_text().splitlines():
                    if "anon=" in line:
                        for token in line.split():
                            if token.startswith("N") and "=" in token:
                                k, v = token.split("=")
                                pages[k] = pages.get(k, 0) + int(v)
                sample = dict(
                    case=run.name,
                    pid=proc.pid,
                    cpu=cpu,
                    node=node,
                    observed=int(stat[38]),
                    pages=pages,
                    elapsed=elapsed,
                    load=(int(stat[13]) + int(stat[14])) / os.sysconf("SC_CLK_TCK") / elapsed,
                    rate=int(last[0]) / elapsed,
                    t=last[1],
                )
                with path.open("a") as stream:
                    print(json.dumps(sample), file=stream)
            except (OSError, IndexError, ValueError):
                pass
        else:
            (run / "code").write_text(str(code))
            (run / "seconds").write_text(str(elapsed))
            print(
                run.name,
                code,
                last[:2],
                round(elapsed, 2),
                (run / "log").read_text()[-200:],
                flush=True,
            )
            lock.close()
            del active[cpu]
