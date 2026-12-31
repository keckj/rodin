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


def skipped(path, reason):
    path.mkdir()
    (path / "skipped").write_text(reason + "\n")
    print(path, reason, flush=True)


dest = Path("runs", phase)
dest.mkdir(exist_ok=False)
src = dest / "src"
shutil.copytree("code", src)
cases = []
speeds = [5, 6, 4, 2, 3, 0]
tags = "base slow fine start cut wide step mid coarse".split()


def enqueue(name, u, tag, law, end, resume="-", *extra):
    cases.append((name, list(map(str, [u, tag, law, end, resume, *extra]))))


driver = "Series.py"
if phase.startswith("cap"):
    driver = "Cap.py"
    for spec in options:
        u, tag, end, *prior = spec.split(",")
        enqueue(f"{u}-{tag}", u, tag, "edge", end, *prior)
elif phase == "prefix":
    for tag in tags:
        for u in speeds:
            enqueue(f"{u}-{tag}", u, tag, "P", 0.2)
elif phase in ("main", "sensitivity", "extend"):
    for tag in tags if phase != "sensitivity" else "late early later last guard patch".split():
        for u in speeds:
            for law in ("A", "R"):
                if law == "A" and tag in ("patch", "guard"):
                    continue
                name = f"{u}-{tag}-{law}"
                if phase == "extend":
                    enqueue(name, u, tag, law, 6, f"runs/main/{name}/state-end")
                else:
                    key = "base" if phase == "sensitivity" else tag
                    enqueue(name, u, tag, law, 1, f"runs/prefix/{u}-{key}/state-end")
elif phase == "moderatePrefix":
    enqueue("2-moderate", 2, "moderate", "P", 0.2)
elif phase == "moderate":
    enqueue("2-moderate-A", 2, "moderate", "A", 1, "runs/moderatePrefix/2-moderate/state-end")
elif phase == "length":
    for u in speeds:
        for law in ("A", "R"):
            enqueue(f"{u}-length-{law}", u, "length", law, 1, f"runs/prefix/{u}-cut/state-end")
elif phase in ("refine", "controls", "ramp", "witness", "focus", "projection"):
    for u, a0 in [(5, 80), (6, 76)]:
        trials = [(a0 + i / 4, a0 + j / 4, "base") for i in range(-2, 3) for j in range(4, 12)]
        if phase == "focus":
            trials = [
                (a0 + i / 40, (81.5 if u == 5 else 78) + j / 40, "base")
                for i in (range(0, 5) if u == 5 else range(-9, 0))
                for j in range(-1, 2)
            ]
        if phase == "controls":
            trials = [(a0, a0 + inc, tag) for inc in (0, 2) for tag in tags[1:]]
        if phase in ("witness", "projection"):
            trials = [
                (float(a), float(b), tag)
                for spec in options
                for speed, a, b in [spec.split(",")]
                if int(speed) == u
                for tag in (tags if phase == "projection" else tags[1:])
            ]
        for a, b, tag in trials:
            parent = Path(f"runs/main/{u}-{tag}-A")
            source = max(s for s in parent.glob("state-0.*") if float(s.name[6:]) <= 0.5499)
            enqueue(
                f"{u}-{tag}-{a:g}-{b:g}",
                u,
                tag,
                "B",
                1,
                source,
                0.55,
                a,
                b,
                *(
                    ["project"]
                    if phase == "projection"
                    else ["ramp"]
                    if phase in ("ramp", "witness", "focus", "projection")
                    else []
                ),
            )
elif phase.startswith("inverse"):
    # Restart one checkpoint early. The solver fires on the first step at or after tau.
    for u in (5, 6):
        trials = [(i / 20, a, "base") for i in range(6, 20) for a in range(45, 90, 5)]
        if phase.startswith("inverseBound"):
            trials = [(i / 20, a, "base") for i in range(6, 14) for a in range(58, 87, 2)]
        if options:
            trials = [
                (float(t), float(a), tag) for spec in options for t, a, tag in [spec.split(",")]
            ]
        for t, a, tag in trials:
            parent = Path(f"runs/main/{u}-{tag}-A")
            starts = sorted(parent.glob("state-0.*"))
            source = max(s for s in starts if float(s.name[6:]) <= t - 1e-4)
            enqueue(
                f"{u}-{tag}-{t:g}-{a:g}",
                u,
                tag,
                "B" if phase.startswith("inverseBound") else "I",
                1,
                source,
                t,
                a,
            )
else:
    raise ValueError(phase)
pool = slots()
print(pool)
active = {}
path = Path("logs", phase + ".jsonl")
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
            if (previous / "skipped").exists():
                skipped(dest / name, f"skipped parent {previous}")
                lock.close()
                continue
            if not (previous / "code").exists():
                cases.append((name, args))
                lock.close()
                continue
            if not Path(args[4]).exists():
                skipped(dest / name, f"missing start from {previous}")
                lock.close()
                continue
        env = dict(os.environ)
        run = dest / name
        run.mkdir()
        (run / "args").write_text(" ".join(args))
        with (run / "history.csv").open("w") as out, (run / "log").open("w") as log:
            proc = subprocess.Popen(
                bind(node, cpu) + ["python3", "-Bu", str(src / driver), *args],
                stdout=out,
                stderr=log,
                env=dict(env, SNAP=str(run / "state")),
            )
        if driver == "Cap.py":
            (run / "pid").write_text(str(proc.pid))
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
