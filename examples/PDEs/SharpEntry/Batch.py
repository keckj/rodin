# Distributed under the Boost Software License, Version 1.0.
"""Independent serial runs. Lock one allowed physical core before each launch."""

import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from placement import slots, bind

root = Path(os.environ["Z2"])
phase = sys.argv[1]
cases = []


def add(tag, speed=6, free=False, **kw):
    cmd = ["--speed", str(speed)]
    if free:
        cmd += ["--free"]
    for key, value in kw.items():
        cmd += ["--" + key, str(value)]
    cases.append((f"{phase}-{speed}{int(free)}-{tag}", cmd))


if phase == "early":
    for pitch in (0.04, 0.032, 0.025):
        for start in (0.002, 0.005, 0.01):
            add(f"{pitch}-{start}", pitch=pitch, start=start, end=0.2)
    for tag, kw in [
        ("wider", dict(width=9)),
        ("long", dict(cut=1.15)),
        ("half", dict(cap=0.001, cfl=0.29)),
    ]:
        add(tag, pitch=0.025, start=0.005, end=0.2, **kw)
elif phase == "extra":
    for U, free in [(6, False), (6, True), (4, True)]:
        add("slow", U, free, pitch=0.025, start=0.005, end=0.2, cfl=0.29, cap=0.001)
        add("fine", U, free, pitch=0.02, start=0.005, end=0.2)
elif phase == "prefix":
    for U, free in [(6, False), (6, True), (4, True)]:
        for h in (0.025, 0.032, 0.04):
            options = dict(pitch=h, end=0.2, start=0.005)
            add(str(h), U, free, **options)
            if h == 0.025:
                add("time", U, free, cap=0.001, **options)
                add("wide", U, free, width=9.0, **options)
                add("cut", U, free, cut=1.15, **options)
                add("start", U, free, pitch=h, start=0.0025, end=0.2)
        add("small", U, free, pitch=0.04, start=0.002, end=0.2)
        add("tiny", U, free, pitch=0.04, start=0.001, end=0.2)
        add("half", U, free, pitch=0.04, start=0.005, end=0.2, cfl=0.29, cap=0.001)
elif phase.startswith("radius") or phase.startswith("retry"):
    for tag in sys.argv[2:]:
        for motion in ["60", "61", "41"]:
            base = "extra" if phase == "radiusD" else "prefix"
            prefix = Path("runs") / base / f"{base}-{motion}-{tag}"
            args = (prefix / "args").read_text().split()
            args[args.index("--end") + 1] = "1."
            for law in ("sphere", "cylinder", "released"):
                if (
                    phase == "radiusB"
                    and law == "released"
                    or phase.startswith("retry")
                    and law != "released"
                ):
                    continue
                case = f"{phase}-{motion}-{tag}-{law}"
                params = args.copy()
                if law != "sphere":
                    params += ["--release" if law == "released" else "--cylinder"]
                if phase in ("radiusF", "radiusG", "radiusH"):
                    params += [
                        "--transition",
                        dict(radiusF=".20", radiusG=".30", radiusH=".35")[phase],
                    ]
                if phase == "retryC":
                    params += ["--guard"]
                if phase == "radiusE":
                    params += ["--drain", ".25", "--jet", ".33"]
                if phase == "retryB":
                    params += ["--patch", "3"]
                if tag == "cut":
                    params += ["--drain", ".25", "--jet", ".33"]
                cases.append((case, params))
else:
    raise ValueError(phase)
pool = slots()
print(pool)
dest = Path("runs") / phase
dest.mkdir(exist_ok=False)
shutil.copytree("code", dest / "src", ignore=shutil.ignore_patterns("*.csv", "*.svg"))
shutil.copytree(dest / "src", root / dest / "src")
active = {}
path = root / "logs" / f"{phase}.jsonl"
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
        env = dict(os.environ)
        if phase.startswith(("radius", "retry")):
            _, motion, tag, law = name.split("-")
            base = "extra" if phase == "radiusD" else "prefix"
            prev = Path("runs") / base / f"{base}-{motion}-{tag}"
            if not (prev / "code").exists():
                cases.append((name, args))
                lock.close()
                continue
            if (prev / "code").read_text() != "0":
                raise ArithmeticError(prev)
            env["RESUME"] = str(prev / "state-end")
        run = dest / name
        run.mkdir()
        (run / "args").write_text(" ".join(args))
        with (run / "history.csv").open("w") as out, (run / "log").open("w") as log:
            proc = subprocess.Popen(
                bind(node, cpu) + ["python3", "-Bu", str(dest / "src/Flow.py"), *args],
                stdout=out,
                stderr=log,
                env=dict(env, SNAP=str(run / "state")),
            )
        active[cpu] = node, run, proc, time.monotonic(), lock
    time.sleep(3)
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
            except (OSError, IndexError):
                pass
        else:
            (run / "code").write_text(str(code))
            (run / "seconds").write_text(str(elapsed))
            shutil.copytree(run, root / run)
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
