# Distributed under the Boost Software License, Version 1.0.
"""Run independent tests on the allocated physical cores, preserving every trace."""

import fcntl
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

from placement import bind, slots

root = Path(os.environ["Q1"])
phase = sys.argv[1]
folder = root / "runs" / phase
folder.mkdir()
source = folder / "src"
shutil.copytree(root / "code", source)
pool = slots()
if phase == "confirm":
    # The original log pipe closed while some workers were still computing.
    # Avoid all their slots even after the launcher dropped its locks.
    used = {json.loads(p.read_text())["cpu"] for p in (root / "runs/contact").glob("*/meta.json")}
    # A replay on fewer cores can reuse slots after every previous process has exited.
    if any(not (p.parent / "code").exists() for p in (root / "runs/contact").glob("*/meta.json")):
        pool = [slot for slot in pool if slot[1] not in used]
        if not pool:
            raise RuntimeError("no independent core for the repeat")


def jobs():
    if phase in ("steady", "reading"):
        for i, (sigma, angle) in enumerate(
            [(0.042, 77.7), (0.049, 78), (0.050, 76.2), (0.060, 77), (0.083, 80), (0.126, 81.3)]
        ):
            if phase == "reading":
                for ds in (-0.002, 0.002):
                    for da in (-0.3, 0.3):
                        yield (
                            f"H{i}-read{ds:+}-{da:+}",
                            "FixedWake.py",
                            [0.01, 24, 10, sigma + ds, angle + da],
                        )
                yield f"H{i}-refine", "FixedWake.py", [0.005, 24, 10, sigma, angle]
                continue
            for pitch, radius, length in [
                (0.04, 24, 10),
                (0.02, 24, 10),
                (0.01, 24, 10),
                (0.02, 48, 10),
                (0.02, 24, 16),
            ]:
                yield (
                    f"H{i}-{pitch}-{radius}-{length}",
                    "FixedWake.py",
                    [pitch, radius, length, sigma, angle],
                )
        if phase == "reading":
            return
        for sigma in [0, 0.04, 0.05]:
            yield f"free-{sigma}", "FixedWake.py", [0.02, 24, 16, sigma, 60, "free"]
    elif phase in ("contact", "confirm"):
        for tag in ("short", "trace"):
            for u, offset in [(4, 0), (4, -3), (4, 3), (5, 0), (6, 0)]:
                yield f"M{u}-{tag}-{offset}", "Angle.py", [u, tag, "M", offset]
        for u in [4, 3]:
            for offset in (-2, -1, 1, 2):
                yield f"M{u}-bath-{offset}", "Angle.py", [u, "bath", "M", offset]
    elif phase == "gap":
        for tag in ("diagnose", "intermediate"):
            for u, offset in [(4, 0), (4, -3), (4, 3), (5, 0), (6, 0)]:
                yield f"M{u}-{tag}-{offset}", "Angle.py", [u, tag, "M", offset]
    elif phase == "bath":
        for u, offset in [(4, 0), (4, 3), (3, 0)]:
            yield f"M{u}-bathFine-{offset}", "Angle.py", [u, "bathFine", "M", offset]
        for u in [4, 3, 2, 5, 6]:
            for offset in (0, 3, -3):
                yield f"M{u}-bath-{offset}", "Angle.py", [u, "bath", "M", offset]
    elif phase == "tank":
        for offset in (0, 3, -3):
            yield f"M4-tank-{offset}", "Angle.py", [4, "tank", "M", offset]
    elif phase == "finer":
        for u, offset in [(4, 0), (4, 3), (4, -3), (5, 0), (6, 0)]:
            yield f"M{u}-finer-{offset}", "Angle.py", [u, "finer", "M", offset]
    elif phase == "replay":
        for u in range(2, 7):
            yield f"T{u}-base", "Angle.py", [u, "base", "T", 0, "test"]
        yield "M4-base-0", "Angle.py", [4, "base", "M", 0, "test"]
        yield "H2-0.01-24-10", "FixedWake.py", [0.01, 24, 10, 0.050, 76.2]
    elif phase == "pitch":
        tokens = (root / "s4-input").read_text().split()
        assert tokens[2] == "off" and float(tokens[11]) == 0.06
        for h, dt in [(0.045, 0.0125), (0.05, 0.0125), (0.05, 0.00625), (0.06, 0.0125)]:
            tokens[11:13] = [str(h), str(2 * h)]
            tokens[15] = str(dt)
            yield f"h{h}-{dt}", "Loads", tokens.copy()
    elif phase in ("entry", "controls", "layer", "band"):
        for u in range(2, 7):
            checks = ["base", "mid", "fine", "slow", "step", "wide", "cut", "start", "coarse"]
            if phase == "layer":
                for tag in checks:
                    yield f"T{u}-{tag}", "Angle.py", [u, tag, "T", 0]
            elif phase == "band":
                for offset in (-3, 3):
                    tags = checks[1:-1] if u == 4 else ["fine", "wide", "slow"]
                    for tag in tags:
                        yield f"M{u}-{tag}-{offset}", "Angle.py", [u, tag, "M", offset]
            else:
                for offset in range(-3, 4):
                    tags = (
                        ["base"]
                        if phase == "entry"
                        else (checks[1:] if phase == "controls" and offset == 0 else [])
                    )
                    for tag in tags:
                        yield f"M{u}-{tag}-{offset}", "Angle.py", [u, tag, "M", offset]
    else:
        raise ValueError(phase)


def sample(proc, run, elapsed, node, cpu):
    base = Path("/proc") / str(proc.pid)
    pages = Counter()
    for line in (base / "numa_maps").read_text().splitlines():
        if "anon=" in line:
            for word in line.split():
                if word.startswith("N") and "=" in word:
                    pages[int(word[1:].split("=")[0])] += int(word.split("=")[1])
    stat = (base / "stat").read_text().split()
    load = (int(stat[13]) + int(stat[14])) / os.sysconf("SC_CLK_TCK") / elapsed
    with (run / "placement").open("a") as out:
        print(
            elapsed,
            node,
            cpu,
            stat[38],
            pages[node],
            sum(pages.values()) - pages[node],
            load,
            (run / "history.csv").stat().st_size / elapsed,
            file=out,
        )


queue = list(jobs())
active = {}
print(phase, len(queue), os.getpid(), pool)
while active or queue:
    for node, cpu in pool[2:] or pool:
        if not queue or cpu in active:
            continue
        lock = (root / f"slot-{cpu}").open("a")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.close()
            continue
        name, script, args = queue.pop(0)
        run = folder / name
        run.mkdir()
        shutil.copyfile(root / "Element.txt", run / "Element.txt")
        (run / "args").write_text(" ".join(map(str, args)) + "\n")
        command = bind(node, cpu)
        env = dict(os.environ, PYTHONPATH=f"{source}:{root}")
        if script == "Loads":
            env["LD_LIBRARY_PATH"] = ":".join(
                str(p) for p in (root / "stack").glob("*-install/lib")
            )
            env["OMP_PROC_BIND"] = "true"
            command += [str(root / script)]
        else:
            command += ["python3", "-Bu", str(source / script), *map(str, args)]
        with (
            (run / "args").open() as inp,
            (run / "history.csv").open("w") as out,
            (run / "log").open("w") as err,
        ):
            proc = subprocess.Popen(command, cwd=run, stdin=inp, stdout=out, stderr=err, env=env)
        (run / "meta.json").write_text(
            json.dumps({"command": command, "pid": proc.pid, "cpu": cpu, "node": node})
        )
        active[cpu] = node, run, proc, time.monotonic(), lock
        print("start", name, proc.pid, node, cpu)
    time.sleep(0.4 if phase in ("steady", "reading") else 2)
    for cpu, (node, run, proc, start, lock) in list(active.items()):
        rc = proc.poll()
        elapsed = time.monotonic() - start
        if rc is None:
            try:
                sample(proc, run, elapsed, node, cpu)
            except (OSError, ValueError, IndexError):
                pass
            continue
        (run / "code").write_text(str(rc))
        (run / "seconds").write_text(str(elapsed))
        print("end", run.name, rc, round(elapsed, 2), (run / "log").read_text()[-160:])
        lock.close()
        del active[cpu]
