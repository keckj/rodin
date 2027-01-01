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


def jobs():
    for item in sys.argv[2:]:
        name, *args = item.split()
        yield name, "Sheet.py", args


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
    for node, cpu in pool:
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

        (run / "args").write_text(" ".join(map(str, args)) + "\n")
        command = bind(node, cpu)
        env = dict(os.environ, PYTHONPATH=f"{source}:{root}")
        command += ["python3", str(source / script), *args]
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
    time.sleep(0.5)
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
