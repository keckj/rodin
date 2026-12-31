# Distributed under the Boost Software License, Version 1.0.
"""Run the unchanged S2 pressure, transport, film and recoil on the cap."""

import os
import csv
import sys
import time
import subprocess
import shutil
from pathlib import Path
from collections import Counter, defaultdict
import fcntl
from placement import slots, bind

root = Path(os.environ["Q1"])
archive = Path(os.environ["STORE"]) / "runs"
name, *labels = sys.argv[1:]
dest = root / "runs" / name
dest.mkdir()
(archive / name).mkdir()
jobs = []
for law in ("off", "vent", "bound", "on"):
    for u in (4, 6):
        # Original steel transfer, one finer, soft settings and a joint refinement.
        grids = dict(
            steel=(0.04, 0.01),
            finer=(1 / 30, 0.005),
            finerSpace=(1 / 30, 0.01),
            finerTime=(0.04, 0.005),
            softFine=(0.05, 25e-6 * u / 0.02964),
            half=(0.0625, 25e-6 * u / 0.02964),
        )
        for h in (0.125, 0.10):
            for us in (50, 25):
                grids[f"h{h}us{us}"] = (h, us * 1e-6 * u / 0.02964)
        for tag, (h, dt) in grids.items():
            if not labels and tag in ("finerSpace", "finerTime"):
                continue
            if labels and tag not in labels:
                continue
            end = 1.8 if u == 4 else 2.6
            extent = 8 if name == "outer" else 4
            label = f"{tag}-{law}-{u}"
            line = f"{law} {u} drop 0.02964 {u} 90 0.537 {h} {2 * h} {extent} {end} {dt} 35 0\n"
            jobs.append(
                (label, [str(root / ("tall" if name.startswith("tall") else "CapWater"))], line)
            )
groups = defaultdict(list)
locks = []
for node, cpu in slots():
    lock = (root / f"slot-{cpu}").open("a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        continue
    groups[node].append(cpu)
    locks.append(lock)
    if len(locks) == len(jobs):
        break
if len(locks) < len(jobs):
    raise RuntimeError("Insufficient free physical cores")
print("groups", dict(groups))
workers = {}
for k, (node, cores) in enumerate(groups.items()):
    for cpu, (label, cmd, line) in zip(cores, jobs[k :: len(groups)], strict=True):
        folder = dest / label
        folder.mkdir()
        (folder / "input").write_text(line)
        env = dict(os.environ, OMP_PROC_BIND="true")
        (folder / "command").write_text(" ".join(cmd))
        with (folder / "input").open() as stdin, (folder / "log").open("w") as log:
            proc = subprocess.Popen(
                bind(node, cpu) + cmd,
                cwd=folder,
                stdin=stdin,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=env,
            )
        (folder / "pid").write_text(str(proc.pid))
        workers[proc] = folder, node, cpu, time.monotonic()
        print(label, proc.pid, node, cpu)
failed = False
while workers:
    for proc, (folder, node, cpu, start) in list(workers.items()):
        elapsed = time.monotonic() - start
        if proc.poll() is None:
            base = Path(f"/proc/{proc.pid}")
            try:
                pages = Counter()
                for line in (base / "numa_maps").read_text().splitlines():
                    if "anon=" in line:
                        for word in line.split():
                            if word.startswith("N") and "=" in word:
                                pages[int(word[1:].split("=")[0])] += int(word.split("=")[1])
                stat = (base / "stat").read_text().split()
                ticks = int(stat[13]) + int(stat[14])
                size = sum(p.stat().st_size for p in folder.glob("*.csv"))
                if elapsed > 0.02:
                    with (folder / "placement").open("a") as f:
                        print(
                            elapsed,
                            node,
                            cpu,
                            stat[38],
                            pages[node],
                            sum(pages.values()) - pages[node],
                            ticks / os.sysconf("SC_CLK_TCK") / elapsed,
                            size / elapsed,
                            file=f,
                        )
            except (OSError, ValueError, IndexError):
                pass
            continue
        del workers[proc]
        for lock in locks:
            if lock.name.endswith(f"slot-{cpu}"):
                lock.close()
        status = folder / "trace.status"
        result = status.read_text().strip() if status.exists() else ""
        code = proc.returncode
        failed |= code != 0 or result.startswith("failed")
        (folder / "result").write_text(f"{code} {elapsed} {result}\n")
        print(folder.name, code, elapsed, result, (folder / "log").read_text()[-320:])
        for path in folder.glob("*.csv"):
            with path.open() as f:
                rows = list(csv.DictReader(f))
            if rows and "t" in rows[-1]:
                print(
                    "last",
                    *list(rows[-1].values())[:3],
                    "max",
                    *(
                        max(abs(float(x[k])) for x in rows)
                        for k in ("dm", "dx", "dz", "dE", "umax")
                    ),
                )
        shutil.copytree(folder, archive / name / folder.name)
    if workers:
        time.sleep(0.25 if elapsed < 5 else 3)
sys.exit(int(failed))
