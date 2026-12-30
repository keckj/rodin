# Distributed under the Boost Software License, Version 1.0.
"""Reserve cores assigned after the original launch for any further work."""
import json
import os
from pathlib import Path
import sys

occupied = set()
for line in (Path(os.environ["D1_STORE"])/"logs/affinity.jsonl").read_text().splitlines():
    occupied.add(json.loads(line)["cpu"])
available = os.sched_getaffinity(0) - occupied
if sys.argv[2] == "grading":
    # One new worker per last-level cache until all groups have work.
    # Campaign still checks the inherited per-core locks on these slots.
    busy = set()
    for path in (Path(os.environ["Q1"])/"runs").iterdir():
        if (Path(os.environ["D1_STORE"])/"runs"/path.name/"code").exists():
            continue
        if (path/"placement.jsonl").exists():
            sample = json.loads((path/"placement.jsonl").read_text().splitlines()[-1])
            busy.update((sample["cpu"], sample["core"]))
    caches = {}
    for cpu in sorted(available - busy):
        cache = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache")
        shared = max((index / "shared_cpu_list" for index in cache.glob("index*")),
                     key=lambda f: int((f.parent/"level").read_text()))
        caches[shared.read_text().strip()] = cpu
    available = set(caches.values())
os.sched_setaffinity(0, available)
os.execvp("bash", ["bash", *sys.argv[1:]])
