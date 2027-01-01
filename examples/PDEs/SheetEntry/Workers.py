# Distributed under the Boost Software License, Version 1.0.
"""Confirm all recorded launches have finished, without signaling any process."""

from pathlib import Path
import json
import os

store = Path(os.environ["STORE"])
pids = set()
workers = 0
for meta in sorted(Path("runs").glob("*/*/meta.json")):
    pids.add(json.loads(meta.read_text())["pid"])
    assert (meta.parent / "code").exists() and (meta.parent / "seconds").exists()
    workers += 1
for path in sorted((store / "logs").glob("*.pid")):
    pids.add(int(path.read_text().strip()))
    launch = path.with_suffix("").read_text().splitlines()[0].split()
    if len(launch) > 2 and launch[2].isnumeric():
        pids.add(int(launch[2]))
live = [p for p in pids if Path(f"/proc/{p}").exists()]
print(
    workers,
    "completed workers,",
    len(pids),
    "recorded process ids,",
    len(live),
    "still present",
    live,
)
assert not live
