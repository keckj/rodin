# Distributed under the Boost Software License, Version 1.0.
"""Confirm that recorded Z4 workers have exited without disturbing the shared job."""

import json
from pathlib import Path
import os

here = Path.cwd()
workers = {int(p.read_text()) for p in Path("runs").glob("cap*/*/pid")}
for f in Path("logs").glob("cap*.jsonl"):
    workers.update(json.loads(row)["pid"] for row in f.read_text().splitlines())
print(len(workers), "recorded axis PIDs")
for pid in workers:
    assert not Path("/proc", str(pid)).exists(), pid
for p in Path("/proc").glob("[0-9]*/cwd"):
    try:
        if p.stat().st_uid != os.getuid() or int(p.parent.name) == os.getpid():
            continue
        if p.resolve().is_relative_to(here):
            raise RuntimeError(f"Z4 scratch still in use by {p.parent.name}")
    except OSError:
        pass
print("No remaining axis workers")
