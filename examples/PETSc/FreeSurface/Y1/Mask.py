# Distributed under the Boost Software License, Version 1.0.
"""Reserve cores assigned after the original launch for any further work."""
import json
import os
from pathlib import Path
import sys

occupied = set()
for line in (Path(os.environ["D1_STORE"])/"logs/affinity.jsonl").read_text().splitlines():
    occupied.add(json.loads(line)["cpu"])
os.sched_setaffinity(0, os.sched_getaffinity(0) - occupied)
os.execvp("bash", ["bash", *sys.argv[1:]])
