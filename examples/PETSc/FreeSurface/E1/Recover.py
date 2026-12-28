# Distributed under the Boost Software License, Version 1.0.
"""Archive terminal output after losing an attached campaign monitor."""
import json
import os
from pathlib import Path
import shutil
import sys
import time

root = Path(os.environ["Q1"])
archive = Path(os.environ["D1_STORE"])/"runs"


def check():
    active = []
    for path in sorted((root/"runs").iterdir()):
        dest = archive / path.name
        if (dest/"code").exists():
            continue
        samples = path/"placement.jsonl"
        if not samples.exists() or not samples.stat().st_size:
            print(path.name, 'waiting for a PID sample or archive', flush=True)
            active.append(path)
            continue
        record = json.loads(samples.read_text().splitlines()[-1])
        task = Path('/proc')/str(record['pid'])
        history = (path/"history.csv").read_text().splitlines()[-1].split(',')
        live = (task/'cwd').resolve() == path
        print(path.name, record['pid'], 'running' if live else 'stopped',
              history[1], history[4], history[5], flush=True)
        if live:
            active.append(path)
            continue
        # The parent can be in the middle of archiving a result.
        time.sleep(3)
        if (dest/"code").exists():
            continue
        text = (path/"log").read_text().strip().splitlines()
        ok = (text and text[-1] in ('limit','exit','immersed'))
        shutil.copytree(path, dest, dirs_exist_ok=True)
        (dest/"code").write_text('recovered' if ok else 'interrupted')
    return active


while check() and '--wait' in sys.argv:
    time.sleep(40)
