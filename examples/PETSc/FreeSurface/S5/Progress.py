# Distributed under the Boost Software License, Version 1.0.
"""Show timing, actual placement and recent progress in the scratch tree."""
import json
from pathlib import Path
import sys
import time

print('UTC',time.strftime('%F %T',time.gmtime()))
for file in sorted(Path().glob("N*/runs/*/*/meta.json")):
    folder = file.parent
    meta = json.loads(file.read_text())
    if (folder/'result').exists() and 'all' not in sys.argv:
        continue
    lines = (folder/'trace.csv').read_bytes().split(b'\n')[1:-1]
    if not lines or not (folder/'placement').exists():
        continue
    dt, node, cpu, actual, local, remote, usage, rate = (folder/'placement').read_text().splitlines()[-1].split()
    if (folder/"affinity.json").exists():
        cpu = json.loads((folder/"affinity.json").read_text())["after"]
    last = lines[-1].split(b',')
    print(f"{meta['batch']:10} {meta['case']} {len(lines):4} {len(lines)*meta['step']*.001:7.3f} ms",
          f"{float(dt)/len(lines):5.2f} s/step {int(last[29]):4} sweeps",
          f"CPU {actual}/{cpu} {float(usage):.3f} pages {local}+{remote}", 'done' if (folder/'result').exists() else '')
