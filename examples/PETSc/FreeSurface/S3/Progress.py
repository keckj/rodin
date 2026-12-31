# Distributed under the Boost Software License, Version 1.0.
"""Summarize accepted histories on this worker node."""
import json
from pathlib import Path
from statistics import median
from collections import defaultdict
import sys

groups = defaultdict(list)
for folder in sorted([*Path('runs').glob('*/*'), *Path('N6/runs').glob('*/*')]):
    meta = json.loads((folder/'meta.json').read_text())
    path = folder/'trace.csv'
    if not path.exists():
        continue
    with path.open() as f:
        header = f.readline().strip().split(',')
        count = 0
        for line in f:
            if line.endswith('\n'):
                count += 1
                last = line
    if not count:
        continue
    x = dict(zip(header,map(float,last.split(','))))
    done = (folder/'result').exists()
    group = (meta['batch'], meta['case'], round(meta['h'],5), meta['step'], meta['outer'])
    rate = 0
    if (folder/'placement').exists():
        rate = count/float((folder/'placement').read_text().splitlines()[-1].split()[0])
    groups[group].append((int(done),count,x['t'],rate))
    if "full" in sys.argv or ('live' in sys.argv and not done):
        print(folder.name, 'end' if done else 'live', count, *("%.5g"%v for v in
            [x['t'], x['z'], x['vx']*meta['U'], x['vz']*meta['U'], x['loadedAbs'], rate]))
for group, values in groups.items():
    finished, steps, tau, rate = zip(*values)
    print(*group, f"{sum(finished)}/{len(values)}", min(steps), max(steps),
          "tau %.3f-%.3f"%(min(tau),max(tau)), "steps/s %.3f"%median(rate))
