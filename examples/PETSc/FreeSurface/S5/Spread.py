# Distributed under the Boost Software License, Version 1.0.
"""Spread live S5 processes within their memory domain on the dedicated node."""
from collections import defaultdict
import json
import os
from pathlib import Path
import sys
import time
from placement import slots

root = Path(os.environ["Q1"])
assert Path.cwd() == root
groups = defaultdict(lambda: defaultdict(list))
workers = defaultdict(list)
for node, cpu in slots():
    cache = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache/index3/shared_cpu_list")
    groups[node][cache.read_text().strip()].append(cpu)
for file in root.glob('N*/runs/*/*/meta.json'):
    folder = file.parent
    m = json.loads(file.read_text())
    pid = m['pid']
    assert m['job'] == os.environ['OAR_JOB_ID']
    if (folder/'result').exists():
        continue
    path = Path('/proc')/str(pid)
    assert path.stat().st_uid == os.getuid()
    assert (path/'exe').resolve() == root/'SoftEntry' and (path/'cwd').resolve() == folder
    assert os.sched_getaffinity(pid) == {m['cpu']}
    trace = (folder/'trace.csv').read_bytes().split(b'\n')
    nodes = int(trace[1].split(b',')[30])
    workers[m['domain']].append((nodes,-m['step'],m['mesh'],pid,m['cpu'],folder))
for domain, entries in sorted(workers.items()):
    caches = sorted(groups[domain].items())
    assert len(entries) <= sum(len(c) for _,c in caches)
    # Give the largest grids sole use of their cache where possible.
    for j, (nodes, step, mesh, pid, cpu, folder) in enumerate(sorted(entries, reverse=True)):
        k = j if j < len(caches) else len(caches)-1-(j-len(caches))%len(caches)
        cache, cores = caches[k]
        target = cores.pop()
        assert target not in {e[4] for e in entries}
        trace = (folder/'trace.csv').read_bytes().split(b'\n')[1:-1]
        print(domain,pid,cpu,target,cache,nodes,len(trace))
        if '--apply' in sys.argv:
            with (folder/'affinity.json').open('x') as out:
                info = dict(domain=domain, pid=pid, before=cpu, after=target, cache=cache,
                            steps=len(trace), samples=len((folder/'placement').read_text().splitlines()),
                            clock=time.time())
                os.sched_setaffinity(pid,{target})
                assert os.sched_getaffinity(pid) == {target}
                json.dump(info,out)
