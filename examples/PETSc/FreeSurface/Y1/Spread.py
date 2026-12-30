# Distributed under the Boost Software License, Version 1.0.
"""Spread existing serial solves across last-level caches on their own NUMA node."""
import json
import os
from collections import defaultdict
from pathlib import Path
import time
from placement import slots

root = Path(os.environ["Q1"])
archive = Path(os.environ["D1_STORE"])
domains = defaultdict(lambda: defaultdict(list))
for node, cpu in slots():
    cache = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache")
    shared = max((index / "shared_cpu_list" for index in cache.glob("index*")),
                 key=lambda f: int((f.parent/"level").read_text()))
    domains[node][shared.read_text().strip()].append(cpu)

# All batches have launched. Only live, previously sampled Y1 processes
# are candidates. Preserve the existing strict memory policy.
groups = defaultdict(list)
for path in sorted((root / "runs").iterdir()):
    if (archive/"runs"/path.name/"code").exists() or not (path/"placement.jsonl").exists():
        continue
    rec = json.loads((path/"placement.jsonl").read_text().splitlines()[-1])
    groups[rec["node"]].append((path, rec))


def verify(path, rec):
    proc = Path("/proc")/str(rec["pid"])
    if not proc.is_dir():
        return False
    assert proc.stat().st_uid == os.getuid()
    assert (proc/"cwd").resolve() == path
    assert (proc/"exe").resolve().parent == root
    assert len(list((proc/"task").iterdir())) == 1
    assert os.sched_getaffinity(rec["pid"]) == {rec["cpu"]}
    return True


for node, group in groups.items():
    by_cache = domains[node]
    print(node, dict(by_cache), len(group))
    assert all(any(rec["cpu"] in cpus for cpus in by_cache.values()) for _,rec in group)
    for path, rec in group:
        verify(path, rec)

with (archive/"logs"/"affinity.jsonl").open("a") as out:
    for node, group in groups.items():
        by_cache = domains[node]
        busy = {rec["cpu"] for _,rec in group}
        for cache, cpus in by_cache.items():
            peers = [(path, rec) for path,rec in group if rec["cpu"] in cpus]
            peers.sort(key=lambda t: float(t[1]["rate"]))
            for path, rec in peers:
                target = min(by_cache.values(), key=lambda c: len(set(c)&busy))
                if len(set(target)&busy)+1 >= len(set(cpus)&busy):
                    break
                new = next(cpu for cpu in target if cpu not in busy)
                if not verify(path, rec):
                    continue
                pid = rec["pid"]
                when = time.time()
                os.sched_setaffinity(pid, {new})
                assert os.sched_getaffinity(pid) == {new}
                busy.remove(rec["cpu"])
                busy.add(new)
                change = dict(run=path.name, pid=pid, node=node, old=rec["cpu"], cpu=new,
                              wall=when, sample=rec["elapsed"], rate=rec["rate"])
                print(json.dumps(change), file=out, flush=True)
                print(change)
