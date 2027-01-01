# Distributed under the Boost Software License, Version 1.0.
"""Bind serial workers on a standalone NUMA host, leaving spare physical cores."""

import os
from pathlib import Path


def expand(spec):
    for group in spec.strip().split(","):
        a = group.split("-")
        yield from range(int(a[0]), int(a[-1]) + 1)


def slots():
    root = Path("/sys/devices/system")
    groups = []
    for node in expand(
        Path("/proc/self/status").read_text().split("Mems_allowed_list:")[1].split()[0]
    ):
        cores = {}
        for cpu in expand((root / f"node/node{node}/cpulist").read_text()):
            if cpu in os.sched_getaffinity(0):
                key = (root / f"cpu/cpu{cpu}/topology/thread_siblings_list").read_text()
                cores.setdefault(key, cpu)
        if cores:
            group = [(node, cpu) for cpu in cores.values()]
            groups.append(group[: max(1, len(group) // 2)])
    return [g[i] for i in range(max(map(len, groups))) for g in groups if i < len(g)]


def bind(node, cpu):
    return ["numactl", f"--physcpubind={cpu}", f"--membind={node}"]
