#!/usr/bin/env python3
"""Bind a compiler or one serial PETSc run before it allocates any data."""
import os
from pathlib import Path
import sys

def expand(spec):
    for group in spec.split(','):
        ends = list(map(int, group.split('-')))
        yield from range(ends[0], ends[-1]+1)

def slots():
    allowed = open('/proc/self/status').read().split('Mems_allowed_list:')[1].split()[0]
    groups = []
    for node in expand(allowed):
        cores = {}
        root = Path('/sys/devices/system')
        for cpu in expand((root / f'node/node{node}/cpulist').read_text()):
            if cpu in os.sched_getaffinity(0):
                key = (root / f'cpu/cpu{cpu}/topology/thread_siblings_list').read_text()
                cores.setdefault(key, cpu)
        if cores:
            groups.append([(node, cpu) for cpu in cores.values()])
    # Round-robin across allowed domains, one slot per physical core.
    return [g[i] for i in range(max(map(len, groups))) for g in groups if i < len(g)][:int(os.getenv('SLOT_LIMIT',len(os.sched_getaffinity(0))))]

def bind(node, cpu):
    return ['hwloc-bind', '--physical', '--cpubind', f'pu:{cpu}',
            '--membind', f'node:{node}', '--strict', '--', 'taskset', '-c', str(cpu)]

if __name__ == '__main__':
    workers = slots()[int(os.getenv('COMPILE_OFFSET', '0')):]
    if len(sys.argv) == 1:
        print(len(workers))
    else:
        import fcntl
        for node, cpu in workers:
            fd = os.open(f'{os.environ["Q1"]}/slot-{cpu}', os.O_CREAT | os.O_RDWR, 0o600)
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                os.close(fd)
                continue
            os.set_inheritable(fd, True)
            os.execvp('hwloc-bind', bind(node, cpu) + sys.argv[1:])
        sys.exit('No free compiler slot')
