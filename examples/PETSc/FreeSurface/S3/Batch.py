# Distributed under the Boost Software License, Version 1.0.
"""Run independent shots using D1 topology and the S2 placement monitor."""
from collections import Counter, defaultdict
import fcntl
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
from placement import slots, bind

soft = dict(A=(16.35, 15.6), B=(13.2, 24.2), V2=(21.32, 31.91))
steel = dict(W1=(58.58, 1.04), W2=(58.41, 2.60), W3=(58.66, 3.69), W4=(56.69, 4.53))
laws = ('off', 'vent', 'bound', 'on')


def matrix():
    for case, (u, a) in soft.items():
        for law in laws:
            for h in (.1, .0625, .05):
                for us in (50, 25):
                    batch = ('first' if case != 'V2' and law in laws[:2] and h != .05
                             else 'fine' if h == .05 else 'rest')
                    yield batch, case, u, a, law, h, us, 4, 4
            yield 'wide', case, u, a, law, .0625, 25, 8, 4
            yield 'mesh', case, u, a, law, .0625, 25, 4, 6
    for case, (u, a) in steel.items():
        for law in laws:
            yield 'main', case, u, a, law, .04, .01, 4, None
            if law in laws[:2] and case in ('W2', 'W4'):
                for h, dt, outer in [(1/30, .005, 4), (1/30, .01, 4), (.04, .005, 4), (.04, .01, 8)]:
                    yield 'refine', case, u, a, law, h, dt, outer, None


def launch(name):
    root = Path(os.environ["Q1"])
    store = Path(os.environ["STORE"])/"runs"/name
    jobs = [row for row in matrix() if row[0] == name]
    if not jobs:
        raise ValueError(name)
    groups = defaultdict(list)
    locks = {}
    chosen = []
    for node, cpu in slots():
        lock = (root/f"slot-{cpu}").open("a")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.close()
            continue
        groups[node].append(cpu)
        locks[cpu] = lock
        chosen.append((node, cpu))
        if len(locks) == len(jobs):
            break
    if len(locks) < len(jobs):
        raise RuntimeError("Insufficient free physical cores")
    print(socket.gethostname(), os.environ['OAR_JOB_ID'], os.getpid(), dict(groups))
    # Material loads ../../../ball4h.mesh. Use an isolated root for the N6 check.
    base = root
    if name == 'mesh':
        base = root/'N6'
        base.mkdir()
        shutil.copyfile(root/'ball6h.mesh', base/'ball4h.mesh')
    dest = base/'runs'/name
    dest.mkdir(parents=True)
    store.mkdir()
    workers = {}
    for (_, case, u, a, law, h, step, outer, n), (node, cpu) in zip(jobs, chosen, strict=True):
        env = dict(os.environ, OMP_PROC_BIND="true")
        controls = {}
        if n:
            exe = 'SoftEntry'
            controls.update(S2_LAW=law, S1_CONTINUE='1', S1_REGRID='1', S3_RAYS='1')
            tokens = ('trace', 'soft', .0262, u, a, 0, h, 2*h, outer,
                      .03*u/.0262, step*1.e-6*u/.0262, 35, 0)
        else:
            exe = 'PowerEntry'
            tokens = ('tail', law, 'both', 'dual', u, 'tail', .0035, u, a,
                      .001397, h, 2*h, outer, 80, step, 35, 0)
        env.update(controls)
        label = f"{case}-{law}-{h:.6g}-{step}-{outer}"
        folder = dest/label
        folder.mkdir()
        args = bind(node, cpu) + [str(root/exe)]
        (folder/'input').write_text(' '.join(map(str, tokens))+'\n')
        (folder/'command').write_text(' '.join([f"{k}={v}" for k, v in controls.items()]+args)+'\n')
        with (folder/'input').open() as stdin, (folder/'log').open('w') as log:
            proc = subprocess.Popen(args, cwd=folder, stdin=stdin, stdout=log,
                                    stderr=subprocess.STDOUT, env=env)
        workers[proc] = folder, node, cpu, time.monotonic()
        data = dict(batch=name, case=case, law=law, U=u, down=a, h=h, step=step, outer=outer,
                    mesh=n, node=socket.gethostname(), job=os.environ['OAR_JOB_ID'],
                    domain=node, cpu=cpu, pid=proc.pid)
        (folder/'meta.json').write_text(json.dumps(data)+'\n')
        print(label, proc.pid, node, cpu)
    while workers:
        time.sleep(3)
        for proc, (folder, node, cpu, start) in list(workers.items()):
            elapsed = time.monotonic() - start
            if proc.poll() is None:
                base = Path(f"/proc/{proc.pid}")
                try:
                    pages = Counter()
                    for line in (base/'numa_maps').read_text().splitlines():
                        if 'anon=' in line:
                            for word in line.split():
                                if word.startswith('N') and '=' in word:
                                    pages[int(word[1:].split('=')[0])] += int(word.split('=')[1])
                    stat = (base/'stat').read_text().split()
                    ticks = int(stat[13])+int(stat[14])
                    size = sum(p.stat().st_size for p in folder.glob('*.csv'))
                    with (folder/'placement').open('a') as f:
                        print(elapsed, node, cpu, stat[38], pages[node], sum(pages.values())-pages[node],
                              ticks/os.sysconf('SC_CLK_TCK')/elapsed, size/elapsed, file=f)
                except (OSError, ValueError, IndexError):
                    pass
                continue
            del workers[proc]
            locks[cpu].close()
            status = folder/'trace.status'
            result = status.read_text().strip() if status.exists() else ''
            (folder/'result').write_text(f"{proc.returncode} {elapsed} {result}\n")
            shutil.copytree(folder, store/folder.name)
            print(folder.name, proc.returncode, elapsed, result, (folder/'log').read_text()[-160:])


if __name__ == '__main__':
    launch(sys.argv[1])
