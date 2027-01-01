# Distributed under the Boost Software License, Version 1.0.
"""Independent S5 vent shots on bound physical cores."""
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

soft = dict(A=(16.35, 15.6), B=(13.2, 24.2))
# Pitch, microseconds, minimum radius, solid resolution.
settings = dict(
    coarse=(.0625, 25, 4, 4), base=(.05, 25, 4, 4), pitch=(.04, 25, 4, 4),
    finer=(1/30, 25, 4, 4), half=(.05, 12.5, 4, 4), quarter=(.05, 6.25, 4, 4),
    size8=(.05, 25, 8, 4), size10=(.05, 25, 10, 4), size12=(.05, 25, 12, 4),
    mesh6=(.05, 25, 4, 6), mesh8=(.05, 25, 4, 8), chart=(.05, 25, 4, 4),
    radial=(.05, 25, 4, 4),
    h50=(.05, 12.5, 12, 6), h40=(.04, 12.5, 12, 6), joint=(1/30, 12.5, 12, 6),
    t40=(.04, 25, 12, 6), t33=(1/30, 25, 12, 6), short=(.04, 6.25, 12, 6),
    r8=(1/30, 12.5, 8, 6), r10=(1/30, 12.5, 10, 6),
    n4=(1/30, 12.5, 12, 4), n8=(1/30, 12.5, 12, 8),
    angular=(1/30, 25, 4, 4), layers=(.05, 25, 4, 4),
    angular40=(.04, 25, 4, 4), layers40=(.05, 25, 4, 4),
)


def chart(name):
    return 6 if name == 'chart' else 2.4


def radial(name, h):
    if name.startswith("angular"):
        return .1
    if name.startswith("layers"):
        return .08 if name == "layers40" else 1/15
    return h if name == 'radial' else 2*h


def matrix():
    for name, (h, step, outer, n) in settings.items():
        for case, (u, a) in soft.items():
            yield name, case, u, a, 'vent', h, step, outer, n


def launch(batch):
    root = Path(os.environ["Q1"])
    store = Path(os.environ["STORE"])/"runs"
    jobs = [row for row in matrix() if row[0] in batch]
    if len(jobs) != len(batch)*len(soft):
        raise ValueError(batch)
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
    workers = {}
    for (name, case, u, a, law, h, step, outer, n), (node, cpu) in zip(jobs, chosen, strict=True):
        base = root/f"N{n}"
        base.mkdir(exist_ok=True)
        if not (base/'ball4h.mesh').exists():
            shutil.copyfile(root/f'ball{n}h.mesh', base/'ball4h.mesh')
        dest = base/'runs'/name
        dest.mkdir(exist_ok=True, parents=True)
        (store/name).mkdir(exist_ok=True)
        env = dict(os.environ, OMP_PROC_BIND="true")
        controls = dict(S2_LAW=law, S1_CONTINUE='1', S1_REGRID='1', S3_RAYS='1',
                        S5_CHART=str(chart(name)))
        tokens = ('trace', 'soft', .0262, u, a, 0, h, radial(name, h), outer,
                  .03*u/.0262, step*1.e-6*u/.0262, 35, 0)
        exe = 'SoftEntry'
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
        print(name, label, proc.pid, node, cpu)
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
            shutil.copytree(folder, store/folder.parent.name/folder.name)
            print(folder.parent.name, folder.name, proc.returncode, elapsed, result, (folder/'log').read_text()[-160:])


if __name__ == '__main__':
    launch(sys.argv[1:])
