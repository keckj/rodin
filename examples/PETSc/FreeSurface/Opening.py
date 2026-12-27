# Distributed under the Boost Software License, Version 1.0.
"""Kinematic sign of the diagonal hold correction on archived fitted meshes."""
import csv
import sys
from pathlib import Path
from collections import defaultdict
import numpy as np


def mesh(path):
    data = path.read_bytes()
    i = data.index(b'\nTriangles\n')
    j = data.index(b'\nTetrahedra\n')
    xyz = np.fromstring(data[:i].split(b'\n', 4)[-1], sep=' ').reshape(-1, 4)
    t = np.fromstring(data[i:j].split(b'\n', 3)[-1], sep=' ', dtype=int).reshape(-1, 4)
    f = t[t[:, 3] == 3, :3] - 1
    a, b, c = xyz[f, :3].transpose(1, 0, 2)
    # Twice the half-tank support area in mm^2.
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)*1.e6
    edges = {}
    adjacent = [[] for _ in f]
    air = set()
    for k, tri in enumerate(f):
        for l in range(3):
            edge = tuple(sorted((tri[l-1], tri[l])))
            if edge in edges:
                other = edges.pop(edge)
                adjacent[k].append(other)
                adjacent[other].append(k)
            else:
                edges[edge] = k
    for (a, b), k in edges.items():
        if xyz[a, 1] != 0 or xyz[b, 1] != 0:
            air.add(k)
    return {tuple(t): i for i, t in enumerate(f)}, area, adjacent, air


def inspect(d, pitch):
    h = np.genfromtxt(d/'history.csv', names=True, delimiter=',').view(np.recarray)
    dt = h.time[1]
    stride = round(.001/dt)
    tol = pitch*.0262*.001
    gap, loaded = defaultdict(dict), defaultdict(set)
    for f in csv.DictReader((d/'faces.csv').open()):
        k = int(f['step'])
        t = tuple(int(f[i]) for i in 'ijk')
        gap[k][t] = min(float(f['gap_m']), gap[k].get(t, np.inf))
    for f in csv.DictReader((d/'cuts.csv').open()):
        loaded[int(f['step'])].add(tuple(int(f[i]) for i in 'ijk'))
    tau = .004/(-h.vz[0]+np.sqrt(h.vz[0]**2+.004*9.81))
    rows = []
    last = max(gap, default=0)
    for k in range(len(h)-1):
        if k % stride == 0 and k <= last:
            j = k//stride
            ids, a0, adj, rim = mesh(d/f'step-{j*1000}.mesh')
            ids1, a1, _, _ = mesh(d/f'step-{(j+1)*1000}.mesh')
            assert len(ids) == len(ids1)
        w = (k % stride)/stride
        area = (1-w)*a0+w*a1
        # The MMG repair pins the entire surface, retaining the ordering.
        def number(t):
            return ids[t] if t in ids else ids1[t]
        wet = {number(t) for t, g in gap[k].items() if abs(g) <= tol}
        still = {number(t) for t, g in gap[k+1].items() if abs(g) <= tol}
        seen = {number(t) for t in gap[k+1]}
        compression = {number(t) for t in loaded[k+1]}
        opening = wet - still
        blocked = wet & still & compression
        def enclosed(barrier):
            if not opening:
                return set()
            reached = rim - barrier
            stack = list(reached)
            while stack:
                for neighbor in adj[stack.pop()]:
                    if neighbor not in reached and neighbor not in barrier:
                        reached.add(neighbor)
                        stack.append(neighbor)
            return opening - reached
        def measure(group):
            return area[list(group)].sum() if group else 0.
        rows.append(dict(start_ms=(h.time[k]-tau)*1000, step=k+1, wet=measure(wet),
                         opening=measure(opening), enclosed=measure(enclosed(blocked)),
                         closedRim=measure(enclosed(wet & still)),
                         lost=measure(opening-seen), alsoLoaded=measure(opening & compression),
                         remesh=int(h.fits[k+1] != h.fits[k])))
    with open(f'report/q5-{d.name}.csv', 'w') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(d.name, 'step count', len(rows), 'remesh', max(h.fits), 'dt', dt)
    for name in ('wet', 'opening', 'enclosed', 'closedRim', 'lost', 'alsoLoaded'):
        a = np.array([row[name] for row in rows])
        print(name, 'max mm²', a.max(), 'steps', np.count_nonzero(a), 'mm² ms',
              sum(a)*dt*1000, 'cap speed', sum(a)*dt*.099/(2*h.ballmass[0]))


for arg in sys.argv[1:]:
    inspect(Path(arg), .15 if 'n8' in arg else .20)
