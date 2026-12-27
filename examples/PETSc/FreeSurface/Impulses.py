# Distributed under the Boost Software License, Version 1.0.
"""Integrate signed loads on the ball in PETSc_Entry skip runs."""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np


def direction(b, z):
    """Angle in degrees back from vertical for a nonzero impulse."""
    return np.degrees(np.arctan2(b, z)) if np.hypot(b, z) > 1.e-10 else ''


def bins(directory, gap):
    """Sum compression, rear pull and forward pull per mass in m/s."""
    h = np.genfromtxt(directory/'history.csv', names=True, delimiter=',').view(np.recarray)
    mass = h.ballmass[0]
    # Time in ms from nominal ballistic tangency, gap in mm.
    t = 1000*h.time - 2*gap/(-h.vz[0]+np.sqrt(h.vz[0]**2+.002*gap*9.81))
    load = np.zeros((len(t), 3, 2))
    with (directory/'cuts.csv').open() as stream:
        for row in csv.DictReader(stream):
            step = int(row['step'])
            if step >= len(t):
                raise ValueError(f'{directory} has a cut without a completed step')
            normal = float(row['normal'])
            nx, nz = float(row['nx']), float(row['nz'])
            part = 0 if normal >= 0 else (1 if nx < 0 else 2)
            load[step, part] += normal*np.array([nx, -nz])/mass
    # History measures the load independently on the material.
    net = load.sum(axis=1).cumsum(axis=0)
    if not np.allclose(net, np.c_[-h.ix, h.iz]/mass, atol=1.e-9, rtol=1.e-9):
        raise ValueError(f'{directory} cuts and history disagree')

    def window(start, end):
        # Split straddling intervals. Put pre-tangency load in the first bin.
        left = start if start else min(t[0], 0)
        overlap = np.minimum(end, t[1:]) - np.maximum(left, t[:-1])
        w = np.maximum(overlap, 0)/np.diff(t)
        impulse = np.einsum('t,tij->ij', w, load[1:])
        b, z = impulse.sum(axis=0)
        return [directory.name, start, end, b, z, direction(b, z), *impulse.ravel()]

    for i in range(int(np.ceil(t[-1]))):
        yield window(i, min(i+1, t[-1]))
    yield window(0, t[-1])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gap', type=float, default=2, help='physical clearance in mm')
    parser.add_argument('runs', type=Path, nargs='+')
    args = parser.parse_args()
    if not args.gap >= 0:
        parser.error('expected a nonnegative gap')
    out = csv.writer(sys.stdout)
    out.writerow(['run', 'start_ms', 'end_ms', 'B', 'Z', 'tilt_deg', 'push_B', 'push_Z',
                  'rear_pull_B', 'rear_pull_Z', 'forward_pull_B', 'forward_pull_Z'])
    for run in args.runs:
        out.writerows(bins(run, args.gap))
