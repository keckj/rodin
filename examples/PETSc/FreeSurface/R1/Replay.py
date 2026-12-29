# Distributed under the Boost Software License, Version 1.0.
"""Independent check of the actual Steel::translate on the E2 snapshot."""
import csv
import json
import os
from pathlib import Path
import numpy as np

source = Path("e2/W7-PETSc_Window")
out = Path("replay")
out.mkdir(exist_ok=True)
m = dict(s.split() for s in (source/"window-failure.txt").read_text().splitlines())
h = float(m["pitch"])
stride = int(m["stride"])
with open(source/"history.csv") as f:
    state = list(csv.DictReader(f))[-1]
assert state["step"] == m["interval"] == "2447"
z = float(state["z"])/.0035


def read(key, path=source, dtype=float):
    return np.loadtxt(path/f"window-failure-{key}.csv", skiprows=1, delimiter=",", dtype=dtype)


x = read("vertices")
ref, start, tapered, repaired = np.hsplit(x, 4)
cells = read("cells", dtype=int)
faces = read("surface", dtype=int)
fixed = (ref == ref.min(axis=0)) | (ref == ref.max(axis=0))
fixed[:, 2] = ref[:, 2] == ref[:, 2].min()
v = np.where(fixed, 0., 1 + np.sin(start))
results = {}


def audit(name, points, bad):
    A = points[cells[:, 1:]] - points[cells[:, :1]]
    det = np.linalg.det(A)
    assert np.flatnonzero(det <= 0).tolist() == bad
    results[name] = dict(minimum=float(det.min()), inverted=bad)
    return det


def totals(det, velocity):
    # P1 element integral is its volume times the arithmetic nodal mean.
    mass = 2*1000*.0035**3*det/6
    impulse = np.sqrt(12300/937)*(mass @ velocity[cells].mean(axis=1))
    return np.array([mass.sum(), impulse[0], impulse[2]])


before = totals(audit("incoming", start, []), v)
audit("tapered", tapered, [1965, 1967, 2020])
audit("repaired", repaired, [2955])
with open(out/"input", "w") as stream:
    print(h, stride, m["interval"], m["centre"], z, m["buffer"], file=stream)
    np.savetxt(stream, np.c_[ref, np.stack((start, v), axis=2).reshape(len(x), 6)], fmt="%.17g")
    for a in cells, faces:
        np.savetxt(stream, a, fmt="%d")
if not (out/"output").exists():
    print(results)
else:
    np.testing.assert_array_equal(read("vertices", out), x)
    with open(out/"output") as f:
        change = np.fromstring(f.readline(), sep=" ")
        pos, speed = np.hsplit(np.loadtxt(f), 2)
    assert np.all(pos[fixed] == ref[fixed]) and np.all(speed[fixed] == 0)
    assert np.all(pos >= ref.min(axis=0)) and np.all(pos[:, :2] <= ref.max(axis=0)[:2])
    buffer = float((out/"retry.csv").read_text().splitlines()[-1].split(",")[1])
    i = np.flatnonzero(ref[:, 0] < ref[:, 0].max())
    d = ref[i, 0] - ref[:, 0].min()
    def envelope(distance):
        t = np.minimum(1, distance/buffer)
        return t*t*(3-2*t)
    expected = np.zeros_like(v)
    expected[i] = (envelope(d)/envelope(d+h))[:, None]*v[i+stride]
    np.testing.assert_allclose(speed, expected, rtol=1e-13)
    j = i[d > buffer]
    np.testing.assert_allclose(pos[j], start[j+stride]-[h, 0, 0], atol=1e-14)
    after = totals(audit("accepted", pos, []), speed)
    residual = after-before-change
    assert np.max(abs(residual)) < 1e-12
    results.update(buffer_R=buffer, net_kg_Ns_Ns=change.tolist(),
                   residual=residual.tolist(), nodes=len(x), cells=len(cells), faces=len(faces))
    print(json.dumps(results, indent=2))
    Path("out/r1-replay.json").write_text(json.dumps(results, indent=2)+"\n")
