# Distributed under the Boost Software License, Version 1.0.
# See accompanying file LICENSE or https://www.boost.org/LICENSE_1_0.txt.
"""Check PETSc_Replay runs on identical motion with no rim, h and r < h.

Pass three fresh run directories in that order. Request MEDIT output at
release and at later times in all three. The first pair must agree exactly
apart from wall clocks. Check conformity by face keys, never by cell number.
"""
import argparse
import csv
from pathlib import Path
import numpy as np


def mesh(file):
    with file.open() as stream:
        assert stream.readline().startswith("MeshVersionFormatted")
        assert stream.readline().startswith("Dimension 3")

        def section(name, width, dtype):
            assert stream.readline().strip() == name
            n = int(stream.readline())
            data = np.loadtxt(stream, dtype=dtype, max_rows=n, ndmin=2)
            assert data.shape == (n, width)
            return data

        vertices = section("Vertices", 4, float)
        faces = section("Triangles", 4, int)
        cells = section("Tetrahedra", 5, int)
        assert stream.readline().strip() == "End"
    return vertices[:, :3], faces, cells


def check(file):
    x, f, c = mesh(file)
    t = c[c[:, 4] == 1, :4] - 1
    s = f[f[:, 3] == 3, :3] - 1
    assert t.min() >= 0 and t.max() < len(x)
    w = x[t]
    det = np.linalg.det(w[:, 1:] - w[:, :1])
    assert det.min() > 0
    keys = np.concatenate([np.delete(t, i, axis=1) for i in range(4)])
    unique, counts = np.unique(np.sort(keys, axis=1), return_counts=True, axis=0)
    assert counts.max() == 2
    exterior = unique[counts == 1]
    wall = np.zeros(len(exterior), bool)
    for j, bound in [(0, -8), (0, 24), (1, 0), (1, 10), (2, -10)]:
        wall |= np.all(np.abs(x[exterior, j] - .0262 * bound) < 1.e-13, axis=1)
    actual = exterior[~wall]
    assert len(actual) == len(s)
    assert set(map(tuple, actual)) == set(map(tuple, np.sort(s, axis=1)))
    lengths = np.linalg.norm(x[s] - x[np.roll(s, 1, axis=1)], axis=2)
    print(file, len(t), len(s), det.min(), lengths.max())
    return np.r_[det.sum() / 6, det @ w.mean(axis=1) / 6]


def rows(directory):
    with (directory / "history.csv").open() as stream:
        data = list(csv.DictReader(stream))
    for row in data:
        del row["wall"]
    assert data and float(data[-1]["time"]) >= .004
    return data


def regression(plain, monitor, refined, pitch, deep):
    assert rows(plain) == rows(monitor)
    assert (plain / "cuts.csv").read_bytes() == (monitor / "cuts.csv").read_bytes()
    history = rows(refined)
    rim = np.genfromtxt(refined / "rim.csv", delimiter=",", names=True)
    assert len(history) == len(rim)
    assert rim["new"].sum() > rim["new"][0] > 0
    assert rim["maxR"].max() <= 1.5 * pitch + 1.e-14
    assert rim["loss_J"].min() >= -1.e-11
    for key in ["px", "pz", "mismatch"]:
        assert max(abs(float(r[key])) for r in history) < 1.e-8
    for p in (plain, monitor, refined):
        assert (p / "step-0.mesh").exists()
    base = check(plain / "step-0.mesh")
    np.testing.assert_allclose(check(refined / "step-0.mesh"), base,
                               atol=1.e-12, rtol=0)
    later = sorted(refined.glob("step-*.mesh"),
                   key=lambda p: int(p.stem.split("-")[1]))
    assert len(later) > 1
    for file in later[1:]:
        assert abs(check(file)[0] - base[0]) < 1.e-10
    if deep is not None:
        rows(deep)
        a = mesh(refined / "step-0.mesh")
        b = mesh(deep / "step-0.mesh")
        assert len(b[2]) > len(a[2])

        def surface(mesh_data):
            x, faces, _ = mesh_data
            return x[faces[faces[:, 3] == 3, :3] - 1]

        np.testing.assert_array_equal(surface(a), surface(b))
        np.testing.assert_allclose(check(deep / "step-0.mesh"), base,
                                   atol=1.e-12, rtol=0)
        for file in later[1:]:
            assert abs(check(deep / file.name)[0] - base[0]) < 1.e-10
    print("Rim regression passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for label in ["plain", "monitor", "refined"]:
        parser.add_argument(label, type=Path)
    parser.add_argument("--pitch", type=float, default=.10)
    parser.add_argument("--deep", type=Path)
    regression(**vars(parser.parse_args()))
