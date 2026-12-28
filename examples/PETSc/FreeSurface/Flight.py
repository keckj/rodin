# Distributed under the Boost Software License, Version 1.0.
# See accompanying file LICENSE or https://www.boost.org/LICENSE_1_0.txt.
"""Compare matched skip runs with a fixed step and with --flight."""
import argparse
from pathlib import Path
import numpy as np
from Rim import mesh


def history(directory):
    a = np.genfromtxt(directory / "history.csv", delimiter=",", names=True)
    assert a["time"][-1] == .030
    assert a["jmin"].min() > 0
    assert max(np.hypot(a["px"], a["pz"])) < 1.e-7
    return a


def solid(directory, us):
    x, _, c = mesh(directory / f"step-{us}.mesh")
    return x[c[c[:, 4] == 7, :4].min() - 1:]


def compare(fixed, flight):
    a, b = history(fixed), history(flight)
    with (flight / "dry.txt").open() as stream:
        start, nodes, step = map(int, stream.readline().split())
        state = np.loadtxt(stream)
    assert state.shape == (nodes, 7) and np.all(state[:, 6] > 0)
    assert start % 100000 == 0
    assert step < len(b) - 1
    ta, tb = [np.rint(h["time"] * 1.e9).astype(int) for h in (a, b)]
    assert tb[step] == start
    np.testing.assert_array_equal(np.diff(tb[step:]), 100000)
    last = np.flatnonzero(b["wet"] > 0)[-1]
    assert last < step and start - tb[last] >= 1000000
    assert tb[1] < 100000
    np.testing.assert_array_equal(np.diff(ta), tb[1])
    for key in a.dtype.names:
        if key != "wall":
            np.testing.assert_array_equal(a[key][:step+1], b[key][:step+1])
    assert (fixed / "cuts.csv").read_bytes() == (flight / "cuts.csv").read_bytes()
    for h in (a, b):
        assert np.all(h["wet"][step:] == 0)
        assert min(h["bottom"][step:]) > 0 and min(h["vz"][step:]) > 0
        for key in ("ix", "iz"):
            np.testing.assert_array_equal(h[key][step:], h[key][step])
    k = np.searchsorted(ta, tb[step:])
    np.testing.assert_array_equal(ta[k], tb[step:])
    for key in ("x", "z", "vx", "vz", "bottom", "jmin", "solid", "loss"):
        np.testing.assert_allclose(a[key][k], b[key][step:], rtol=0, atol=1.e-9)
    for us in range(0, 30001, 1000):
        x, y = solid(fixed, us), solid(flight, us)
        assert len(y) == nodes
        np.testing.assert_allclose(x, y, rtol=0, atol=1.e-10)
    print("Matched contact and solid states, water step changed at", start, "ns")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixed", type=Path)
    parser.add_argument("flight", type=Path)
    args = parser.parse_args()
    compare(args.fixed, args.flight)
