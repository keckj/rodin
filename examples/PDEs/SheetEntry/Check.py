# Distributed under the Boost Software License, Version 1.0.
"""Check angular coupling on a stationary cylinder with a wavy top."""

import csv
import numpy as np
from Volume import Volume
from Sheet import Sheet
from Meridian import line


def test(count, intervals, amplitude, full, method="harmonic"):
    angles = np.linspace(0, np.pi, intervals + 1)

    def profile(a):
        top = line((0, 0), (1, 0), count)
        r = top[:, 0]
        top[:, 1] = amplitude * np.cos(a) * r * (1 - r * r)
        return [
            top,
            line((1, 0), (1, -1), count),
            line((1, -1), (0, -1), count),
            line((0, -1), (0, 0), count),
        ]

    v = Volume([profile(a) for a in angles], method, full)
    rng = np.random.default_rng(42)
    a, b = rng.normal(size=(2, intervals + 1, 19))
    derivative = np.zeros_like(b)
    derivative[1:-1] = (b[2:] - b[:-2]) / (2 * v.step)
    np.testing.assert_allclose(
        v.weights @ (a * derivative), v.weights @ (Sheet.adjoint(a, v) * b), atol=2e-14
    )
    fixed = np.concatenate([p.ids[:-1] for p in v.parts[0][:3]])
    fixed = np.r_[fixed, v.parts[0][2].ids[-1]]
    exact = v.x[:, :, 0] * np.cos(angles[:, None])
    zero = np.zeros_like(exact)
    u = v.solve(fixed, exact[:, fixed], zero)
    magnitude = v.weights @ np.sum(v.apply(u) * u, axis=1)
    err = np.linalg.norm(u - exact) / np.linalg.norm(exact)
    deficit = abs(magnitude / np.pi - 1)
    null = np.max(abs(v.apply(np.ones_like(exact))))
    assert null < 1e-10
    return dict(
        n=count,
        intervals=intervals,
        amplitude=amplitude,
        full=full,
        map=method,
        size=v.n,
        error=err,
        energyError=deficit,
        null=null,
        residual=v.residual,
    ), u


if __name__ == "__main__":
    rows = []
    for n in [3, 6, 12, 24]:
        a, u = test(n, n, 0.0, False)
        b, w = test(n, n, 0.0, True)
        np.testing.assert_allclose(w, u, atol=2e-11, rtol=0.0)
        rows.extend([a, b])
        for method in ["harmonic", "1"]:
            c, _ = test(n, n, 0.12, True, method)
            rows.append(c)
            print(c, flush=True)
    for k in range(4):
        assert np.all(np.diff([r["error"] for r in rows[k::4]]) < 0)
    with open("out/z7-harmonic.csv", "w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
