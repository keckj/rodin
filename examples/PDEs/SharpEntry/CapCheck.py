# Distributed under the Boost Software License, Version 1.0.
"""Preliminary gate on complete primary intervals and available controls."""

from pathlib import Path
import numpy as np
from CapRecords import Record


def fifths(u, tag):
    a = Path(f"runs/capMain/{u}-{tag}")
    b = Path(f"runs/capExtend/{u}-{tag}")
    if not (a / "code").exists() or (a / "code").read_text() != "0":
        return np.array([])
    paths = [a]
    if (b / "history.csv").exists() and (b / "history.csv").stat().st_size > 1000:
        paths.append(b)
    t, j = np.vstack(
        [
            np.loadtxt(p / "history.csv", skiprows=1, usecols=(1, 4), delimiter=",", ndmin=2)
            for p in paths
        ]
    ).T
    return (
        np.diff(np.r_[0, np.interp(np.arange(1, int(t[-1] * 5 + 1e-8) + 1) / 5, t, j)]) * 10 / np.pi
    )


for u in (2, 4, 6):
    y = np.array([r["L"] for r in Record(Path(f"V{u}_rigid_R2964.csv")).rows()])
    x = fifths(u, "base")
    n = min(len(x), len(y))
    print(u, "means", x[:5].mean(), y[:5].mean(), x[:n].mean(), y[:n].mean(), "fifths", x)
    assert n >= 5 and all(abs(x[:n] - y[:n]) <= np.maximum(0.08, 0.2 * y[:n]))
    for k in (n, 5):
        assert abs(x[:k].mean() / y[:k].mean() - 1) <= 0.15
    for tag in "mid fine step slow wide start cut".split():
        w = fifths(u, tag)
        k = min(len(w), n)
        print(tag, k, np.max(abs(w[:k] - x[:k])) if k else "-")
        assert all(abs(w[:k] - x[:k]) <= np.maximum(0.05, 0.1 * y[:k]))
