# Distributed under the Boost Software License, Version 1.0.
"""Independent checks using only saved surface positions, velocities and cut data."""

from pathlib import Path
import numpy as np
from Reduce import history, write


def snapshot(path):
    with np.load(path) as a:
        t = float(a["t"])
        p = a["f"][-1]
        point = p[0, :2]
        origin = np.array([0.0, 1 - t])
        r = point - origin
        theta = np.arctan2(r[0], -r[1])
        tangent = np.array([-r[1], r[0]]) / np.linalg.norm(r)
        top = np.linalg.norm(r) - 1
        low = np.linalg.norm(a["wall"][-1, -1] - origin) - 1
        tipSpeed = (a["vel"][-1, 0, :2] + [3.0, 1.0]) @ tangent
        np.testing.assert_allclose(
            [theta, top], [a["theta"][-1, -1], a["gap"][-1]], atol=2e-13, rtol=0.0
        )
        x, z = p[1, :2] - point
        chord = -(x * tangent[0] + z * tangent[1]) / np.hypot(x, z)
        return np.array([t, theta, low, top, a["q"][-1], tipSpeed, chord])


def faces(folder):
    files = sorted(folder.glob("surface-*.npz"))
    if len(files) < 2:
        return
    data = np.array([snapshot(f) for f in files])
    for u, v in zip(data[:-1], data[1:]):
        if v[0] <= u[0]:
            continue
        m = (u + v) * 0.5
        speed = (v[1] - u[1]) / (v[0] - u[0])
        yield dict(
            phase=folder.parent.name,
            run=folder.name,
            start=u[0],
            end=v[0],
            inner=v[2],
            outer=v[3],
            width=v[3] - v[2],
            chord=v[6],
            theta=v[1],
            angularSpeed=speed,
            q=m[4],
            faceSpeed=m[5],
            relativeMid=m[4] - (1 + 0.5 * (m[2] + m[3])) * speed,
            relativeInner=m[4] - (1 + m[2]) * speed,
            relativeOuter=m[4] - (1 + m[3]) * speed,
            relativeSurface=m[5] - (1 + m[3]) * speed,
        )


def last(folder):
    a = history(folder / "history.csv")
    if len(a["t"]) < 2:
        return

    def avg(k):
        return 0.5 * (a[k][1:] + a[k][:-1])

    omega = np.diff(a["angleRear"]) / np.diff(a["t"])
    q = avg("qRear")
    inside = avg("lipLift")
    outside = avg("outerRear")
    out = q - omega * (1 + (inside + outside) / 2)
    np.testing.assert_allclose(out, a["outward"][1:], rtol=1.0e-10, atol=1.0e-10)
    if "persistent rear inflow" in (folder / "log").read_text():
        assert np.all(out[-5:] < 0.0)
    if "overturned branch" in (folder / "log").read_text():
        f = np.load(folder / "state.npz")
        x = f["f"][-1, :2, :2]
        delta = x[1] - x[0]
        t = f["t"]
        chord = (delta[0] * (x[0, 1] + t - 1) - delta[1] * x[0, 0]) / (
            np.linalg.norm(delta) * np.hypot(x[0, 0], x[0, 1] + t - 1)
        )
        assert chord < 0 and abs(chord - a["chordInto"][-1]) < 1e-10
    for i in range(max(0, len(out) - 6), len(out)):
        yield dict(
            phase=folder.parent.name,
            run=folder.name,
            start=a["t"][i],
            end=a["t"][i + 1],
            omega=omega[i],
            q=q[i],
            inner=inside[i],
            outer=outside[i],
            relInner=q[i] - (1 + inside[i]) * omega[i],
            relMid=out[i],
            relOuter=q[i] - (1 + outside[i]) * omega[i],
            tangent=a["intoTurn"][i + 1],
            chord=a["chordInto"][i + 1],
            retries=a["retries"][i + 1],
        )


if __name__ == "__main__":
    write(
        "cut",
        (
            row
            for phase in ["graded", "lip", "gravity", "retry", "projection"]
            for path in sorted(Path("runs", phase).glob("*/code"))
            for row in faces(path.parent)
        ),
    )
    write(
        "terminal",
        (
            row
            for phase in ["retry", "projection"]
            for path in sorted(Path("runs", phase).glob("*/code"))
            for row in last(path.parent)
        ),
    )
