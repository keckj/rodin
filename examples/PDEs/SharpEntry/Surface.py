# Distributed under the Boost Software License, Version 1.0.
"""Compare observed contours with the retained interfaces, in camera pixels."""

import pickle
from pathlib import Path
import numpy as np
from Series import Test  # noqa: F401 - checkpoint class
from Flow import project
from Optics import images, sides, levels, pole, radii, calibrate, edge
from Records import save

cal = calibrate(0.5)
R = cal["air"]
M = cal["wet"]
line = round(cal["line"])
dt = 4 / 0.02223 / 20000
snap = {}
for law in ("A", "R"):
    paths = list(Path("runs/main/4-base-" + law).glob("state-*"))
    paths += list(Path("runs/prefix/4-base").glob("state-0.*"))
    states = {}
    for path in sorted(paths):
        with path.open("rb") as stream:
            obj = pickle.load(stream)
        states[obj.t] = obj.state
    snap[law] = states


def at(law, t, fn):
    states = snap[law]
    p = max(x for x in states if x <= t)
    q = min(x for x in states if x >= t)
    if p == q:
        return fn(states[p])
    return ((q - t) * fn(states[p]) + (t - p) * fn(states[q])) / (q - p)


def crossing(face, z):
    if face is None:
        return np.nan
    y = face[:, 1]
    ids = np.flatnonzero((y[1:] - z) * (y[:-1] - z) <= 0)
    if not len(ids):
        return np.nan
    return max(
        face[k, 0] + (z - y[k]) * (face[k + 1, 0] - face[k, 0]) / (y[k + 1] - y[k]) for k in ids
    )


def shell(d, z):
    return np.sqrt(max(0.0, 1 - min(0.0, d + z - 1) ** 2))


def turning(state):
    # Support of a line of slope -1 under the outer profile.
    f = state.f[:, :2]
    i = np.argmin(f.sum(axis=1))
    if i == 0 or i == len(f) - 1:
        return np.array([np.nan] * 2)
    x = f[i - 1 : i + 2] * R
    m, b, c = np.polyfit(x[:, 0], x.sum(axis=1), 2)
    r = -b / (2 * m)
    return np.array([r, (m * r + b - 1) * r + c])


def front(n):
    m = images[n].astype(float)
    ref = images[135].astype(float)
    ys = np.arange(490, 635)
    heights = []
    for side in (-1, 1):
        for d in (85, 90):
            cols = 242 + side * np.arange(d, d + 7)
            ratio = m[ys][:, cols].mean(axis=1) / ref[ys][:, cols].mean(axis=1)
            for level in (0.7, 0.8, 0.9):
                hits = np.where(np.convolve((ratio < level).astype(int), np.ones(3), "valid") == 3)[
                    0
                ]
                heights.append(line - ys[hits[0]] if len(hits) else np.nan)
    return np.nanmedian(heights), np.nanmin(heights), np.nanmax(heights), np.isfinite(heights).sum()


def sides_at(n, h, centre):
    both = []
    for f in levels:
        samples = []
        offset = 62 if n >= 205 else 40
        for k in [-1, 0, 1]:
            a = images[n][line - h + k]
            b = f * np.r_[a[5:40], a[-40:-5]].mean()
            samples.append(
                [
                    242 - offset - edge(a[242 - offset :: -1], b),
                    242 + offset + edge(a[242 + offset :], b),
                ]
            )
        left, r = np.median(samples, axis=0)
        both.append([centre - left, r - centre])
    return np.array(both)


def image_rows():
    result = []
    dims = []
    pockets = []
    for n in (175, 185, 195, 205, 215, 220, 230, 240, 250, 260, 266, 270, 272, 273):
        t = (n - 162) * dt
        d = (pole(n) - cal["line"]) / M if n >= 195 else t
        ys = np.arange(380, 501, 10)
        centre = np.polyval(np.polyfit(ys, [np.mean(sides(n, y)) for y in ys], 1), 610)
        rise, lo, hi, seen = front(n)
        row = dict(frame=n, t=t, depth=d, rise=rise, low=lo, high=hi, seen=seen)
        hs = np.arange(16, 47)
        edges = np.array([sides_at(n, h, centre) for h in hs])
        med = np.nanmean(edges[:, 1, :], axis=1)

        # Keep edge traces. A boundary minimum is a censored measurement.
        def root(x):
            k = np.nanargmin(x + hs)
            return [x[k], hs[k]] if 0 < k < len(hs) - 1 else [np.nan] * 2

        row["rootR"], row["rootZ"] = root(med)
        corners = np.array([root(z) for z in edges.reshape(len(hs), 6).T])
        row["validRoots"] = np.isfinite(corners[:, 0]).sum()
        if row["validRoots"]:
            row["rMin"], row["zMin"] = np.nanmin(corners, axis=0)
            row["rMax"], row["zMax"] = np.nanmax(corners, axis=0)
        for law in snap:
            row[law + "Rise"] = at(law, t, lambda s: R * max(s.f[:, 1]))
            row[law + "RootR"], row[law + "RootZ"] = at(law, t, turning)
            z = row[law + "RootZ"]
            if 16 <= z <= 46:
                row[law + "AtRoot"] = np.interp(z, hs, med)
                row[law + "RootError"] = row[law + "RootR"] - row[law + "AtRoot"]
        result.append(row)
        for k, h in enumerate(hs):
            w = R * shell(d, h / R)
            entry = dict(
                frame=n,
                t=t,
                h=h,
                body=w,
                r=med[k],
                excess=med[k] - w,
                low=np.nanmin(edges[k]) - w,
                high=np.nanmax(edges[k]) - w,
            )
            for law in snap:

                def thickness(s):
                    return R * (crossing(s.f, h / R) - shell(s.d, h / R))

                entry[law] = at(law, t, thickness)
                entry[law + "Err"] = entry[law] - entry["excess"]
                if 2 * dt < t:
                    entry[law + "Clock"] = max(
                        abs(at(law, min(1, t + j * dt), thickness) - entry[law]) for j in [-2, 2]
                    )
                if law == "R":
                    entry["air"] = at(
                        law, t, lambda s: R * (crossing(s.inner, h / R) - shell(s.d, h / R))
                    )
            dims.append(entry)
        if n >= 220:
            for a in range(60, 91, 5):
                theta = np.deg2rad(a)
                y = pole(n) - M * (1 - np.cos(theta))
                if y < 646:
                    continue

                def air(s):
                    if s.inner is None:
                        return np.nan
                    b, g = project(s.inner, s.d, True)
                    if min(b) > theta or max(b) < theta:
                        return np.nan
                    return np.interp(theta, b, g)

                def lateral(s):
                    return M * (crossing(s.inner, 1 - s.d - np.cos(theta)) - np.sin(theta))

                obs = radii(n, y, 0.5) - M * np.sin(theta)
                pockets.append(
                    dict(
                        n=n,
                        t=t,
                        theta=a,
                        y=y,
                        observed=obs,
                        normal=at("R", t, air),
                        Rpx=at("R", t, lateral),
                        Apx=0,
                    )
                )

    def line_data():
        data = []
        for n in (185, 205, 230, 250, 272):
            t = (n - 162) * dt
            for law in snap:
                key = min(snap[law], key=lambda v: abs(v - t))
                state = snap[law][key]
                for label, face in [("outer", state.f), ("inner", state.inner)]:
                    if face is not None:
                        for r, z, _ in face:
                            data.append(dict(n=n, t=key, law=law, face=label, r=r, z=z, d=state.d))
        return data

    save("curves", line_data())
    save("rise", result)
    save("profile", dims)
    save("gap", pockets)
    for r in result:
        print(
            "rise/root",
            r["frame"],
            " ".join(
                f"{r[k]:.2f}"
                for k in "t depth rise low high seen ARise RRise rootR rootZ validRoots ARootR ARootZ RRootR RRootZ".split()
            ),
        )
    for r in dims:
        if r["frame"] in [205, 215, 230, 240, 250, 260, 272] and r["h"] in [20, 30, 40]:
            print(
                "width",
                r["frame"],
                r["h"],
                " ".join(f"{r[k]:.2f}" for k in "excess low high A R air".split()),
            )
    for r in pockets:
        if r["n"] == 273:
            print("gap", " ".join(f"{v:.4f}" for v in r.values()))


if __name__ == "__main__":
    image_rows()
