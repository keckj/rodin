# Distributed under the Boost Software License, Version 1.0.
"""Bound the part of the S2 film that must lie on the straight side."""

from functools import lru_cache
import numpy as np


@lru_cache(maxsize=None)
def areas(pitch, extent):
    # Angular dual cuts of the unmodified S1 shell, including the mirror plane.
    step = pitch
    y = [0.0]
    while y[-1] < extent:
        y.append(y[-1] + step)
        if y[-1] >= 1.6:
            step *= 1.16
    y = np.asarray(y)
    x = np.r_[-y[:0:-1], y]

    def cuts(a):
        return np.r_[a[0], (a[:-1] + a[1:]) / 2, a[-1]]

    X, Y = np.meshgrid(cuts(x), cuts(y))
    f = 1 / (1 + (X * X + Y * Y) / 4)
    d = np.stack((f * X, f * Y, 1 - 2 * f), axis=-1)
    rim = 0.022225 / 0.02964
    inside = -d[:, :, 2] >= np.sqrt(1 - rim**2)
    s = np.linalg.norm(d[:, :, :2], axis=-1)
    distance = np.divide(rim, s, out=np.ones_like(s), where=~inside)
    p = distance[:, :, None] * d
    # S1's oriented face diagonals, reflected to the full wall.
    area = np.cross(p[1:, 1:] - p[:-1, :-1], p[:-1, 1:] - p[1:, :-1])
    weight = np.linalg.norm(area, axis=-1)
    touched = inside[:-1, :-1] | inside[1:, :-1] | inside[1:, 1:] | inside[:-1, 1:]
    entirely = inside[:-1, :-1] & inside[1:, :-1] & inside[1:, 1:] & inside[:-1, 1:]
    return dict(
        faceCount=weight.size,
        capOnly=weight[entirely].sum(),
        capOrMixed=weight[touched].sum(),
        sideOnly=weight[~touched].sum(),
        projection=-area[:, :, 2].sum() / (np.pi * rim * rim),
        absoluteUp=np.maximum(area[:, :, 2], 0).sum(),
        sideMinHeight=1 + min(p[-1, :, 2].min(), p[:, 0, 2].min(), p[:, -1, 2].min()),
        sideMaxHeight=1 + p[:, :, 2].max(),
    )
