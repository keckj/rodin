# Distributed under the Boost Software License, Version 1.0.
"""Evaluate pressure near the moving cut and water thickness on saved states."""

import contextlib
import os
import pickle
from pathlib import Path
import numpy as np
from Flow import Entry, State, project  # noqa: F401 - checkpoint class names
from Reduce import history, write


class Replay(Entry):
    def compute(self, x):
        a, b = super().compute(x)
        if x is self.state:
            assert abs(self.t - self.source["t"][self.step]) < 1.0e-11
            assert abs(b["pmin"] - self.source["pmin"][self.step]) < 1.0e-6
        if x is self.state or b["pmin"] < -99:
            p = self.profile[:, 2]
            j = len(p) - 1
            while j > 0 and p[j - 1] < 0:
                j -= 1
            span = (self.profile[-2, 1] - self.profile[j, 0]) / b["gap"]
            if p[-2] < 0 or b["pmin"] < -99:
                record = spikes if x is self.state else midpoints
                record.append(
                    dict(
                        id=self.label,
                        t=self.t
                        if x is self.state
                        else 0.5 * (self.t + self.source["t"][self.step + 1]),
                        step=self.step,
                        pmin=b["pmin"],
                        lengthInGaps=span,
                        count=len(p) - 1 - j,
                        minimumPanelFromEnd=len(p) - np.argmin(p),
                        gap=b["gap"],
                        q=b["q"],
                        L=b["L"],
                    )
                )
        return a, b


def replay(run):
    y = history(run / "history.csv")
    ids = np.flatnonzero((y["tip"] < 0) | (y["pmin"] < -99))
    snaps = sorted(run.glob("state-0.*"))
    times = np.array([float(i.name[6:]) for i in snaps])
    if not len(ids):
        return
    print(run, len(ids), y["t"][ids[0]], y["t"][ids[-1]])
    for i in np.unique(np.searchsorted(times, y["t"][ids] - 1.0e-5).clip(min=1) - 1):
        with snaps[i].open("rb") as stream:
            sim = pickle.load(stream)
        sim.__class__ = Replay
        last = ids[y["t"][ids] < times[i] + 0.02501]
        sim.source = y
        sim.label = run.name
        sim.a.end = y["t"][min(len(y["t"]) - 1, max(last) + 1)]
        with open(os.devnull, "w") as silent, contextlib.redirect_stdout(silent):
            sim.run()


def snapshot(run, path):
    with path.open("rb") as stream:
        flow = pickle.load(stream)
    f = flow.state.f
    a, d = project(f, flow.state.d, flow.cyl)
    item = dict(
        id=run.name,
        t=flow.t,
        d=flow.state.d,
        angle=a[0] * 180 / np.pi,
        maxR=f[:, 0].max(),
        minAngle=a.min() * 180 / np.pi,
    )
    for deg in (65, 75, 85, 90, 95, 100, 105, 110, 115):
        k = np.deg2rad(deg)
        if a[0] < k:
            continue
        crossings = np.flatnonzero((a[:-1] - k) * (a[1:] - k) <= 0)
        depths = [
            d[i] + (d[i + 1] - d[i]) * (k - a[i]) / (a[i + 1] - a[i]) for i in crossings
        ]
        item[f"gap{deg}"] = min(depths) if depths else "tank"
    if flow.state.inner is not None:
        p = flow.state.inner
        item["minDryGap"] = min(project(p, flow.state.d, False)[1][1:])
    if run.name.endswith("-released") and flow.state.inner is not None:
        item["gapMin"] = min(d)
    if run.name.endswith(("-sphere", "-cylinder")) and a[0] > np.pi / 2:
        item["poleDistance"] = np.pi - a[0]
    return item


if __name__ == "__main__":
    spikes, thick, midpoints = [], [], []
    for group in ("prefix", "extra"):
        for run in sorted(Path("runs", group).glob(group + "-*")):
            if (run / "code").exists():
                replay(run)
    if spikes:
        write("z2-warnings.csv", spikes)
        if midpoints:
            write("z2-midpoints.csv", midpoints)
            print("midpoint", min(midpoints, key=lambda s: s["pmin"]))
        print(
            "max span",
            max(s["lengthInGaps"] for s in spikes),
            "min pressure",
            min(spikes, key=lambda s: s["pmin"]),
        )
    for run in sorted(Path("runs").glob("*/*-*")):
        if not (run / "code").exists() or (run / "code").read_text() != "0":
            continue
        if not run.name.startswith(("radius", "retry")):
            continue
        for path in sorted(run.glob("state-*")):
            thick.append(snapshot(run, path))
    write("z2-layer.csv", thick)
    print(
        "minDryGap",
        min((r["minDryGap"], r["id"], r["t"]) for r in thick if "minDryGap" in r),
    )
    for r in thick:
        if (
            r["t"] == 1
            and r["id"].startswith("radiusA-61")
            and r["id"].endswith("cylinder")
        ):
            print(r)
