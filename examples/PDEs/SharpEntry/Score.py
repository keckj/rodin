# Distributed under the Boost Software License, Version 1.0.
"""Frozen Z1 comparison, signs of refinement increments and independent controls."""

import csv
from pathlib import Path
import numpy as np
from Reduce import write, output, features, history

rows = {r["id"]: r for r in csv.DictReader((output / "z2-table.csv").open())}
refs = {}
for key in ("theory", "6", "4"):
    path = "shiffman_corrected_dmdx.csv" if key == "theory" else f"V{key}_rigid_R2223.csv"
    x, y = np.loadtxt(Path("r1-ref") / path, delimiter=",", skiprows=1, usecols=(0, 1)).T
    if key != "theory":
        speed = float(key)
        x *= speed / 0.02223
        y *= 0.578 * 9.81 * 2 / (1000 * np.pi * (0.02223 * speed) ** 2)
    assert np.all(np.diff(x) > 0) and x[0] <= 0 and x[-1] >= 1

    def avg(a, b):
        t = np.r_[a, x[(a < x) & (x < b)], b]
        return np.trapezoid(np.interp(t, x, y), t) / (b - a)

    refs[key] = [avg(i / 5, (i + 1) / 5) for i in range(5)] + [avg(0, 1)]
    if key == "4":
        refs[key].extend([1.05, avg(0.5, 1)])
    print(key, np.round(refs[key], 7))

scores, controls, pair, early = [], [], [], []
for group in ("prefix", "extra"):
    for path in sorted(Path("runs", group).glob(group + "-*")):
        if path.name not in rows or rows[path.name]["accepted"] != "1":
            continue
        x = history(path / "history.csv")
        r = dict(
            id=path.name,
            start=x["t"][0],
            J0=x["J"][0],
            minPressureTime=x["t"][np.argmin(x["pmin"])],
        )
        for t in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2):
            if t > x["t"][0]:
                r[f"mean{t}"] = 2 * np.interp(t, x["t"], x["J"]) / (np.pi * t)
        early.append(r)
write("z2-early.csv", early)

for motion in ("60", "61", "41"):
    laws = {}
    for law in ("sphere", "cylinder", "released"):
        series = {}

        def add(key, phase, tag):
            name = f"{phase}-{motion}-{tag}-{law}"
            if name in rows and rows[name]["accepted"] == "1":
                series[key] = np.array([float(rows[name][k]) for k in features])

        for h in ("0.04", "0.032", "0.025"):
            add(h, "retryA" if law == "released" else "radiusA", h)
        for tag in ("time", "wide", "cut"):
            add(tag, "retryA" if law == "released" else "radiusB", tag)
        for tag in ("start", "small", "tiny", "half"):
            add(tag, "radiusC", tag)
        for tag in ("slow", "fine"):
            add(tag, "radiusD", tag)
        for phase in ("radiusF", "radiusG", "radiusH"):
            add(phase, phase, "0.025")
        if law == "released":
            add("patch", "retryB", "0.025")
            add("guard", "retryC", "0.025")
        add("lateCut", "radiusE", "0.025")
        base = series["0.025"]
        laws[law] = base
        for tag, y in series.items():
            ref = "0.04" if tag in ("half", "small", "tiny") else "0.025"
            controls.append(
                dict(
                    motion=motion,
                    law=law,
                    tag=tag,
                    base=ref,
                    **dict(zip(features, y)),
                    **dict(zip(["change" + k for k in features], y - series[ref])),
                )
            )
        for ref in ["theory", "6"] if motion == "60" else [motion[0]]:
            for i, (k, target) in enumerate(zip(features, refs[ref])):
                band = max(0.08, 0.2 * target) if i < 5 else (0.15 if i == 5 else 0.25) * target
                bound = max(0.05, 0.1 * target) if i < 5 else (0.125 * target if i > 5 else None)

                def diff(tag):
                    return series[tag][i] - base[i] if tag in series else None

                prev = series["0.032"][i] - series["0.04"][i]
                last = -diff("0.032")
                mesh = max(abs(last), abs(diff("fine") or 0))
                step = max(abs(diff("time")), abs(diff("slow") or 0))
                width = abs(diff("wide"))
                resolution = bound is None or max(mesh, step, width) <= bound
                uncertainty = mesh + step + width + abs(diff("cut")) + abs(diff("start"))
                envelope = (
                    uncertainty
                    + max(0.0, abs(diff("lateCut") or 0) - abs(diff("cut")))
                    + abs(diff("guard") or 0)
                    + abs(diff("patch") or 0)
                )
                timing = max(abs(diff(p) or 0.0) for p in ("radiusF", "radiusG", "radiusH"))
                envelope += timing
                err = abs(base[i] - target)
                verdict = (
                    "unresolved"
                    if not resolution or abs(err - band) <= envelope
                    else "pass"
                    if err <= band
                    else "miss"
                )
                scores.append(
                    dict(
                        motion=motion,
                        law=law,
                        ref=ref,
                        quantity=k,
                        target=target,
                        value=base[i],
                        error=base[i] - target,
                        band=band,
                        pointPass=int(err <= band),
                        earlier=prev,
                        last=last,
                        reverses=int(prev * last < 0),
                        fine=diff("fine"),
                        cap=diff("time"),
                        slow=diff("slow"),
                        width=diff("wide"),
                        cut=diff("cut"),
                        start=diff("start"),
                        bound=bound,
                        resolutionPass=int(resolution),
                        uncertainty=uncertainty,
                        timing=timing,
                        envelope=envelope,
                        verdict=verdict,
                    )
                )
    for k, target in zip(features, refs[motion[0]]):
        i = features.index(k)
        for law in ("sphere", "cylinder"):
            attached, released = laws[law][i], laws["released"][i]
            pair.append(
                dict(
                    motion=motion,
                    shape=law,
                    quantity=k,
                    attached=attached,
                    released=released,
                    difference=attached - released,
                    measurement=target,
                    bracket=int(min(attached, released) <= target <= max(attached, released)),
                )
            )
write("z2-scores.csv", scores)
write("z2-controls.csv", controls)
write("z2-law.csv", pair)
for motion in ("60", "61", "41"):
    for law in ("sphere", "cylinder", "released"):
        for ref in ("theory", "6", "4"):
            group = [
                s for s in scores if s["motion"] == motion and s["law"] == law and s["ref"] == ref
            ]
            if group:
                print(
                    motion,
                    law,
                    ref,
                    *(s["verdict"][0] for s in group),
                    "uncertainty",
                    np.round([s["envelope"] for s in group], 4),
                )
print("resolution misses", sum(1 - s["resolutionPass"] for s in scores))
for tag in sorted({c["tag"] for c in controls}):
    print(
        tag,
        np.round(
            np.max(
                [np.abs([c["change" + k] for k in features]) for c in controls if c["tag"] == tag],
                axis=0,
            ),
            6,
        ),
    )
