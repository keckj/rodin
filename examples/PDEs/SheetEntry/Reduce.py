# Distributed under the Boost Software License, Version 1.0.
"""Disk mean forces and independent tests of the control volume."""

from pathlib import Path
import csv
import numpy as np
from numpy.polynomial.legendre import leggauss

pi = np.pi


def disk(n):
    x, w = leggauss(n)
    s = (x[:, None, None] + 1) / 2
    a = np.sqrt(3 * 0.0035 * 10 * 10.5e-6) * s
    theta = (x[None, :, None] + 1) * np.pi / 4
    azimuth = (x[None, None, :] + 1) * np.pi
    r = a * np.sin(theta)
    b = a * np.cos(theta)
    dx = r * np.cos(azimuth)
    p = 1000 * ((3 * 0.0035 * 10 + 60 * dx) ** 2 / b - 4 * 30**2 * b) / (3 * np.pi * 0.0035)
    measure = s * w[:, None, None] * np.pi / 4 * w[None, :, None] * np.pi * w[None, None, :] * r * b
    return np.array([(p * dx / 0.0035 * measure).sum(), (p * measure).sum()])


def write(name, rows):
    rows = list(rows)
    with open("out/z7-" + name + ".csv", "w") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def history(path):
    with open(path) as stream:
        keys = stream.readline().strip().split(",")
    a = np.loadtxt(path, skiprows=1, delimiter=",", ndmin=2)
    if a.size == 0:
        return
    assert np.isfinite(a).all()
    return dict(zip(keys, a.T))


def totals(a):
    t = a["t"]
    imp = np.vstack((a["B"], a["L"]))
    resolved = imp - imp[:, :1]
    retained = np.array([a[k] - a[k][0] for k in ["volume", "Px", "Pz", "E"]])
    out = sum(np.array([a[name + k] for k in "MXZE"]) for name in ["trim", "sweep", "side"])
    loads = np.array([0 * t, a["tankX"] + resolved[0], a["tankZ"] - resolved[1], a["work"]])
    delta = retained + out - loads
    np.testing.assert_allclose(
        delta, np.vstack([a[k] for k in ["dm", "dx", "dz", "de"]]), atol=2e-12, rtol=0.0
    )
    for k in ["B", "L"]:
        np.testing.assert_allclose(
            sum(a[name + k] for name in ["front", "belly", "rear"]),
            a[k] - a[k][0],
            atol=1e-11,
            rtol=0.0,
        )
    J = np.linalg.norm(resolved, axis=0)
    relP = np.linalg.norm(delta[1:3], axis=0) / np.maximum(J, 1.0e-30)
    relE = abs(delta[-1]) / np.maximum(a["absWork"], 1.0e-30)
    budget = (abs(delta) <= np.array([0.005, 0.02, 0.02, 0.02])[:, None]).all(axis=0)
    budget &= np.maximum(a["residual"], a["stageRes"]) <= 1.0e-7
    valid = np.logical_and.accumulate(budget)
    balance = valid & (relP <= 0.10) & (relE <= 0.15) & (J > 0.0)
    return dict(
        relP=relP,
        relE=relE,
        budget=valid,
        balance=balance,
        exportM=out[0],
        exportX=out[1],
        exportZ=out[2],
        exportE=out[3],
    )


def read_run(folder):
    args = (folder / "args").read_text().split()
    a = history(folder / "history.csv")
    if a is None:
        return
    if "--resume" in args:
        original = (folder / args[args.index("--resume") + 1]).resolve().parent
        parent = read_run(original)
        assert abs(parent["t"][-1] - a["t"][0]) < 1e-12
        for key in ["work", "B", "L", "trimM", "sweepE", "tankZ"]:
            assert abs(parent[key][-1] - a[key][0]) < 1e-11
        for k in a:
            prefix = parent[k][:-1] if k in parent else np.zeros(len(parent["t"]) - 1)
            a[k] = np.r_[prefix, a[k]]
    return a


def summarize(folder):
    args = (folder / "args").read_text().split()
    case = args[0]

    def arg(k, default):
        return args[len(args) - args[::-1].index("--" + k)] if "--" + k in args else default

    requested = float(arg("end", 0.2))
    rc = (folder / "code").read_text()
    log = (folder / "log").read_text().splitlines()
    result = dict(
        phase=folder.parent.name,
        run=folder.name,
        case=case,
        h=arg("pitch", 0.05),
        sectors=arg("sectors", 4),
        cfl=arg("cfl", 0.58),
        cap=arg("cap", 0.002),
        cut=arg("cut", 0.85),
        width=arg("width", 6.0),
        start=arg("start", 0.005),
        target=requested,
        method=arg("map", "harmonic"),
        direct="--full" in args,
        gravity="--zero" not in args,
        retry="--retry" in args,
        correct=arg("correct", 0.0),
        upwind=arg("upwind", 0.0),
        grading=arg("grade", 0.0),
        lip=arg("lip", "fixed"),
        linearGap="--linear" in args,
        movingIntervals=arg("moving", 0),
        margin=arg("margin", 4),
        patchPitch=arg("patch", 0),
        smoothing=arg("smooth", 0),
        align="--align" in args,
        resume=arg("resume", ""),
        rejected=folder.parent.name in ("early", "trial"),
        diagnostic=folder.parent.name not in ("vertical", "match", "onset", "opened", "verify"),
        rc=rc,
        reason=next((v for v in reversed(log) if "Error:" in v), log[-1] if log else ""),
    )
    a = read_run(folder)
    if a is None:
        return result
    a.update(totals(a))
    t = a["t"][-1]
    B, L = a["B"][-1], a["L"][-1]
    reached = abs(t - requested) < 1.0e-10 and rc == "0"
    last = np.flatnonzero(a["balance"])
    result.update(
        reached=reached,
        lastBalanced=a["t"][last[-1]] if len(last) else "",
        **{k: v[-1] for k, v in a.items()},
    )
    for k in ["dm", "dx", "dz", "de", "residual", "stageRes", "patch", "stagePatch", "tension"]:
        result["max" + k] = abs(a[k]).max()
    result.update(
        minP=min(a["pmin"]),
        minQ=min(a["qmin"]),
        minRatio=min(a["ratio"]),
        initialE=a["E"][0],
        initialW=a["U"][0] * a["B"][0] + a["V"][0] * a["L"][0],
    )
    for k in ["dryEnd", "lipLift", "band", "thickness", "openNodes", "intrusion", "recontacts"]:
        if k in a:
            result["max" + k] = abs(a[k]).max()
    for label, check in [
        ("firstNegative", a["pmin"] < 0.0),
        ("firstBand", a.get("band", 0.0) >= 2),
        ("freeLip", a.get("lipLift", 0) > 0),
        ("cutReached", a.get("dryEnd", 0) > 0),
        ("firstOpen", a.get("openNodes", 0.0) > 0),
        ("firstStop", ~a["budget"]),
    ]:
        where = np.flatnonzero(check)
        if len(where):
            result[label] = a["t"][where[0]]
    if case in ("Z2", "Z4"):
        ref = 0.9381 if case == "Z2" else 0.9204
        mean = 2 * L / pi / t
        result.update(mean=mean, ref=ref, forcePass=reached and abs(mean - ref) <= 0.08)
        for t0 in [0.01, 0.02, 0.05, 0.10]:
            if t0 <= t:
                result["mean" + str(t0)] = 2 * np.interp(t0, a["t"], a["L"]) / pi / t0
    elif case == "E1":
        b, lift = 1.225 * np.array([B, L]) / t
        result.update(
            meanB=b,
            meanL=lift,
            forcePass=abs(t - 0.03) < 1.0e-10
            and abs(b - 0.10584) <= 0.30 * 0.10584
            and abs(lift - 1.47) <= 0.20 * 1.47,
        )
    return result


if __name__ == "__main__":
    import sys

    for n in (24, 48, 96):
        np.testing.assert_allclose(disk(n), [0.10584, 1.47], atol=1.0e-11, rtol=0.0)
    rows = []
    for phase in sys.argv[1:]:
        for file in sorted(Path("runs", phase).glob("*/code")):
            row = summarize(file.parent)
            rows.append(row)
            print(
                phase,
                file.parent.name,
                *[
                    round(float(row[k]), 7)
                    for k in [
                        "t",
                        "mean",
                        "meanB",
                        "meanL",
                        "maxdm",
                        "maxdz",
                        "maxde",
                        "relP",
                        "relE",
                        "maxpatch",
                    ]
                    if k in row
                ],
                row["reason"][:65],
            )
    write("runs", rows)
