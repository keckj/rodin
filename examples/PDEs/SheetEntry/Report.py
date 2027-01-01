# Distributed under the Boost Software License, Version 1.0.
"""Reduce motion, geometry and CPU records. Failures are retained as diagnostics."""

import csv
import json
from pathlib import Path
import numpy as np
from Reduce import write, read_run, totals


def placement(folder, host):
    meta = json.loads((folder / "meta.json").read_text())
    seconds = float((folder / "seconds").read_text())
    with (folder / "history.csv").open("rb") as stream:
        lines = max(0, sum(1 for _ in stream) - 1)
    row = dict(
        host=host,
        phase=folder.parent.name,
        run=folder.name,
        pid=meta["pid"],
        node=meta["node"],
        cpu=meta["cpu"],
        seconds=seconds,
        rc=int((folder / "code").read_text()),
        states=lines,
        statesPerSecond=lines / seconds,
        args=(folder / "args").read_text().strip(),
    )
    if (folder / "placement").exists():
        data = np.loadtxt(folder / "placement", ndmin=2)
        _, nodes, cpus, seen, local, remote, load, rate = data.T
        assert np.all(nodes == meta["node"]) and np.all(cpus == meta["cpu"])
        row.update(
            samples=len(seen),
            migrations=int(sum(seen != cpus)),
            localPages=local[-1],
            otherPages=remote[-1],
            localFraction=local.sum() / max(1.0, local.sum() + remote.sum()),
            cpuShare=load[-1],
            historyBytesPerSecond=rate[-1],
        )
    return row


def profiles():
    for run in ["base", "fine", "angle", "time", "cut", "wide"]:
        folder = Path("runs", "match", run)
        path = sorted(folder.glob("surface-*.npz"))[-1]
        with np.load(path) as a:
            for j in [0, len(a["p"]) - 1]:
                theta = a["theta"][j]
                for i, p in enumerate(a["p"][j]):
                    yield dict(
                        run=run,
                        t=float(a["t"]),
                        azimuth=0 if j == 0 else np.pi,
                        panel=i,
                        left=theta[2 * i],
                        theta=theta[2 * i + 1],
                        right=theta[2 * i + 2],
                        p=p,
                        gap=a["gap"][j],
                        outlet=theta[-1],
                        q=a["q"][j],
                    )


def sharp(r):
    phase, run, case = r["phase"], r["run"], r["case"]
    start = float(r["start"])
    a = read_run(Path("runs", phase, run))
    if a is None:
        return
    a.update(totals(a))
    t = a["t"]
    scale, R = dict(Z2=(6, 0.02223), Z4=(6, 0.02964), E1=(10, 0.0035))[case]
    F = 1000 * R**2 * scale**2
    J = F * R / scale
    E = F * R
    times = [
        0.01,
        0.015,
        0.02,
        0.025,
        0.028,
        0.03,
        0.04,
        0.05,
        0.055,
        0.06,
        0.065,
        0.07,
        0.075,
        0.08,
        0.085,
        0.09,
        0.095,
        0.1,
        0.15,
        0.2,
    ]
    for end in sorted(set([v for v in times if start < v and v < t[-1] - 1e-10] + [t[-1]])):
        if end <= start:
            continue

        def at(k):
            return np.interp(end, t, a[k])

        i = np.searchsorted(t, end)
        prefix = slice(0, i + 1)
        balance = bool(a["balance"][i])
        status = "diagnostic"
        if phase == "vertical" and r["forcePass"] == "True" and balance:
            status = "vertical"
        elif phase in ["match", "onset"] and np.max(a["band"][prefix]) < 2 and balance:
            status = "before resolved release"
        elif phase in ["opened", "verify"] and balance and abs(end - 0.03) < 1.0e-10:
            status = "E1 force test"
        row = dict(
            case=case,
            phase=phase,
            run=run,
            status=status,
            gravity=r["gravity"],
            start=start,
            tau=end,
            depth=at("d"),
            seconds=end * R / scale,
            meanB_N=F * at("B") / end,
            meanL_N=F * at("L") / end,
            liftCoefficient=2 * at("L") / (np.pi * end),
            B_Ns=J * at("B"),
            L_Ns=J * at("L"),
            tilt_deg=np.degrees(np.arctan2(at("B"), at("L"))),
            wet_R2=at("area"),
            work_J=E * at("work"),
            jet_J=E * (at("trimE") + at("sweepE")),
            side_J=E * at("sideE"),
            storedChange_J=E * (at("E") - a["E"][0]),
            balance=balance,
            resolvedB_Ns=J * (at("B") - a["B"][0]),
            resolvedL_Ns=J * (at("L") - a["L"][0]),
        )
        for z in ["front", "belly", "rear"]:
            for k in "BL":
                row[z + k + "_Ns"] = J * at(z + k)
        for k in [
            "rim",
            "wake",
            "dm",
            "dx",
            "dz",
            "de",
            "relP",
            "relE",
            "angleFront",
            "angleRear",
            "pmin",
            "qmin",
            "thickness",
            "lipLift",
            "lipGap",
            "ratio",
            "outward",
            "intoTurn",
            "chordInto",
        ]:
            if k in a:
                row[k] = at(k)
        yield row


def steel():
    for r in csv.DictReader(open("out/z7-energy.csv")):
        case = r["case"]
        if case == "E1" or float(r["start"]) != 0.0:
            continue
        row = dict(
            case=case,
            phase="saved",
            run=r["window"],
            status="S3 only",
            gravity=False,
            start=0.0,
            tau=r["t"],
            seconds=0.0035 * float(r["t"]) / dict(W2=58.41, W4=56.69)[case],
            depth=r["depth"],
            tilt_deg=r["tilt"],
            wet_R2=r["wet"],
            loaded_R2=r["loaded"],
            work_J=r["work"],
            storedChange_J=r["energy"],
            ports_J=r["ports"],
            loss_J=r["loss"],
            S3brakeFraction=r["brakeFraction"],
            validatedFraction=0.0,
        )
        for k in ["B", "L", "frontB", "frontL", "bellyB", "bellyL", "rearB", "rearL"]:
            row[k + "_Ns"] = r[k]
        yield row


def main():
    table = []
    placements = []
    for r in csv.DictReader(open("out/z7-runs.csv")):
        phase = r["phase"]
        folder = Path("runs", phase, r["run"])
        placements.append(placement(folder, "kraken-c10"))
        if r["rejected"] == "False":
            table.extend(sharp(r))
    table.extend(steel())
    write("table", table)
    write("profile", profiles())
    write("placement", placements)


if __name__ == "__main__":
    main()
