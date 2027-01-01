# Distributed under the Boost Software License, Version 1.0.
"""Reduce raw histories at shared clocks. Retain all failed attempts."""

from pathlib import Path
import csv
import json
from functools import lru_cache
import numpy as np
from Early import budget

root = Path("runs")
out = Path("out")
shots = {"W2": 58.41, "W4": 56.69}
R = 0.0035
mass = 0.001397


def write(name, rows):
    rows = list(rows)
    with (out / ("z6-" + name + ".csv")).open("w") as f:
        writer = csv.DictWriter(
            f, list(dict.fromkeys(k for row in rows for k in row)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


@lru_cache(None)
def read(path):
    a = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
    assert len(a) and all(np.isfinite(a[k]).all() for k in a.dtype.names)
    return a


@lru_cache(None)
def s2(path):
    a = read(path)
    totals = {k: np.cumsum(a[key]) for k, key in (("B", "drag"), ("L", "lift"))}
    for zone in ["front", "rear", "belly"]:
        components = [zone] if zone != "belly" else ["belly", "sides", "upper"]
        for axis in ["B", "L"]:
            totals[zone + axis] = np.cumsum(sum(a[z + axis] for z in components))
    for k in ["B", "L"]:
        assert max(abs(sum(totals[z + k] for z in ["front", "rear", "belly"]) - totals[k])) < 1e-9
    return totals


def angle(b, lift):
    return np.degrees(np.arctan2(b, lift))


def at(t, a, values):
    assert t <= a["t"][-1] + 1e-8
    return np.interp(t, a["t"], values)


def force(path, t):
    a = read(path)
    return {k: at(t, a, v) for k, v in s2(path).items()}


@lru_cache(None)
def crossing(case):
    a = read(case + ".csv")
    j = np.where((a["z"] >= 1) & (a["vz"] > 0))[0][0]
    t = np.interp(1, a["z"][j - 1 : j + 1], a["t"][j - 1 : j + 1])
    v = np.array([at(t, a, a[axis]) for axis in ["vx", "vz"]]) * shots[case]
    ref = force(case + ".csv", t)
    return t, v, ref


def defect(r):
    norm = np.hypot(r["B"], r["L"])
    p = np.hypot(r["dx"], r["dz"])
    return dict(
        relP=p / norm if norm else "",
        relE=r["de"] / r["absWork"] if r["absWork"] else "",
        angularScale=np.degrees(np.arcsin(min(1, p / norm))) if norm else "",
    )


def why(r):
    return "+".join(
        k
        for k, b in [
            ("dm", 0.005),
            ("dx", 0.02),
            ("dz", 0.02),
            ("de", 0.02),
            ("residual", 1e-7),
            ("slope", 6),
        ]
        if abs(r[k]) > b
    )


def runs():
    for path in sorted(root.glob("*/*/history.csv")):
        d = path.parent
        name = d.relative_to(root)
        a = read(path)
        fields = a.dtype.names
        code = int((d / "code").read_text())
        args = (d / "args").read_text().split()
        assert code in [0, 3]
        row = dict(
            run=str(name),
            code=code,
            steps=len(a),
            last=a["t"][-1],
            seconds=float((d / "seconds").read_text()),
        )
        if "B" in fields:
            k, g = budget(a)
            row.update(
                h=args[3],
                dt=args[1],
                width=args[5],
                order=args[8] if len(args) > 8 else 0,
                damping=args[9] if len(args) > 9 else 0,
                dofs=a[0]["dofs"],
                firstFail=a[k]["t"] if k < len(a) else "",
                reason=why(a[k]) if k < len(a) else "",
                lastAbs=a[k - 1]["t"] if k else 0,
                lastBoth=a["t"][g[-1]] if len(g) else 0,
                maxResidual=max(a["residual"]),
                maxSlope=max(a["slope"]),
                log=(d / "log").read_text().strip(),
            )
            if k:
                r = a[k - 1]
                row.update(
                    {q: r[q] for q in ["B", "L", "dm", "dx", "dz", "de", "work", "E"]}, **defect(r)
                )
            assert max(a["residual"]) < 1e-7
            for key in ["B", "L"]:
                assert np.allclose(
                    sum(a[z + key] for z in ["front", "rear", "belly"]),
                    a[key],
                    rtol=1.0e-9,
                    atol=1.0e-10,
                )
            # Kinetic energy check for zero gravity. The stored field uses weak surface flux.
            if float(args[6]) == 0:
                row["fieldIdentity"] = max(
                    abs(a["E"] - (a["pressure"] + a["trace"] - a["kick"] + a["geometry"]))
                )
                assert row["fieldIdentity"] < 1e-6
        else:
            assert code == 0
            c = read(d / "contact.csv")
            t, x, z = np.loadtxt(Path(args[0]).name).T
            x0 = np.cumsum(a["vx"] * np.diff(a["t"], prepend=0.0))
            row.update(
                h=args[2],
                dt=args[5],
                width=args[3],
                dofs=a[0]["nodes"],
                B=s2(path)["B"][-1],
                L=s2(path)["L"][-1],
                xError=max(abs(x0 - np.interp(a["t"], t, x))),
                zError=max(abs(a["z"] - 1 - np.interp(a["t"], t, z))),
                areaError=max(abs(c["area"] - c["frontA"] - c["rearA"] - c["bellyA"])),
                maxBalance=max(
                    max(abs(a[q])) for q in ["dm", "dx", "dz", "dE", "defect", "filmDefect", "pull"]
                ),
            )
            assert max(row["xError"], row["zError"], row["areaError"], row["maxBalance"]) < 1e-7
        yield row


def placement():
    for meta in sorted(root.glob("*/*/meta.json")):
        d = meta.parent
        info = json.loads(meta.read_text())
        a = np.loadtxt(d / "placement", ndmin=2)
        assert np.all(a[:, 1] == info["node"]) and np.all(a[:, 2] == info["cpu"])
        yield dict(
            run=str(d.relative_to(root)),
            pid=info["pid"],
            node=info["node"],
            cpu=info["cpu"],
            samples=len(a),
            misses=int((a[:, 3] != info["cpu"]).sum()),
            local=int(a[:, 4].sum()),
            remote=int(a[:, 5].sum()),
            load=a[-1, 6],
            steps_s=len(read(d / "history.csv")) / float((d / "seconds").read_text()),
        )


def head(prefix, values):
    return {prefix + k: v for k, v in values.items()}


def ledger(a, t):
    """Show S2 physical energy change separately from the discrete accounting error."""
    values = {
        k: at(t, a, a[k])
        for k in ("dm", "dx", "dz", "dE", "work", "projection", "mixing", "energy")
    }
    values["netE"] = values["dE"] - values["projection"] - values["mixing"]
    return head("S2", values)


def compare(case, tag, sharp, replay, tow=False):
    a = read(sharp / "history.csv")
    c = read(replay / "contact.csv")
    f = read(replay / "history.csv")
    k, good = budget(a)
    stop = min(a["t"][-1], f["t"][-1])
    times = list(c["t"][c["t"] <= stop + 1e-8])
    if k and a["t"][k - 1] <= stop + 1.0e-8:
        times.append(a["t"][k - 1])
    if len(good) and a["t"][good[-1]] <= stop + 1.0e-8:
        times.append(a["t"][good[-1]])
    times.append(stop)
    for t in sorted(set(round(q, 8) for q in times)):
        idx = np.argmin(abs(a["t"] - t))
        r = a[idx]
        assert abs(r["t"] - t) < 1e-8
        j = np.argmin(abs(c["t"] - t))
        val = force(replay / "history.csv", t)
        factor = 1e6 * R**3 * shots[case]
        unit = 1000 * R**2 * shots[case] ** 2
        row = dict(
            case=case,
            setting=tag,
            tau=t,
            ms=1000 * t * R / shots[case],
            x=r["x"],
            depth=r["d"],
            insideAbsolute=int(idx < k),
            balancePass=int(idx in good),
            B=r["B"],
            L=r["L"],
            theta=angle(r["B"], r["L"]),
            S2B=val["B"],
            S2L=val["L"],
            S2theta=angle(val["B"], val["L"]),
            unit_mNs=factor,
            unit_N=unit,
            **defect(r),
        )
        row.update(
            tiltDiff=row["theta"] - row["S2theta"],
            Bdiff_mNs=(r["B"] - val["B"]) * factor,
            Ldiff_mNs=(r["L"] - val["L"]) * factor,
        )
        if not tow:
            plane, v, ref = crossing(case)
            raw = force(case + ".csv", t)
            dv = np.array([-row["Bdiff_mNs"], row["Ldiff_mNs"]]) * 0.001 / mass
            row.update(
                S3B=raw["B"],
                S3L=raw["L"],
                fracB=raw["B"] / ref["B"],
                fracL=raw["L"] / ref["L"],
                diagnosticDeltaSpeed=np.linalg.norm(v + dv) - np.linalg.norm(v),
                momentumScale_m_s=factor * 0.001 * np.hypot(r["dx"], r["dz"]) / mass,
            )
        row.update(ledger(f, t))
        names = [
            "area",
            "rim",
            "wake",
            "frontA",
            "rearA",
            "bellyA",
            "dm",
            "dx",
            "dz",
            "de",
            "E",
            "work",
            "slope",
            "peak",
            "kick",
            "pressure",
            "trace",
            "geometry",
        ]
        row.update({q: r[q] for q in names if q in a.dtype.names})
        for z in ["front", "rear", "belly"]:
            for key in ["B", "L"]:
                row[z + key] = r[z + key]
                row["S2" + z + key] = val[z + key]
        if abs(c["t"][j] - t) < 1e-8:
            row.update(
                head(
                    "S2",
                    {
                        key: c[j][key]
                        for key in [
                            "area",
                            "wet",
                            "film",
                            "rim",
                            "wake",
                            "frontA",
                            "rearA",
                            "bellyA",
                        ]
                    },
                )
            )
        yield row


def tables(tow):
    for case in shots:
        if not tow:
            for tag in [
                "base",
                "rough",
                "time",
                "fine",
                "wide",
                "linear",
                "damping",
                "match",
                "s3",
            ]:
                replay = root / ("S2" + case) / ("base" if tag in ["linear", "damping"] else tag)
                if tag == "s3":
                    replay = root / "diagonal" / (case + "-s3")
                yield from compare(case, tag, root / ("paired" + case) / tag, replay)
        else:
            for tag, original in [
                ("base", "start"),
                ("step", "startTime"),
                ("fine", "startFine"),
                ("extra", "extra"),
                ("joint", "joint"),
                ("wide", "wide"),
            ]:
                replay = (root / "tow" if original.startswith("start") else root / "towCheck") / (
                    case + "-S2-" + original
                )
                for mode in ["plain", "fixed", "smooth"]:
                    folder = root / "towCheck" / (case + "-" + mode + "-" + tag)
                    if mode == "smooth":
                        if not original.startswith("start"):
                            continue
                        folder = root / "tow" / (case + "-smooth-" + original)
                    yield from compare(case, mode + "-" + tag, folder, replay, True)


def complete():
    for case, u in shots.items():
        end, v, ref = crossing(case)
        factor = 1e6 * R**3 * u
        for tag in ["saved", "long", "longtime", "longfine", "longwide"]:
            path = (
                case + ".csv"
                if tag == "saved"
                else (
                    root / ("S2" + case) / tag
                    if tag == "long"
                    else root / "diagonal" / (case + "-" + tag)
                )
                / "history.csv"
            )
            a = read(path)
            for t in [*range(1, int(end) + 1), end]:
                v0 = force(path, t)
                row = dict(
                    case=case,
                    setting=tag,
                    tau=t,
                    ms=1000 * t * R / u,
                    depth=1 - at(t, a, a["z"]),
                    theta=angle(v0["B"], v0["L"]),
                    unit_mNs=factor,
                    **v0,
                )
                row.update(
                    wet=at(t, a, a["wet"]),
                    pressureArea=at(t, a, a["loaded"]),
                    film=at(t, a, a["film"]),
                )
                row.update(ledger(a, t))
                if t == end:
                    row.update(planeVx=v[0], planeVz=v[1], planeSpeed=np.linalg.norm(v))
                yield row


def summary(pairs):
    for case in shots:
        for tag in sorted(set(r["setting"] for r in pairs)):
            selected = [r for r in pairs if r["case"] == case and r["setting"] == tag]
            keep = [r for r in selected if r["insideAbsolute"]]
            if not keep:
                continue
            r = keep[-1]
            print(
                case,
                tag,
                *[
                    round(r[key], 6)
                    for key in [
                        "tau",
                        "fracB",
                        "fracL",
                        "theta",
                        "S2theta",
                        "relP",
                        "relE",
                        "diagnosticDeltaSpeed",
                        "momentumScale_m_s",
                    ]
                ],
            )
    print("accepted path endpoints", sum(r["balancePass"] for r in pairs))


if __name__ == "__main__":
    write("runs", runs())
    write("placement", placement())
    write("s2", complete())
    write("tow", tables(True))
    pairs = list(tables(False))
    write("table", pairs)
    summary(pairs)
