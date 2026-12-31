# Distributed under the Boost Software License, Version 1.0.
"""Keep every trajectory and reduce completed intervals with independent budgets."""

import csv
import os
from pathlib import Path
from functools import lru_cache

import numpy as np
from CapRecords import save
from Cap import Cap, edge, radius

os.environ["Z2"] = "."
from Reduce import history

root = Path("runs")
data = {}
budgets = []
runs = []
means = []
main = {
    "capMain",
    "capTail",
    "capExtra",
    "capWidth",
    "capSupplement",
    "capTrim",
    "capSeedCheck",
    "capCubic",
    "capBath",
    "capBathSeed",
}
extensions = {
    "capExtend",
    "capLongest",
    "capExtraLong",
    "capWidthLong",
    "capTrimLong",
    "capSeedLong",
    "capSupLong",
    "capCubicLong",
    "capBathLong",
    "capBathSeedLong",
}


@lru_cache(maxsize=24)
def load(path):
    x = history(path / "history.csv")
    args = (path / "args").read_text().split()
    if args[4] == "-":
        return x
    a = load(Path(args[4]).parent)
    for k in (
        "t",
        "step",
        "v",
        "d",
        "J",
        "work",
        "tank",
        "massOut",
        "pOut",
        "eOut",
        "P",
        "E",
        "volume",
    ):
        assert abs(a[k][-1] - x[k][0]) < 1e-10, (k, path)
    return {
        k: np.r_[a[k][:-1], v] if k in a else np.r_[np.zeros(len(a["t"]) - 1), v]
        for k, v in x.items()
    }


def analyze(path):
    u, tag, law, end, source = (path / "args").read_text().split()
    u = int(u)
    phase = path.parent.name
    log = (path / "log").read_text().splitlines()
    item = dict(
        case=f"{phase}/{path.name}",
        U=u,
        tag=tag,
        exit=int((path / "code").read_text()),
        seconds=float((path / "seconds").read_text()),
        stop=log[-1] if log else "endpoint",
    )
    runs.append(item)
    x = load(path)
    t = x["t"]
    assert np.all(np.diff(t) > 0)
    assert all(np.isfinite(v).all() for v in x.values())
    g = 9.81 * radius / u**2
    m = Cap.mass
    J = x["J"]
    v = x["v"]
    d = x["d"]
    W = x["work"]
    C = x["tank"]
    D = x["volume"] + x["massOut"]
    P = x["P"] + x["pOut"]
    E = x["E"] + x["eOut"]
    trap = np.r_[0, np.cumsum(np.diff(t) * (x["force"][1:] + x["force"][:-1]) / 2)]
    item.update(
        t=t[-1],
        steps=int(x["step"][-1]),
        d=d[-1],
        v=v[-1],
        pmin=min(x["stageMin"]),
        residual=max(x["stageResidual"]),
        clearance=min(x["clearance"]),
        preTrigger=max(x["trigger"]),
        pressureFlag=int(min(x["stageMin"]) < -99),
        recoil=max(abs(m * (1 + g * t - v) - J)),
        bodyWork=max(abs(m * ((v[0] ** 2 - v**2) / 2 + g * (d - d[0])) - W)),
        ring=max(abs(sum(x[f"ring{i}"] for i in range(36)) - x["L"])),
        trap=max(abs(trap - J + J[0])),
        backflow=-np.minimum(np.diff(x["massOut"]), 0).sum(),
    )
    for k, error, limit in zip(
        ("dm", "dp", "de"), (D - D[0], P - P[0] + J - J[0] - C, E - E[0] - W), (0.01, 0.02, 0.02)
    ):
        assert max(abs(error - x[k])) < 1e-10
        item[k] = max(abs(error))
        assert item[k] < limit
    assert item["recoil"] < 1e-8 and item["residual"] < 1e-7 and item["ring"] < 1e-10
    k = np.flatnonzero(x["inner"])
    if len(k):
        assert max(abs(x["angle"][k] - np.degrees(edge))) < 1e-8
        j = k[0]
        item.update(
            before=x["bracket"][j],
            hit=x["hit"][j],
            launch=t[j],
            depth=d[j],
            hitDepth=np.interp(x["hit"][j], t, d),
            seed=x["strip"][j],
            slipMin=min(x["q"][k]),
            slipMax=max(x["q"][k]),
            lastMax=max(abs(x["lastPanel"][k])),
            postMin=min(x["pmin"][k]),
        )
    # Include valid extension intervals only to the last stored step.
    accepted = (phase in extensions and t[-1] >= 1.2 - 1e-10) or (
        phase in main and not item["exit"] and t[-1] >= 1 - 1e-10
    )
    item["scored"] = int(accepted)
    if not accepted:
        return
    for i in range(6 if phase in extensions else 1, 1 + int(5 * t[-1] + 1e-9)):
        a, b = (i - 1) / 5, i / 5

        def delta(f):
            return np.interp(b, t, f) - np.interp(a, t, f)

        def mean(f):
            z = np.r_[max(a, t[0]), t[(t > a) & (t < b) & (t > t[0])], b]
            return np.trapezoid(np.interp(z, t, f), z) / (b - a)

        j = delta(J)
        q = (j + (J[0] if i == 1 else 0)) * 10 / np.pi
        budget = dict(
            case=item["case"],
            U=u,
            bin=i,
            impulse=j,
            byMomentum=delta(C) - delta(P),
            work=delta(W),
            byEnergy=delta(E),
            dm=delta(D),
            dp=delta(P) + j - delta(C),
            de=delta(E) - delta(W),
            byBody=m
            * (np.interp(max(a, t[0]), t, v) - np.interp(b, t, v) + g * (b - max(a, t[0]))),
            byTrapezoid=delta(trap),
            L=q,
            depth=np.interp(b, t, d),
            speed=np.interp(b, t, v),
            past45=mean(x["past45"]),
            tension=mean(x["tension"]),
            lastPanel=mean(x["lastPanel"]),
            slip=np.interp(b, t, x["q"]),
            minKPa=min(x["pmin"][(t >= a) & (t <= b + 1e-10)]),
            peakDm=max(abs(x["dm"][t <= b + 1e-10])),
            peakDp=max(abs(x["dp"][t <= b + 1e-10])),
            peakDe=max(abs(x["de"][t <= b + 1e-10])),
            endDm=np.interp(b, t, D) - D[0],
            endDp=np.interp(b, t, P + J - C) - P[0] - J[0],
            endDe=np.interp(b, t, E - W) - E[0],
        )
        assert abs(budget["byBody"] - j) < 1e-9
        assert (u, tag, i) not in data
        budgets.append(budget)
        data[u, tag, i] = q
        item[str(i)] = q


def table():
    records = list(csv.DictReader(open("out/z4-records.csv")))
    rows = []
    for u in (2, 4, 6):
        refs = [r for r in records if r["record"] == f"V{u}_rigid_R2964"]
        # Base through its last valid fifth. Other pitches extend the record.
        order = ("base", "finer", "fine", "ultra", *sorted({k for v, k, j in data if v == u}))
        for i in range(1, 1 + max(j for v, k, j in data if v == u)):
            ref = refs[i - 1] if i <= len(refs) else None
            preferred = next(k for k in order if (u, k, i) in data)
            value = data[u, preferred, i]
            item = dict(U=u, bin=i, left=(i - 1) / 5, right=i / 5, source=preferred, computed=value)
            rows.append(item)
            for tag in sorted({k for v, k, j in data if v == u and j == i}):
                item["L_" + tag] = data[u, tag, i]
                item["d_" + tag] = data[u, tag, i] - value
            if ref is None:
                item["verdict"] = "unmeasured"
                continue
            y = float(ref["L"])
            band = max(0.08, 0.2 * y)
            threshold = max(0.05, 0.1 * y)
            groups = (
                [
                    "mid fine",
                    "step slow",
                    "wide",
                    "start",
                    "cut length late",
                    "early later last earlySeed",
                    "short seed long",
                    "interior insideSeed cubic",
                ]
                if preferred == "base"
                else [
                    "fineAlt ultra",
                    "fineStep fineSlow fineSlowSeed",
                    "fineWide",
                    "fineStart",
                    "fineCut fineMod fineLate fineJet fineJetSmall fineLength",
                    "fineEarly fineTransition",
                    "fineSeed",
                    "fineInside fineCubic",
                ]
            )
            changes = []
            missing = []
            for n, group in enumerate(groups):
                delta = [abs(data[u, k, i] - value) for k in group.split() if (u, k, i) in data]
                if n == 2 and not delta and u == 6:
                    for alt, wide in (("finer", "fineWide"), ("ultra", "ultraWide")):
                        if (u, wide, i) in data and (u, alt, i) in data:
                            item["widthGrid"] = alt
                            item["matchedWidth"] = data[u, wide, i] - data[u, alt, i]
                            delta = [abs(item["matchedWidth"])]
                            break
                item[
                    (
                        "pitch",
                        "time",
                        "width",
                        "start",
                        "trim",
                        "transition",
                        "strip",
                        "derivative",
                    )[n]
                    + "Effect"
                ] = max(delta, default=None)
                if not delta:
                    missing.append(group)
                changes.append(max(delta, default=0))
            check = max(changes[:3])
            point = abs(value - y) <= band
            item.update(
                measured=y,
                sdUpper=ref["sdUpper"],
                error=value - y,
                band=band,
                limit=threshold,
                maxChange=check,
                variation=sum(changes),
                missing=" / ".join(missing),
                marginal=int(abs(abs(value - y) - band) <= sum(changes)),
                verdict="pass"
                if point
                and check <= threshold
                and all(
                    effect is not None
                    for effect in (item["pitchEffect"], item["timeEffect"], item["widthEffect"])
                )
                else "fail",
            )
        sub = [r for r in rows if r["U"] == u and "measured" in r]
        for tag in ["computed", *sorted(k for k in sub[0] if k.startswith("L_"))]:
            n = sum(tag in r for r in sub)
            assert all(tag in r for r in sub[:n])
            for count in sorted({5, n}):
                if count > n:
                    continue
                x = sub[:count]
                observed = np.mean([r["measured"] for r in x])
                simulated = np.mean([r[tag] for r in x])
                err = simulated / observed - 1
                failures = [str(r["bin"]) for r in x if abs(r[tag] - r["measured"]) > r["band"]]
                means.append(
                    dict(
                        U=u,
                        tag=tag.removeprefix("L_"),
                        bins=count,
                        full=int(count == len(refs)),
                        measured=observed,
                        computed=simulated,
                        relative=err,
                        passMean=int(abs(err) <= 0.15),
                        failedFifths=" ".join(failures),
                    )
                )
                if tag in ("computed", "L_finer"):
                    print(means[-1])
    return rows


if __name__ == "__main__":
    for p in sorted(root.glob("cap*/*/code")):
        analyze(p.parent)
    for name, rows in [("runs", runs), ("budgets", budgets), ("table", table()), ("means", means)]:
        save(name, rows)
        print(name, len(rows))
    import AuditSeries

    AuditSeries.save = save
    AuditSeries.placement()
    print("triggers", [(r["case"], r["preTrigger"]) for r in runs if r["preTrigger"]])
