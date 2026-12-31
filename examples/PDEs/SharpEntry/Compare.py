# Distributed under the Boost Software License, Version 1.0.
"""Merge continuous histories and test pressure, independent balances and force bands."""

import csv
from functools import lru_cache
import os
from pathlib import Path
import numpy as np
from Records import save

os.environ["Z2"] = "."
from Reduce import M, history

root = Path("runs")
refs = {(int(r["U"]), r["bin"]): float(r["L"]) for r in csv.DictReader(open("out/z3-records.csv"))}
for u in range(2, 7):
    refs[u, "peak"] = 1.05
budgets = []
attempts = []


@lru_cache(maxsize=24)
def read(run):
    return history(run / "history.csv")


def join(x, y):
    i = np.searchsorted(x["t"], y["t"][0])
    for key in ["t", "J", "work", "tank", "massOut", "pOut", "eOut", "v", "d", "step"]:
        assert abs(x[key][i] - y[key][0]) < 1e-10, (key, x[key][i], y[key][0])
    return {k: np.r_[v[:i], y[k]] for k, v in x.items()}


def load(run):
    u, tag, law, end, prev, *extra = (run / "args").read_text().split()
    if not (run / "history.csv").stat().st_size:
        return None
    x = read(run)
    if prev != "-":
        parent = Path(prev).parent
        prefix = read(parent) if parent.parent.name == "prefix" else load(parent)
        x = join(prefix, x)
    return x


def reduce(run):
    u, tag, law, end, prev, *extra = (run / "args").read_text().split()
    u = int(u)
    phase = run.parent.name
    item = dict(case=f"{phase}/{run.name}", phase=phase, U=u, law=law, tag=tag, accepted=0)
    err = (run / "log").read_text().splitlines()
    item.update(
        seconds=float((run / "seconds").read_text()),
        exit=int((run / "code").read_text()),
        stop=err[-1] if err else "endpoint",
    )
    if extra:
        item.update(
            requestTime=extra[0],
            requestAngle=extra[1],
            finalRequest=extra[min(2, len(extra) - 1)] if law == "B" else "",
        )
    attempts.append(item)
    x = load(run)
    if x is None:
        return item
    t = x["t"]
    assert np.all(np.diff(t) > 0)
    G = 9.81 * 0.02223 / u**2 if u else 0
    d, v, J, W, C = x["d"], x["v"], x["J"], x["work"], x["tank"]
    recoil = M * (1 + G * t - v) - J
    body = M * ((v[0] ** 2 - v**2) / 2 + G * (d - d[0])) - W
    liquid = x["volume"] + x["massOut"]
    momentum = x["P"] + x["pOut"]
    energy = x["E"] + x["eOut"]
    errors = [liquid - liquid[0], momentum - momentum[0] + J - J[0] - C, energy - energy[0] - W]
    for k, z in zip(["dm", "dp", "de"], errors):
        assert np.max(abs(x[k] - z)) < 1e-9
        item[k] = max(abs(z))
    p = x["force"]
    trap = np.r_[0, np.cumsum(np.diff(t) * (p[1:] + p[:-1]) / 2)]
    item.update(
        end=t[-1],
        steps=int(x["step"][-1]),
        d=d[-1],
        v=v[-1],
        angle=x["angle"][-1],
        stageMin=x["stageMin"].min(),
        clearance=x["clearance"].min(),
        residual=max(x["stageResidual"]),
        recoil=max(abs(recoil)),
        body=max(abs(body)),
        press=max(abs(trap - J + J[0])),
        max45=max(abs(x["past45"])),
        ring=max(abs(sum(x[f"ring{i}"] for i in range(36)) - x["L"])),
        backflow=-np.minimum(np.diff(x["massOut"]), 0).sum(),
    )
    if max(x["inner"]):
        k = np.flatnonzero(x["inner"])[0]
        if law in ("I", "B"):
            for j in range(6, 11):
                if t[k] <= j / 10 <= t[-1] + 1e-10:
                    item[f"contact{j}"] = np.interp(j / 10, t, x["angle"])
            item["postMin"] = min(x["pmin"][k:])
        item.update(onset=t[k], angle0=x["angle"][k], releaseD=d[k], maxContact=max(x["angle"][k:]))
    if (
        item["dm"] >= 0.01
        or item["dp"] >= 0.02
        or item["de"] >= 0.02
        or item["recoil"] >= 1e-8
        or item["residual"] >= 1e-7
        or not np.all(np.isfinite(J))
    ):
        item["reason"] = "balance"
        return item
    if phase == "extend":
        if t[-1] < 1.2 - 1e-10:
            return item
    elif item["exit"] or t[-1] < float(end) - 1e-10:
        return item
    item["accepted"] = 1

    def impulse(r):
        r = np.asarray(r)
        return 2 / np.pi * np.where(r < t[0], J[0] * (r / t[0]) ** 1.5, np.interp(r, t, J))

    if law == "P":
        item["1"] = 5 * impulse(0.2)
        return item
    for i in range(6 if phase == "extend" else 1, 1 + int(5 * t[-1] + 1e-9)):
        a, b = (i - 1) / 5, i / 5
        item[str(i)] = 5 * (impulse(b) - impulse(a))

        def delta(f):
            return np.interp(b, t, f) - np.interp(a, t, f)

        budgets.append(
            dict(
                case=item["case"],
                bin=i,
                force=delta(J),
                byMomentum=delta(C) - delta(momentum),
                work=delta(W),
                byEnergy=delta(energy),
                dm=delta(errors[0]),
                dp=delta(errors[1]),
                de=delta(errors[2]),
                tank=delta(C),
                mOut=delta(x["massOut"]),
                pOut=delta(x["pOut"]),
                eOut=delta(x["eOut"]),
            )
        )
    if phase == "extend":
        return item
    cand = np.clip(np.r_[0.0, t, t - 0.05], 0, 0.95)
    item.update(
        mean=impulse(1.0),
        peak=max(impulse(cand + 0.05) - impulse(cand)) / 0.05,
        late=2 * (impulse(1) - impulse(0.5)),
        B=0.0,
    )
    if law in ("I", "B"):
        errors = np.array([item[str(i)] - refs[u, str(i)] for i in range(1, 6)])
        item.update({f"error{i + 1}": e for i, e in enumerate(errors)})
        item["worstLate"] = max(abs(errors[3:]))
        passes = [abs(e) <= max(0.08, 0.2 * refs[u, str(i + 1)]) for i, e in enumerate(errors)]
        item.update(
            first3=int(all(passes[:3])),
            all5=int(all(passes)),
            meanPass=int(abs(item["mean"] / refs[u, "mean"] - 1) <= 0.15),
        )
    return item


def collect(phases):
    for phase in phases:
        for path in sorted((root / phase).glob("*/code")):
            reduce(path.parent)


def scores():
    sets = {}
    for r in attempts:
        if r["accepted"] and r["law"] in ("R", "A"):
            key = r["U"], r["law"], r["tag"]
            vals = sets.setdefault(key, {})
            vals.update(
                {k: v for k, v in r.items() if k.isnumeric() or k in ["mean", "peak", "late"]}
            )
    scored = []
    for u in range(2, 7):
        for law in ["A", "R"]:
            base = sets[u, law, "base"]
            for k in sorted(base, key=lambda k: int(k) if k.isnumeric() else 100):
                v = base[k]
                if k in ["peak", "late"] and u != 4:
                    continue
                target = refs.get((u, k))
                band = (
                    None
                    if target is None
                    else (
                        0.15 * target
                        if k == "mean"
                        else 0.25 * target
                        if k in ["peak", "late"]
                        else max(0.08, 0.2 * target)
                    )
                )
                bound = (
                    None
                    if target is None or k == "mean"
                    else (0.125 * target if k in ["peak", "late"] else max(0.05, 0.1 * target))
                )

                def diff(tag):
                    other = sets.get((u, law, tag), {}).get(k)
                    return None if other is None else other - v

                tags = "mid coarse fine step slow wide start cut moderate length late early later last guard patch".split()
                change = {j: diff(j) for j in tags}

                def largest(*names):
                    return max(abs(change[j] or 0.0) for j in names)

                mesh = largest("mid", "fine")
                time = largest("step", "slow")
                width = largest("wide")
                cut = largest("cut", "late", "length", "moderate")
                variation = (
                    mesh
                    + time
                    + width
                    + cut
                    + largest("start")
                    + largest("early", "later", "last")
                    + largest("guard")
                    + largest("patch")
                )
                required = ["mid", "fine", "step", "slow", "wide", "start", "cut"]
                missing = " ".join(j for j in required if change[j] is None)
                zero = sets[0, law, "base"].get(k)
                r = dict(
                    U=u,
                    law=law,
                    bin=k,
                    measured=target,
                    computed=v,
                    zeroG=zero,
                    gravity=None if zero is None else v - zero,
                    band=band,
                    bound=bound,
                    changeMax=max(mesh, time, width),
                    variation=variation,
                    missing=missing,
                    **{"d" + j: val for j, val in change.items()},
                )
                if target is not None:
                    e = v - target
                    res = bound is None or max(mesh, time, width) <= bound
                    narrow = abs(abs(e) - band) <= variation
                    r.update(
                        error=e,
                        point="pass" if abs(e) <= band else "low" if e < 0 else "high",
                        resolved=int(res and not missing),
                        marginal=int(narrow),
                    )
                scored.append(r)
            subset = [r for r in scored if r["U"] == u and r["law"] == law]
            print(
                u,
                law,
                " ".join(
                    str(r["bin"])
                    + "="
                    + f"{r['computed']:.5f}"
                    + r.get("point", "-")[0]
                    + ("?" if r.get("marginal") else "")
                    + ("*" if r["missing"] else "")
                    for r in subset
                ),
            )
    for row in scored:
        k = row["bin"]
        if k.isnumeric():
            a, b = (int(k) - 1) / 5, int(k) / 5
            field = next(
                (
                    r
                    for r in csv.DictReader(open("out/z3-records.csv"))
                    if int(r["U"]) == row["U"] and r["bin"] == k
                ),
                {},
            )
            row.update(left=a, right=b, sdUpper=field.get("sdUpper"))
        if row.get("point"):
            row["verdict"] = (
                "uncertain"
                if row["marginal"]
                else ("incomplete" if not row["resolved"] else row["point"])
            )
    save("table", scored)


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        collect(sys.argv[1:])
        save("inverse", attempts)
        save("inverse-budgets", budgets)
        for u in [5, 6]:
            pool = [r for r in attempts if r["U"] == u and r["accepted"] and r["first3"]]
            print(u, len(pool), sum(r["all5"] for r in pool))
            for r in sorted(pool, key=lambda r: r["worstLate"])[:8]:
                print(
                    r["case"],
                    *(
                        round(r[k], 5)
                        for k in ("onset", "angle0", "3", "4", "5", "worstLate", "dp", "de")
                    ),
                )
    else:
        collect(["prefix", "moderatePrefix", "main", "length", "moderate", "sensitivity", "extend"])
        save("runs", attempts)
        save("budgets", budgets)
        scores()
