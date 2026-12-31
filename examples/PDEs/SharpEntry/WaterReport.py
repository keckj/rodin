# Distributed under the Boost Software License, Version 1.0.
"""Integrate the unchanged 3D solver's impulses. Check each ledger before scoring."""

import csv
from pathlib import Path
import numpy as np
from CapRecords import save
from CapFaces import areas

r, m = 0.02964, 0.537
M = m / (1000 * r**3)
ref = {
    (int(o["U"]), int(o["bin"])): o
    for o in csv.DictReader(open("out/z4-table.csv"))
    if o["measured"]
}
rows = []
bins = []
pairs = []
results = {}


def peak(x):
    return float(np.max(np.abs(x)))


def reduce(path):
    code, elapsed, *_ = (path / "result").read_text().split()
    batch = path.parent.name
    chart = {"tall": "tall", "tallTransfer": "tall", "outer": "outer", "drops": "pilot"}.get(
        batch, "vertical"
    )
    tag, law, u = path.name.split("-")
    u = int(u)
    case = f"{batch}/{path.name}"
    args = (path / "input").read_text().split()
    _, _, mode, R, U, angle, mass, h, dr, L, end, dt, scheme, skin = args
    h, end, dt = map(float, (h, end, dt))
    assert args[:3] == [law, str(u), "drop"] and (
        float(R),
        int(U),
        int(angle),
        float(mass),
        float(dr),
        float(L),
        scheme,
        skin,
    ) == (r, u, 90, m, 2 * h, 8 if chart == "outer" else 4, "35", "0")
    row = dict(
        case=case,
        chart=chart,
        tag=tag,
        law=law,
        U=u,
        h=h,
        extent=float(L),
        dt=dt,
        us=dt * r / u * 1.0e6,
        end=end,
        exit=int(code),
        seconds=float(elapsed),
    )
    rows.append(row)
    if (path / "placement").is_file():
        s = np.atleast_2d(np.loadtxt(path / "placement"))
        live = s[s[:, 7] > 0]
        row.update(
            domain=int(s[0, 1]),
            cpu=int(s[0, 2]),
            samples=len(s),
            beforeWrite=len(s) - len(live),
            allMiss=sum(s[:, 2] != s[:, 3]),
            live=len(live),
            miss=sum(live[:, 2] != live[:, 3]),
            local=sum(live[:, 4]),
            remote=sum(live[:, 5]),
            load=s[-1, 6],
            bytes_s=s[-1, 7],
        )
    if code != "0":
        row["reason"] = (path / "log").read_text()[-400:].strip().replace("\n", " ") or "no trace"
        return
    geom = next(
        p.split() for p in (path / "log").read_text().splitlines() if p.startswith("geometry ")
    )
    row.update(
        zip(
            ("nodes", "projectedRatio", "upArea", "minCapacityRatio", "maxHeight", "outer"),
            map(float, geom[1:]),
        )
    )
    surface = areas(h, 9.2 if chart == "tall" else 2.4)
    for k, j in (
        ("projectedRatio", "projection"),
        ("upArea", "absoluteUp"),
        ("maxHeight", "sideMaxHeight"),
    ):
        assert abs(row[k] - surface[j]) < 1e-10, (k, row[k], surface[j])
    row.update(surface)
    a = np.genfromtxt(path / "trace.csv", delimiter=",", names=True).view(np.recarray)
    assert all(np.isfinite(a[k]).all() for k in a.dtype.names)
    t = np.r_[0, a.t]
    d = np.diff(t)
    assert min(d) > 0 and max(d) <= dt + 1e-10 and abs(t[-1] - end) < 1e-10
    g = 9.81 * r / u**2
    drag, lift = np.cumsum(a.drag), np.cumsum(a.lift)
    dx = M * (a.vx - np.cos(np.pi / 2)) + drag
    dz = M * (a.vz + 1 + g * a.t) - lift
    gravity = -M * g * np.cumsum(d * (a.vz + np.r_[-1, a.vz[:-1]]) / 2)
    row.update(
        steps=len(a),
        steps_s=len(a) / float(elapsed),
        depth=1 - a.z[-1],
        speed=-a.vz[-1],
        umax=peak(a.umax),
        maxIter=max(a.iter),
        pull=sum(a.pull),
        filmArea=a.film[-1],
        filmBeyond=max(0.0, a.film[-1] - surface["capOrMixed"]),
        peakBeyond=max(0.0, max(a.film) - surface["capOrMixed"]),
        firstBeyond=next(
            (v for v, area in zip(a.t, a.film) if area > surface["capOrMixed"] + 1e-10), None
        ),
        peakLoadBeyond=max(0.0, max(a.loaded) - surface["capOrMixed"]),
        fluid=peak(np.cumsum(a.fluidP + a.fluidF) - a.work + a.projection),
        mix=peak(np.cumsum(a.mixStep) - a.mixing),
        wall=peak(np.cumsum(a.wallP + a.wallF - g * d * a.lift / 2) - a.work),
        bodyP=peak(np.hypot(dx, dz)),
        bodyE=peak(M * (a.vx**2 + a.vz**2 - 1) / 2 + a.work - gravity),
    )
    for k in "dm dx dz dE over defect filmDefect".split():
        row[k] = peak(a[k])
    row["ledger"] = max(
        row[k] for k in "fluid mix wall bodyP bodyE dm dx dz dE over defect filmDefect".split()
    )
    for k in "lossP lossF mixStep".split():
        row[k] = sum(a[k])
        row["gross_" + k] = sum(abs(a[k]))
        row["min_" + k] = min(a[k])
    row["energyPass"] = int(
        row["ledger"] < 1e-7
        and min(row["min_" + k] for k in ("lossP", "lossF", "mixStep")) >= -1e-9
    )
    n = round(end * 5)
    fifths = np.arange(n + 1) / 5

    def mean(j):
        return 10 / np.pi * np.diff(np.interp(fifths, t, np.r_[0, j]))

    x = mean(lift)
    lateral = mean(drag)
    proxy = mean(M * (a.vz + 1 + g * a.t))
    assert peak(proxy - x) < 1e-8
    rr = [ref[u, i + 1] for i in range(n)]
    y = np.array([float(o["measured"]) for o in rr])
    z = np.array([float(o["computed"]) for o in rr])
    row["lateral"] = lateral.mean()
    row["firstLateral"] = lateral[:5].mean()
    row["peakLateralBin"] = peak(lateral)
    row["maxLateralMean"] = max(abs(row["firstLateral"]), abs(row["lateral"]))
    row["first"] = x[:5].mean()
    row["full"] = x.mean()
    row["late"] = x[3:5].mean()
    for label, b in (("data", y), ("axis", z)):
        failed = np.flatnonzero(abs(x - b) > np.maximum(0.08, 0.2 * b)) + 1
        row[label + "Miss"] = " ".join(map(str, failed))
        row[label + "Count"] = len(failed)
        for key, j in (("First", 5), ("Full", n)):
            err = x[:j].mean() / b[:j].mean() - 1
            row[label + key + "Rel"] = err
            row[label + key + "Pass"] = int(
                row["energyPass"]
                and abs(err) <= 0.15
                and abs(lateral[:j].mean()) <= 0.03
                and not any(failed <= j)
            )
    assert (chart, tag, law, u) not in results
    results[chart, tag, law, u] = x
    f = mean(np.cumsum(a.filmLift))
    for i, (force, v, q, b, c) in enumerate(zip(x, y, z, lateral, f), 1):
        bins.append(
            dict(
                case=case,
                chart=chart,
                tag=tag,
                law=law,
                U=u,
                bin=i,
                left=(i - 1) / 5,
                right=i / 5,
                computed=force,
                film=c,
                lateral=b,
                measured=v,
                axis=q,
                error=force - v,
                axisError=force - q,
                dataBand=max(0.08, 0.2 * v),
                axisBand=max(0.08, 0.2 * q),
                dataPass=int(abs(force - v) <= max(0.08, 0.2 * v)),
                axisPass=int(abs(force - q) <= max(0.08, 0.2 * q)),
                energyPass=row["energyPass"],
            )
        )


def attach():
    """Add the nominal shot, halved and transfer histories to the main table."""
    # Keep the scored quantities together even when the controls extend past the record.
    first = (
        "U bin left right measured computed error band verdict source sdUpper limit "
        "maxChange variation marginal missing"
    ).split()
    with open("out/z4-table.csv") as stream:
        table = csv.DictReader(stream)
        order = first + [k for k in table.fieldnames if k not in first and not k.startswith("S2_")]
        entries = [{k: row[k] for k in order} for row in table]
    bykey = {(int(v["U"]), int(v["bin"])): v for v in entries}
    for v in bins:
        if v["chart"] == "vertical":
            target = bykey[v["U"], v["bin"]]
            target["S2_" + v["tag"] + "_" + v["law"]] = v["computed"]
    save("table", entries)


def compare():
    controls = {
        "h0.125us25": ["h0.125us50"],
        "h0.1us25": ["h0.1us50", "h0.125us25"],
        "h0.1us50": ["h0.125us50"],
        "softFine": ["h0.1us25", "h0.1us50", "half"],
        "half": ["h0.125us50", "h0.125us25"],
        "finer": ["steel", "finerSpace", "finerTime"],
        "finerSpace": ["steel"],
        "finerTime": ["steel"],
    }
    for (chart, tag, law, u), x in results.items():
        others = [(chart, k) for k in controls.get(tag, [])]
        if chart in ("tall", "outer"):
            others.append(("vertical", tag))
        for outer, key in others:
            if (outer, key, law, u) not in results:
                continue
            delta = x - results[outer, key, law, u]
            misses = [str(i) for i, v in enumerate(delta, 1) if abs(v) > float(ref[u, i]["limit"])]
            pairs.append(
                dict(
                    chart=chart,
                    tag=tag,
                    otherChart=outer,
                    otherTag=key,
                    U=u,
                    law=law,
                    first=delta[:5].mean(),
                    full=delta.mean(),
                    maxFirst=peak(delta[:5]),
                    maximum=peak(delta),
                    miss=" ".join(misses),
                    **{str(i): v for i, v in enumerate(delta, 1)},
                )
            )


if __name__ == "__main__":
    for p in sorted(Path("water").glob("*/*/result")):
        reduce(p.parent)
    compare()
    attach()
    for name, output in (("water", rows), ("water-fifths", bins), ("water-changes", pairs)):
        save(name, output)
        print(name, len(output))
    for chart in ("vertical", "tall", "outer"):
        s = [p for p in rows if p["chart"] == chart and p["exit"] == 0]
        if s:
            print(
                chart,
                len(s),
                max(p["ledger"] for p in s),
                *[
                    sum(p[k] for p in s)
                    for k in (
                        "energyPass",
                        "dataFirstPass",
                        "dataFullPass",
                        "axisFirstPass",
                        "axisFullPass",
                        "miss",
                    )
                ],
            )
