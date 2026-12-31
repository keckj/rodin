# Distributed under the Boost Software License, Version 1.0.
"""Integrate prescribed force, energy and angular support over identical windows."""

from collections import defaultdict
import csv
import json
import re
from pathlib import Path
import numpy as np

pi = np.pi
out = Path("report")
out.mkdir(exist_ok=True)
table, sectors, history, tests = [], [], [], []
matched = []
placements = defaultdict(list)
wake, nose, samples = [], [], []


def write(name, data):
    if data:
        with (out / ("s4-" + name + ".csv")).open("w") as stream:
            w = csv.DictWriter(
                stream,
                lineterminator="\n",
                fieldnames=list(dict.fromkeys(k for row in data for k in row)),
            )
            w.writeheader()
            w.writerows(data)


def read(path):
    with path.open() as stream:
        keys = stream.readline().strip().split(",")
        data = np.loadtxt(stream, delimiter=",", ndmin=2)
    if not np.isfinite(data).all():
        raise ValueError(path)
    return dict(zip(keys, data.T, strict=True))


def peak(x):
    return abs(x).max()


def degrees(d, lift):
    return np.degrees(np.arctan2(d, lift))


def delta(x):
    return np.diff(x, prepend=0.0)


def extent(start, end, h, uniform):
    while start < end:
        start += h
        if start >= uniform:
            h *= 1.16
    return start


def place(path, meta, steps):
    obs = np.loadtxt(path / "placement", ndmin=2)
    node = meta["domain"]
    seconds = float((path / "result").read_text().split()[1])
    record = dict(
        domain=node,
        cpu=meta["cpu"],
        pid=meta["pid"],
        seconds=seconds,
        steps=steps,
        rate=steps / seconds,
        samples=len(obs),
        misses=sum(obs[:, 3] != meta["cpu"]),
        local=obs[:, 4].sum(),
        remote=obs[:, 5].sum(),
        usage=np.median(obs[:, 6]),
    )
    placements[node, meta["case"] == "Z"].append(record)
    return record


def auxiliary(path):
    # Discard the unbound launcher. Page counts include shared mappings with anon pages.
    obs = []
    for sample in re.split(r"(?m)^(?=\d+ \()", (path / "samples").read_text()):
        match = re.search(r"(?m)^Cpus_allowed_list:\s+(\d+)$", sample)
        if not match:
            continue
        cpu = int(match[1])
        domain = next(Path(f"/sys/devices/system/cpu/cpu{cpu}").glob("node[0-9]*"))
        node = int(domain.name[4:])
        pages = [(int(n), int(v)) for n, v in re.findall(r" N(\d+)=(\d+)", sample)]
        if pages:
            stat = sample.split()
            obs.append(
                (
                    node,
                    cpu,
                    int(stat[38]),
                    sum(v for n, v in pages if n == node),
                    sum(v for n, v in pages if n != node),
                    int(stat[13]) + int(stat[14]),
                )
            )
    if obs:
        a = np.array(obs)
        assert np.all(a[:, :2] == a[0, :2])
        samples.append(
            dict(
                run=str(path),
                domain=a[0, 0],
                cpu=a[0, 1],
                samples=len(a),
                misses=sum(a[:, 1] != a[:, 2]),
                local=sum(a[:, 3]),
                remote=sum(a[:, 4]),
                ticks=a[-1, 5] - a[0, 5],
            )
        )
    else:
        print("No bound sample", path)


def shells(path, key, end):
    t, z, r, b, v, m, c = np.loadtxt(path / "wake.csv", delimiter=",").T
    for start in sorted(set(z)):
        for lo in sorted(set(r)):
            use = (z == start) & (r == lo) & (t > 2 + 1e-7)
            late = use & (t > end - 3 + 1e-7)
            volume = v[late].mean()
            item = dict(run=key, z=start, r=lo, to_r=b[late][0], volume=volume)
            if volume:
                item.update(fill=m[late].mean() / volume, peak=c[late].max(), after2=c[use].max())
            wake.append(item)


def compare(key, t, impulse, angle, rings, sharp=False):
    """Use midpoint impulse and separate trapezoidal ring estimates for Z2."""
    ends = np.arange(4) + 2.38
    lo, hi = ends[0], ends[-1]
    units = np.diff(np.interp(ends, t, impulse)) * 2 / pi
    weights = np.diff(np.clip(t, lo, hi), prepend=lo) / (hi - lo)

    def mean(x):
        return weights @ ((x + np.roll(x, 1)) / 2 if sharp else x)

    item = dict(
        run=key,
        begin=lo,
        end=hi,
        D=units.mean(),
        Dspan=np.ptp(units),
        angle=mean(angle),
        first=units[0],
        second=units[1],
        third=units[2],
    )
    total = 0.0
    for start, stop in [(0, 3), (3, 6), (6, 9), (9, 12), (12, 36)]:
        drag = sum(mean(v) for j, v in rings.items() if start <= j < stop)
        item[f"from{5 * start}"] = drag
        total += drag
    item.update(ringError=total - units.mean())
    matched.append(item)
    return item


def wall(path, m, d, row):
    t = d["t"]
    a = m["case"] == "A"
    step = m["dt"]
    key = row["run"]
    row.update(
        radius=extent(1, m["outer"], 2 * m["h"], 1),
        chart=extent(0, m["edge"], m["h"], 1.6),
        nodes=d["nodes"][0],
    )
    dt = delta(t)
    drag = 2 / pi * (d["lift"] if a else d["drag"]) / dt
    lift = 2 / pi * d["lift"] / dt
    work = delta(d["work"])
    # Velocity and source motion are prescribed. Check both work routes.
    residual = max(peak(d[k]) for k in ("dm", "dx", "dz", "dE", "defect", "filmDefect"))
    stepcheck = max(
        peak(work - d["wallP"] - d["wallF"]),
        peak(work - drag * pi / 2 * dt),
        peak(delta(d["projection"]) - d["lossP"] - d["lossF"]),
        peak(delta(d["mixing"]) - d["mixStep"]),
    )
    energy = min(d[k].min() for k in ("lossP", "lossF", "mixStep"))
    z = 1 - t if a else 1 - int(m["case"][1:]) / 10
    motion = max(peak(d["z"] - z), peak(d["vx"] - int(not a)), peak(d["vz"] + int(a)))
    g = read(path / "rings.csv")
    bins = np.unique(g["ring"]).astype(int)
    g = {k: v.reshape(len(t), len(bins)) for k, v in g.items()}
    closure = max(
        peak(g["t"] - t[:, None]),
        peak(g["drag"].sum(axis=1) - drag),
        peak(g["lift"].sum(axis=1) - lift),
        peak(g["ring"] - bins),
    )
    ok = (
        max(closure, stepcheck, residual, motion) < 1.0e-6
        and energy >= -1.0e-9
        and peak(dt - step) < 1.0e-8
        and d["over"].max() < 1.0e-7
    )
    tests.append(
        dict(
            run=key,
            residual=residual,
            workSteps=stepcheck,
            rings=closure,
            motion=motion,
            minLoss=energy,
            over=d["over"].max(),
            passed=ok,
        )
    )
    # Area of the cap subtending the same solid angle as the active cells.
    alpha = np.degrees(np.arccos(np.clip(1 - d["loaded"] / (2 * pi), -1, 1)))
    full = np.degrees(np.arccos(np.clip(1 - d["full"] / (2 * pi), -1, 1)))
    filled = np.degrees(np.arccos(np.clip(1 - d["wet"] / (2 * pi), -1, 1)))
    for i in range(round(t[-1])):
        select = (t > i + 1.0e-7) & (t <= i + 1 + 1.0e-7)
        hist = dict(
            run=key, start=i, drag=drag[select].mean(), mix=d["mixStep"][select].sum() * 2 / pi
        )
        if a:
            hist.update(
                active=alpha[select].mean(),
                full=full[select].mean(),
                edgePeak=g["edgeMax"][select].max(),
            )
        else:
            hist.update(lift=lift[select].mean())
            hist.update(tilt=degrees(hist["drag"], hist["lift"]))
        history.append(hist)
    unit = history[-3:]
    select = t > t[-1] - 3 + 1.0e-7
    span = dt[select].sum()

    def scaled(x):
        return 2 / pi * x[select].sum() / span

    def spread(k):
        return np.ptp([r[k] for r in unit])

    D = drag[select].mean()
    mix = scaled(d["mixStep"])
    p = scaled(d["lossP"])
    film = scaled(d["lossF"])
    kinetic = scaled(d["fluidP"] + d["fluidF"] - d["mixStep"])
    stored = scaled(delta(d["energy"]))
    net = scaled(d["loadedAbs"])
    edge = g["edge"][select].sum(axis=1)
    row.update(
        begin=t[-1] - span,
        D=D,
        Dspan=spread("drag"),
        Dsd=drag[select].std(),
        Dmin=drag[select].min(),
        Dmax=drag[select].max(),
        mix=mix,
        mixPct=100 * mix / D,
        pressLoss=p,
        filmLoss=film,
        retainedExport=kinetic,
        retained=stored,
        export=kinetic - stored,
        splitError=D - mix - p - film - kinetic,
        edgeAbs=edge.mean(),
        edgeMaxAfter2=g["edge"][t > 2 + 1e-7].sum(axis=1).max(),
        edgePct=100 * edge.mean() / net,
        edgePeak=g["edgeMax"][select].max(),
        edgeMean=(g["edgeFill"][select] / g["edgeArea"][select]).mean(),
        balance=ok,
        loadAbs=net,
        tensile=g["tensile"][select].sum(axis=1).mean(),
        filmDrag=scaled(d["wallF"]),
        pressureDrag=scaled(d["wallP"]),
    )
    if a:
        compare(
            key, t, np.cumsum(d["lift"]), alpha, {k: g["drag"][:, j] for j, k in enumerate(bins)}
        )
        rear = bins >= 18
        # The peak of each 5 degree bin (not an azimuthal mean).
        rearPeak = g["peak"][select][:, rear].max()
        settled = spread("drag") <= 0.01
        row.update(
            active=alpha[select].mean(),
            full=full[select].mean(),
            wet=filled[select].mean(),
            activeSpan=spread("active"),
            rearPeak=rearPeak,
            rearDragAfter2=abs(g["drag"][t > 2 + 1e-7][:, rear]).sum(axis=1).max(),
            rearPressureAfter2=g["loaded"][t > 2 + 1e-7][:, rear].sum(axis=1).max(),
            rearMaxAfter2=g["peak"][t > 2 + 1.0e-7][:, rear].max(),
            rearFill=g["fill"][select][:, rear].sum(axis=1).mean() / g["area"][0, rear].sum(),
            rearLoad=g["loaded"][select][:, rear].sum(axis=1).max(),
            symmetry=peak(d["drag"][select] / dt[select] * 2 / pi),
        )
    else:
        L = lift[select].mean()
        settled = max(spread("drag"), spread("lift")) <= 0.01
        row.update(
            L=L,
            Lspan=spread("lift"),
            Lsd=lift[select].std(),
            tilt=degrees(D, L),
            Lmin=lift[select].min(),
            Lmax=lift[select].max(),
            tiltSpan=spread("tilt"),
        )
    row.update(steady=settled)
    if (path / "wake.csv").exists():
        shells(path, key, t[-1])
    if not (ok and settled):
        row["use"] = "failed"
    elif row["edgeAbs"] > 1e-8:
        row["use"] = "edge-loaded"
    elif m["law"] in ("on", "bound"):
        row["use"] = "control"
    elif m["tag"].startswith("wake"):
        row["use"] = "repeat"
    elif a:
        row["use"] = "A primary"
    else:
        row["use"] = "B inference only"
    for j, k in enumerate(bins):
        area = g["area"][0, j]
        item = dict(run=key, from_deg=5 * k, to_deg=5 * (k + 1), area=area)
        for label in ("fill", "outer", "loaded", "drag", "lift", "tensile", "edge", "peak"):
            v = g[label][select, j].mean()
            item[label] = v / area if label in ("fill", "outer", "loaded") else v
        if a:
            del item["lift"]
        sectors.append(item)


def sharp(path, m, d, row):
    t = d["t"]
    valid = (
        (abs(d["dm"]) <= 0.01)
        & (abs(d["dp"]) <= 0.02)
        & (abs(d["de"]) <= 0.02)
        & (d["residual"] <= 1.0e-7)
    )
    last = t[np.logical_and.accumulate(valid)][-1]
    row.update(
        growthFactor={
            "quarter": 0.25,
            "quarterWide": 0.25,
            "quarterTime": 0.25,
            "quarterFine": 0.25,
            "eighth": 0.125,
            "light": 0.5,
            "retain": 0.5,
            "moderate": 0.5,
        }.get(m["tag"], 1),
        use="prefix only" if last > 2 else "failed before immersion",
        validTo=last,
        maxMass=peak(d["dm"]),
        maxP=peak(d["dp"]),
        maxE=peak(d["de"]),
        linear=peak(d["residual"]),
        balance=bool(valid.all()),
        minKPa=d["pmin"].min(),
        endGap=d["gap"][-1],
    )
    if m["end"] < 10 and valid.all() and abs(t[-1] - m["end"]) < 1e-7:
        row["use"] = "short control"
    if last >= 5.38:
        item = compare(
            row["run"], t, d["J"], d["angle"], {j: d[f"ring{j}"] for j in range(36)}, True
        )
        for k in ("dm", "dp", "de"):
            item[k] = np.diff(np.interp([2.38, 5.38], t, d[k]))[0]
        item["momentum"] = item["D"] - 2 * item["dp"] / (3 * pi)
        item["work"] = item["D"] + 2 * item["de"] / (3 * pi)
    # Never score a failed prefix. Give the last valid time after immersion.
    if last > 2:
        row.update(
            validMean=2 / pi * (np.interp(last, t, d["J"]) - np.interp(2, t, d["J"])) / (last - 2)
        )
    for j in range(1, int(t[-1] + 1.0e-8)):

        def diff(label):
            return np.diff(np.interp([j, j + 1], t, d[label]))[0]

        history.append(
            dict(
                run=row["run"],
                start=j,
                drag=2 / pi * diff("J"),
                active=np.average(d["angle"][1:], weights=np.diff(np.clip(t, j, j + 1))),
                valid=j + 1 <= last + 1.0e-8,
                dm=diff("dm"),
                dp=diff("dp"),
                de=diff("de"),
            )
        )
    if abs(t[-1] - 10) < 1.0e-7:
        select = t > m["end"] - 3
        row.update(
            begin=m["end"] - 3,
            D=np.mean([x["drag"] for x in history[-3:]]),
            Dspan=np.ptp([x["drag"] for x in history[-3:]]),
            contact=np.average(d["angle"][select], weights=delta(np.clip(t, 7, 10))[select]),
        )
        row.update(steady=row["Dspan"] <= 0.01)


for path in sorted(Path("runs").glob("*/*")):
    if not (path / "result").exists():
        raise RuntimeError(f"Pending {path.name}")
    meta = json.loads((path / "meta.json").read_text())
    rc = (path / "result").read_text().split()[0]
    d = read(path / "trace.csv")
    last = d["t"][-1]
    err = (path / "log").read_text().splitlines()
    row = dict(
        run=path.name,
        case=meta["case"],
        use="",
        law=meta["law"],
        tag=meta["tag"],
        h=meta["h"],
        dt=meta["dt"],
        outer=meta["outer"],
        edge_or_cfl=meta["edge"],
        jet=meta["jet"],
        end=last,
        rc=rc,
        error=err[-1] if err else "",
    )
    row.update(place(path, meta, len(d["t"]) - int(meta["case"] == "Z")))
    if meta["case"] == "Z":
        sharp(path, meta, d, row)
    else:
        wall(path, meta, d, row)
    table.append(row)

for path in sorted(Path("steady").glob("*")):
    auxiliary(path)
    args = (path / "args").read_text().split()
    if not (path / "result").exists():
        raise RuntimeError(f"Pending {path.name}")
    d = read(path / "trace.csv")
    row = dict(
        run="steady-" + path.name,
        case="steady",
        law="smooth",
        tag=path.name,
        h=args[1],
        outer=args[2],
        length=args[3],
        sigma=args[4] if len(args) > 4 else 0,
        initial=args[5] if len(args) > 5 else 60,
        rc=(path / "result").read_text().strip(),
        pid=(path / "pid").read_text().strip(),
    )
    row.update({k: v[-1] for k, v in d.items()})
    row.update(
        D=row.pop("drag"),
        contact=row.pop("angle"),
        Dspan=np.ptp(d["drag"][-5:]),
        angleSpan=np.ptp(d["angle"][-5:]),
    )
    row.update(
        balance=bool(
            row["peak"] < 0.02
            and abs(row["D"] - row["momentum"]) < 0.01
            and row["minCp"] >= -0.02
            and row["minGap"] >= 0
            and row["residual"] <= 1e-7
        )
    )
    row["use"] = (
        "rejected"
        if not row["balance"]
        else "pilot"
        if path.name.startswith("pilot")
        else "steady check"
    )
    table.append(row)
    for k, v in enumerate(np.loadtxt(path / "rings.csv")):
        if v:
            sectors.append(dict(run=row["run"], from_deg=5 * k, to_deg=5 * (k + 1), drag=v))

for path in sorted(Path("replay").glob("*")):
    if path.is_dir():
        auxiliary(path)
for row in table:
    if row["case"] not in ("A", "steady"):
        continue
    for start in (0, 15, 30, 45, 60, 90):
        stop = {60: 90, 90: 180}.get(start, start + 15)
        ring = [x for x in sectors if x["run"] == row["run"] and start <= x["from_deg"] < stop]
        item = dict(run=row["run"], from_deg=start, to_deg=stop, drag=sum(x["drag"] for x in ring))
        if row["case"] == "A" and ring:
            area = sum(x["area"] for x in ring)
            item.update(
                area=area,
                axialPerArea=pi * item["drag"] / area,
                tensile=sum(x["tensile"] for x in ring),
            )
        nose.append(item)
    assert abs(sum(x["drag"] for x in nose if x["run"] == row["run"]) - row["D"]) < 1e-8
write("matched", matched)
write("aux", samples)
write("nose", nose)
write("wake", wake)
write("table", table)
write("rings", sectors)
write("units", history)
write("checks", tests)
changes = []
for base in table:
    if "mix" not in base or base["tag"] not in ("base", "edge"):
        continue
    for target in table:
        if target["case"] != base["case"] or target["law"] != base["law"] or target == base:
            continue
        if base["tag"] == "edge" and target["tag"] not in (
            "edgeFine",
            "edgeWide",
            "edgeTime",
            "far",
        ):
            continue
        item = dict(run=target["run"], reference=base["run"])
        for key in (
            "D",
            "L",
            "tilt",
            "active",
            "full",
            "wet",
            "mix",
            "mixPct",
            "pressureDrag",
            "filmDrag",
            "pressLoss",
            "filmLoss",
            "retainedExport",
        ):
            if key in base:
                item[key] = target[key] - base[key]
        changes.append(item)
write("changes", changes)
for domain in sorted(set(x["domain"] for x in samples)):
    group = [x for x in samples if x["domain"] == domain]
    print("auxiliary", domain, len(group), "workers")
    print(
        {col: int(sum(r[col] for r in group)) for col in ("samples", "misses", "local", "remote")}
    )
for k, group in sorted(placements.items()):
    print("domain, sharp", k, len(group), "workers")
    print(
        {col: int(sum(r[col] for r in group)) for col in ("samples", "misses", "local", "remote")}
    )
    print({col: np.median([r[col] for r in group]).item() for col in ("usage", "rate")})
print(
    len(table),
    "cases",
    len(tests),
    "water, failed checks",
    [r["run"] for r in tests if not r["passed"]],
)
print(
    "max",
    {
        k: float(max(a[k] for a in tests))
        for k in ("residual", "workSteps", "rings", "motion", "over")
    },
)
print("smallest loss", min(a["minLoss"] for a in tests))

print("max work split error", max(abs(r["splitError"]) for r in table if "mix" in r))
print("unsteady", [r["run"] for r in table if "mix" in r and not r["steady"]])
print("matched", [r["run"] for r in matched if "momentum" in r])


def previous():
    """Reconstruct water impulse at the existing S3 steel crossings."""
    s3 = Path("src/examples/PETSc/FreeSurface/S3")
    with (s3 / "s3-energy.csv").open() as stream:
        energy = {r["run"]: r for r in csv.DictReader(stream) if r["event"] == "plane"}
    with (s3 / "s3-steel.csv").open() as stream:
        data = list(csv.DictReader(stream))
    for steel in data:
        if steel["case"] not in ("W2", "W3", "W4"):
            continue
        row = energy[steel["run"]]
        mass = 1000 * float(steel["mass_kg"])
        speed = float(steel["U_m_s"])
        angle = np.deg2rad(float(steel["down_deg"]))
        gravity = 0.00981 * float(steel["plane_ms"])
        drag = mass * (speed * np.cos(angle) - float(steel["plane_vx_m_s"]))
        lift = mass * (speed * np.sin(angle) + float(steel["plane_vz_m_s"]) + gravity)
        yield dict(
            run=steel["run"],
            shot=steel["case"],
            law=steel["law"],
            h=steel["h_R"],
            dt=steel["dt_tau"],
            outer=steel["outer_min_R"],
            depth=steel["depth_R"],
            time_ms=steel["plane_ms"],
            speed=steel["plane_speed_m_s"],
            drag_mNs=drag,
            lift_mNs=lift,
            tilt=degrees(drag, lift),
            work_J=row["wall_J"],
            mix_J=row["mixing_J"],
            mixPct=100 * float(row["mixing_frac_wall"]),
            projection_J=row["projection_J"],
        )


write("existing", list(previous()))
