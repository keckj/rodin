# Distributed under the Boost Software License, Version 1.0.
"""Control-volume energy audit using only saved S2 and S3 histories."""

import csv
from pathlib import Path
import numpy as np
from Reduce import history, write, totals, read_run

radius = 0.0035
density = 1000
mass = 0.001397


def ledger(source, case, speed):
    a = history(source)
    early = case == "E1"
    tau = a["t"] / (np.sqrt(10) if early else 1)
    if early:
        end = 0.03
        direction = np.array([3, -1]) / np.sqrt(10)
        np.testing.assert_allclose(
            np.array([a["vx"], a["vz"]]).T, np.tile(direction, (len(tau), 1)), atol=2e-14
        )
        np.testing.assert_allclose(a["z"], 1 - tau, atol=2e-14)
    else:
        j = np.flatnonzero((a["z"] >= 1) & (a["vz"] > 0))[0]
        end = np.interp(1, a["z"][j - 1 : j + 1], tau[j - 1 : j + 1])
    unit = density * radius**3 * speed**2
    data = {k: a[k] * unit for k in ["work", "energy", "projection", "mixing", "dE"]}
    data["ports"] = data["work"] + data["dE"] - data["energy"] - data["projection"] - data["mixing"]
    assert np.min(np.diff(data["ports"])) > -1e-10
    for k in ["lossP", "lossF", "mixStep", "wallP", "wallF"]:
        data[k] = unit * np.cumsum(a[k])
    np.testing.assert_allclose(data["mixStep"], data["mixing"], atol=2e-12, rtol=0.0)
    np.testing.assert_allclose(
        data["lossP"] + data["lossF"], data["projection"], atol=2e-8, rtol=0.0
    )
    data["B"] = np.cumsum(a["drag"]) * unit / speed
    data["L"] = np.cumsum(a["lift"]) * unit / speed
    for q in "BL":
        data["front" + q] = np.cumsum(a["front" + q]) * unit / speed
        data["rear" + q] = np.cumsum(a["rear" + q]) * unit / speed
        data["belly" + q] = (
            np.cumsum(a["belly" + q] + a["upper" + q] + a["sides" + q]) * unit / speed
        )
        np.testing.assert_allclose(
            sum(data[k + q] for k in ["front", "belly", "rear"]), data[q], atol=1e-12, rtol=0.0
        )
    data["wet"] = a["wet"]
    data["loaded"] = a["loaded"]
    data["depth"] = 1 - a["z"]

    def sample(t):
        result = {k: np.interp(t, tau, arr, left=0.0) for k, arr in data.items()}
        result["tilt"] = np.degrees(np.arctan2(result["B"], result["L"]))
        return result

    times = [("return", 0.0, end)]
    if not early:
        ref = sample(end)
        v = np.array([np.interp(end, tau, a[k]) for k in ("vx", "vz")]) * speed
        saved = list(csv.DictReader(open("z6-s2.csv")))
        line = [r for r in saved if r["case"] == case and r["setting"] == "saved"][-1]
        assert abs(float(line["tau"]) - end) < 1e-10
        assert abs(float(line["planeSpeed"]) - np.linalg.norm(v)) < 1e-9
        for k in ["work", "projection", "mixing", "energy"]:
            assert abs(float(line["S2" + k]) * unit - ref[k]) < 1e-11
        for k in ["B", "L"]:
            assert abs(float(line[k]) * unit / speed - ref[k]) < 1e-11
        j = np.argmax(np.hypot(*[v[200:] - v[:-200] for v in [data["B"], data["L"]]]))
        peak = tau[j + 100]
        deepest = tau[np.argmin(a["z"])]
        times += [
            ("first", 0.0, 1.0),
            ("toPeak", 0.0, peak),
            ("peakWindow", peak - 0.5, peak + 0.5),
            ("toBottom", 0.0, deepest),
            ("rise", deepest, end),
            ("record", 0.0, tau[-1]),
        ]
    else:
        times = [("diskWindow", 0.0, end), ("resolved", 0.005, end), ("delayed", 0.01, end)]
        for t in (0.012, 0.015, 0.018, 0.021, 0.024, 0.025, 0.027, 0.028):
            for start in (0.005, 0.01):
                times.append(("common", start, t))
    for name, start, t in times:
        a0 = sample(start)
        b = sample(t)
        row = dict(case=case, source=source.stem, window=name, start=start, t=t)
        for k in data:
            row[k] = b[k] if k in ["wet", "loaded", "depth"] else b[k] - a0[k]
        row["tilt"] = np.degrees(np.arctan2(row["B"], row["L"]))
        row["loss"] = row["projection"] + row["mixing"]
        for k in ["loss", "projection", "mixing", "ports", "energy"]:
            row[k + "Share"] = row[k] / row["work"]
        if not early:
            row["brakeFraction"] = row["B"] / ref["B"]
            row["liftFraction"] = row["L"] / ref["L"]
            row["planeSpeed"] = np.linalg.norm(v)
        yield row


def paired(rows):
    for phase in ["match", "gate2", "linear", "moving", "graded", "lip"]:
        for run in sorted(Path("runs", phase).glob("*/code")):
            a = read_run(run.parent)
            a.update(totals(a))
            unit = density * radius**3 * 100
            for row in rows:
                t = row["t"]
                if row["case"] != "E1" or row["start"] != a["t"][0] or t > a["t"][-1] + 1e-12:
                    continue
                if phase != "match" and t < 0.03 - 1e-12:
                    continue

                def at(k):
                    return np.interp(t, a["t"], a[k])

                last = np.searchsorted(a["t"], t, side="left").clip(0, len(a["t"]) - 1)
                if not a["balance"][last]:
                    continue
                jet = (at("trimE") + at("sweepE")) * unit
                work = at("work") * unit
                valid = phase == "match" and max(a["band"][: last + 1]) < 2
                yield dict(
                    phase=phase,
                    run=run.parent.name,
                    source=row["source"],
                    cleanPrefix=valid,
                    start=row["start"],
                    end=t,
                    sharpWork=work,
                    jet=jet,
                    jetShare=jet / work,
                    trim=unit * at("trimE"),
                    swept=unit * at("sweepE"),
                    side=unit * at("sideE"),
                    retained=unit * (at("E") - a["E"][0]),
                    error=unit * at("de"),
                    relE=at("relE"),
                    relP=at("relP"),
                    S2work=row["work"],
                    loss=row["loss"],
                    lossShare=row["lossShare"],
                    S2ports=row["ports"],
                    S2projection=row["projection"],
                    S2mixing=row["mixing"],
                    S2stored=row["energy"],
                    difference=jet - row["loss"],
                    ratio=jet / row["loss"],
                    sharpB=(at("B") - a["B"][0]) * unit / 10,
                    sharpL=(at("L") - a["L"][0]) * unit / 10,
                    S2B=row["B"],
                    S2L=row["L"],
                    sharpArea=at("area"),
                    S2area=row["wet"],
                )


if __name__ == "__main__":
    rows = list(ledger(Path("W2.csv"), "W2", 58.41)) + list(ledger(Path("W4.csv"), "W4", 56.69))
    for f in sorted(Path(".").glob("early-*.csv")):
        rows.extend(ledger(f, "E1", 10 * np.sqrt(10)))
    write("energy", rows)
    pairs = list(paired(rows))
    if pairs:
        write("paired", pairs)
    for row in rows:
        print(
            row["case"],
            row["window"],
            *[round(row[k], 8) for k in ["t", "B", "L", "work", "loss", "ports", "lossShare"]],
        )
