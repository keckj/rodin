# Distributed under the Boost Software License, Version 1.0.
"""Independent checks on the delivered intervals, controls and archive inventory."""

import csv
from collections import Counter
import math
from pathlib import Path
from statistics import mean, median
import xml.etree.ElementTree as ET


def read(key):
    with open(f"out/z4-{key}.csv") as stream:
        return list(csv.DictReader(stream))


def close(x, y):
    assert abs(float(x) - float(y)) < 1e-10, (x, y)


def verify_axis():
    runs = read("runs")
    assert len(runs) == len(list(Path("runs").glob("cap*/*/args")))
    for r in runs:
        assert float(r["preTrigger"]) == 0
        path = Path("runs", r["case"])
        assert (path / "code").read_text() == r["exit"]
        if r["scored"] == "1":
            assert float(r["clearance"]) >= -1.0e-4
        for key, bound in (
            ("dm", 0.01),
            ("dp", 0.02),
            ("de", 0.02),
            ("residual", 1.0e-7),
            ("recoil", 1.0e-8),
        ):
            assert abs(float(r[key])) < bound
    observations = read("records")
    assert len(set(r["record"] for r in observations)) == 18
    lead = {
        2: [1.026, 0.703, 0.514, 0.470, 0.476],
        4: [0.924, 0.646, 0.428, 0.384, 0.359, 0.344, 0.340, 0.333],
        6: [0.908, 0.631, 0.413, 0.364, 0.339, 0.327, 0.315, 0.310],
    }
    printed = [(0.312, 0.293), (0.353, 0.324), (0.370, 0.306), (0.369, 0.336)]
    rigid = [(0.313, 0.226), (0.272, 0.195), (0.278, 0.235), (0.316, 0.270)]
    records = {(r["record"], int(r["bin"])): float(r["lead"]) for r in observations}
    for u, targets in lead.items():
        for i, v in enumerate(targets, 1):
            close(round(records[f"V{u}_rigid_R2964", i], 3), v)
    for u in range(3, 7):
        for label, series in (("k21600_alpha012", printed), ("rigid", rigid)):
            for i, v in enumerate(series[u - 3], 4):
                close(round(records[f"V{u}_{label}_R2223", i], 3), v)
    budgets = read("budgets")
    for r in budgets:
        j = float(r["impulse"])
        close(j, r["byBody"])
        close(j - float(r["byMomentum"]), r["dp"])
        close(float(r["byEnergy"]) - float(r["work"]), r["de"])
        disk = math.pi * float(r["L"]) / 10 - j
        if r["bin"] == "1":
            a = 0.0025 if r["case"].split("-")[-1] in ("start", "fineStart") else 0.005
            close(disk, 4 * (3 * a) ** 1.5 / 3)
        else:
            close(disk, 0)
    tab = [r for r in read("table") if r["measured"]]
    for u, expected in [(2, 5), (4, 9), (6, 13)]:
        rr = [r for r in tab if int(r["U"]) == u]
        assert len(rr) == expected
        for i, r in enumerate(rr, 1):
            y = records[f"V{u}_rigid_R2964", i]
            close(y, r["measured"])
            close(r["computed"], r["L_" + r["source"]])
            close(float(r["computed"]) - y, r["error"])
            close(r["band"], max(0.08, 0.2 * y))
            assert abs(float(r["error"])) <= float(r["band"])
            assert float(r["maxChange"]) <= max(0.05, 0.1 * y)
            assert not r["missing"] and r["marginal"] == "0" and r["verdict"] == "pass"
        for k in (5, expected):
            assert (
                abs(
                    sum(float(r["computed"]) for r in rr[:k])
                    / sum(float(r["measured"]) for r in rr[:k])
                    - 1
                )
                <= 0.15
            )
    for row in read("means"):
        u, n = int(row["U"]), int(row["bins"])
        key = "computed" if row["tag"] == "computed" else "L_" + row["tag"]
        q = [r for r in tab if int(r["U"]) == u and int(r["bin"]) <= n]
        close(row["computed"], mean(float(r[key]) for r in q))
        close(row["measured"], mean(float(r["measured"]) for r in q))
    print("Axis", len(runs), "segments", len(budgets), "intervals", len(tab), "measured fifths")
    print("Brief matches all 21 cap, 8 printed and 8 rigid values")
    print("Axis status", Counter(r["stop"].split()[0] for r in runs))
    for node in sorted(set(r["node"] for r in read("placement"))):
        s = [r for r in read("placement") if r["node"] == node]
        print(
            "Axis NUMA",
            node,
            *[sum(int(r[k]) for r in s) for k in ("samples", "miss", "local", "other")],
        )
        assert all(r["miss"] == "0" for r in s)


def verify_water():
    rows = read("water")
    s = read("water-fifths")
    assert len(rows) == len(list(Path("water").glob("*/*/result")))
    assert Counter(r["case"].split("/")[0] for r in rows) == dict(
        drops=64, vertical=64, tall=32, separate=16, tallTransfer=8, outer=16
    )
    axis = {(r["U"], r["bin"]): r for r in read("table")}
    for r in rows:
        series = [f for f in s if f["case"] == r["case"]]
        if r["chart"] == "pilot":
            assert not series and r["exit"] == "-11"
            continue
        assert r["exit"] == "0" and r["energyPass"] == "1"
        assert float(r["ledger"]) < 1e-7
        assert int(r["live"]) > 0 and int(r["miss"]) == 0
        assert len(series) == (9 if r["U"] == "4" else 13)
        for f in series:
            entry = axis[r["U"], f["bin"]]
            close(f["axis"], entry["computed"])
            close(f["measured"], entry["measured"])
            if r["chart"] == "vertical":
                close(f["computed"], entry["S2_" + r["tag"] + "_" + r["law"]])
        close(r["full"], mean(float(f["computed"]) for f in series))
        close(r["first"], mean(float(f["computed"]) for f in series[:5]))
        close(r["lateral"], mean(float(f["lateral"]) for f in series))
        if r["law"] in ("off", "vent"):
            assert abs(float(r["pull"])) <= 1e-9
        for label, reference in (("data", "measured"), ("axis", "axis")):
            for count, interval in ((5, "First"), (len(series), "Full")):
                sub = series[:count]
                observed = mean(float(f[reference]) for f in sub)
                ratio = mean(float(f["computed"]) for f in sub) / observed - 1
                close(ratio, r[label + interval + "Rel"])
                lat = mean(float(f["lateral"]) for f in sub)
                passed = abs(ratio) <= 0.15 and abs(lat) <= 0.03
                for f in sub:
                    b = float(f[reference])
                    ok = abs(float(f["computed"]) - b) <= max(0.08, 0.2 * b)
                    assert int(f[label + "Pass"]) == ok
                    passed &= ok
                assert int(r[label + interval + "Pass"]) == passed
    valid = [r for r in rows if r["exit"] == "0"]
    for node in sorted(set(r["domain"] for r in valid)):
        d = [r for r in valid if r["domain"] == node]
        print(
            "Water NUMA",
            node,
            len(d),
            *[sum(float(r[k]) for r in d) for k in ("live", "miss", "local", "remote")],
            *[median(float(r[k]) for r in d) for k in ("load", "steps_s")],
        )
    print("Water", len(valid), "accepted", len(s), "intervals")
    for test in ("dataFirstPass", "dataFullPass", "axisFirstPass", "axisFullPass"):
        print(test, [r["case"] for r in valid if r[test] == "0"])
    changes = read("water-changes")
    print("Paired changes", len(changes), "outside band", sum(bool(r["miss"]) for r in changes))
    for r in changes:

        def values(chart, tag):
            return [
                float(v["computed"])
                for v in s
                if (v["chart"], v["tag"], v["law"], v["U"]) == (chart, tag, r["law"], r["U"])
            ]

        delta = [
            a - b
            for a, b in zip(
                values(r["chart"], r["tag"]), values(r["otherChart"], r["otherTag"]), strict=True
            )
        ]
        close(max(map(abs, delta)), r["maximum"])
        n = 9 if r["U"] == "4" else 13
        assert len(delta) == n
        failed = []
        for i, d in enumerate(delta, 1):
            close(d, r[str(i)])
            y = float(axis[r["U"], str(i)]["measured"])
            if abs(d) > max(0.05, 0.1 * y):
                failed.append(str(i))
        assert " ".join(failed) == r["miss"]
        close(max(map(abs, delta[:5])), r["maxFirst"])
        close(mean(delta[:5]), r["first"])
        close(mean(delta), r["full"])
    v = {(r["tag"], r["law"], r["U"]): r for r in valid if r["chart"] == "vertical"}
    for coarse, fine in (
        ("h0.125us50", "half"),
        ("h0.1us50", "softFine"),
        ("steel", "finer"),
        ("steel", "finerTime"),
        ("steel", "finerSpace"),
    ):
        for fields in (("gross_lossP", "gross_lossF"), ("gross_mixStep",)):

            def gross(r):
                return sum(float(r[key]) for key in fields)

            change = [
                gross(v[fine, law, u]) / gross(r) - 1
                for (tag, law, u), r in v.items()
                if tag == coarse
            ]
            assert len(change) == 8
            print(coarse, fine, fields, min(change), max(change))
    svg = ET.parse("out/z4-force.svg")
    assert len(svg.findall(".//{*}path")) > 100
    print("Figure and changes verified")


if __name__ == "__main__":
    verify_axis()
    verify_water()
