# Distributed under the Boost Software License, Version 1.0.
"""Independent checks of the force series, ledger signs and worker placement."""

import csv
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from Reduce import history, output, root, write

rows = list(csv.DictReader((output / "z2-table.csv").open()))
complete = [r for r in rows if r["mean"]]
print("counts", len(rows), sum(int(r["accepted"]) for r in rows), len(complete))
print("warnings", [(r["id"], r["pmin"]) for r in rows if r["law"] == "common" and r["warn"] == "1"])
print("exclusions", [(r["id"], r["end"]) for r in rows if r["status"] == "1"])
print(
    "ledger failures",
    [(r["id"], r["end"]) for r in rows if r["eligible"] == "1" and r["accepted"] == "0"],
)
print("control gaps", [r["id"] for r in complete if float(r["force45"]) <= 0])
numa = defaultdict(list)
for path in sorted((root / "logs").glob("*.jsonl")):
    for line in path.read_text().splitlines():
        s = json.loads(line)
        numa[s["node"]].append(s)
for node, samples in numa.items():
    local = sum(s["pages"].get("N" + str(node), 0) for s in samples)
    allpages = sum(sum(s["pages"].values()) for s in samples)
    print(
        "placement",
        node,
        len(samples),
        sum(s["observed"] != s["cpu"] for s in samples),
        local,
        allpages - local,
        np.median([s["load"] for s in samples]),
        np.median(
            [s["rate"] for s in samples if s["case"].startswith(("prefix", "early", "extra"))]
        ),
    )
# The rate field of a suffix includes the prefix step offset. Measure incremental throughput.
for stage in sorted({r["id"].split("-")[0] for r in complete}):
    speeds = []
    for r in complete:
        if not r["id"].startswith(stage + "-"):
            continue
        x = history(Path("runs", stage, r["id"], "history.csv"))
        speeds.append((x["step"][-1] - x["step"][0]) / float(r["seconds"]))
    print(stage, len(speeds), "median measured rate", np.median(speeds))
summary = []
for r in complete:
    name = r["id"]
    stage, motion, tag, law = name.split("-")
    base = "extra" if stage == "radiusD" else "prefix"
    a = history(Path("runs", base, f"{base}-{motion}-{tag}", "history.csv"))
    b = history(Path("runs", stage, name, "history.csv"))

    def series(k):
        return np.r_[a[k][:-1], b[k]]

    t = series("t")
    h = np.diff(t)
    force = np.diff(series("J")) / h
    for i in range(5):
        lo, hi = i / 5, (i + 1) / 5
        w = np.maximum(0, np.minimum(t[1:], hi) - np.maximum(t[:-1], lo))
        J = force @ w + (a["J"][0] if not i else 0.0)
        check = J * 10 / np.pi
        assert abs(check - float(r[f"L{i + 1}"])) < 1.0e-10
        # The rate of change is integrated over the actual covered interval only.
        L = max(lo, t[0])

        def change(k):
            return np.diff(np.interp([L, hi], t, series(k)))[0]

        body = force @ w
        byP = change("tank") - change("P") - change("pOut")
        byE = change("E") + change("eOut")
        assert abs(body - byP - float(r[f"dp{i + 1}"])) < 1.0e-9
        assert abs(byE - change("work") - float(r[f"de{i + 1}"])) < 1.0e-9
        summary.append(
            dict(
                id=name,
                bin=i + 1,
                start=L,
                end=hi,
                pressure=body,
                fromMomentum=byP,
                work=change("work"),
                fromEnergy=byE,
                volumeDefect=r[f"dm{i + 1}"],
                massCut=change("massOut"),
                momentumCut=change("pOut"),
                energyCut=change("eOut"),
                bottom=change("tank"),
            )
        )
    if tag == "0.025" and stage in ("radiusA", "retryA"):
        print(
            "primary",
            name,
            *(
                f"{float(r[k]):.6g}"
                for k in ("pmin", "dm", "dp", "de", "massOut", "pOut", "eOut", "work", "depth", "V")
            ),
        )
        i = np.flatnonzero(b["d"] >= 0.43)[0]
        print("at .43", b["d"][i], b["pmin"][i], b["tip"][i], b["angle"][i])
        if motion == "60" and law == "sphere":
            p = b["tip"]
            negative = np.where(p < 0)[0]
            print(
                "tip negative",
                b["t"][negative[0]],
                "last positive",
                b["t"][np.where(p >= 0)[0][-1]],
            )
write("z2-budgets.csv", summary)
print(
    "max bin defects",
    max(abs(d["pressure"] - d["fromMomentum"]) for d in summary),
    max(abs(d["work"] - d["fromEnergy"]) for d in summary),
)
