# Distributed under the Boost Software License, Version 1.0.
"""Cross-check archived outputs, recover per-domain rates from delta step counts."""

import csv
import json
from pathlib import Path
from statistics import median
from Records import save


def placement():
    result = []
    for path in sorted(Path("logs").glob("*.jsonl")):
        buckets = {}
        for line in path.read_text().splitlines():
            item = json.loads(line)
            bucket = buckets.setdefault(item["node"], [])
            bucket.append(item)
        for node, samples in buckets.items():
            local = other = miss = 0
            rates = []
            for item in samples:
                miss += item["observed"] != item["cpu"]
                for key, pages in item["pages"].items():
                    if key == f"N{node}":
                        local += pages
                    else:
                        other += pages
            for case in sorted({item["case"] for item in samples}):
                run = Path("runs", path.stem, case)
                with (run / "history.csv").open() as stream:
                    next(stream)
                    start = next(stream, "")
                    if not start:
                        continue
                    end = start
                    for row in stream:
                        end = row
                    steps = int(end.split(",")[0]) - int(start.split(",")[0])
                    elapsed = float((run / "seconds").read_text())
                    if steps and (run / "code").read_text() == "0":
                        rates.append(steps / elapsed)
            result.append(
                dict(
                    phase=path.stem,
                    node=node,
                    samples=len(samples),
                    miss=miss,
                    local=local,
                    other=other,
                    load=median(x["load"] for x in samples),
                    completedSampled=len(rates),
                    medianStepsPerSec=median(rates) if rates else None,
                )
            )
            assert not miss
    save("placement", result)
    for node in sorted({r["node"] for r in result}):
        rows = [r for r in result if r["node"] == node]
        print(node, *(sum(r[k] for r in rows) for k in ("samples", "miss", "local", "other")))
        print([r for r in rows if r["phase"] in ("prefix", "main")])


def verify():
    def read(name):
        return list(csv.DictReader(open("out/z3-" + name + ".csv")))

    runs = {r["case"]: r for r in read("runs")}
    inverse = {r["case"]: r for r in read("inverse")}
    assert len(runs) + len(inverse) == len(list(Path("runs").glob("*/*/code")))
    for name in ("budgets", "inverse-budgets"):
        for r in read(name):
            assert abs(float(r["force"]) - float(r["byMomentum"]) - float(r["dp"])) < 1e-10
            assert abs(float(r["byEnergy"]) - float(r["work"]) - float(r["de"])) < 1e-10
    for name in ("runs", "inverse"):
        rows = [r for r in read(name) if r["accepted"] == "1"]
        print(name, len(rows))
        for key, bound in dict(
            dm=0.01, dp=0.02, de=0.02, recoil=1e-8, residual=1e-7, ring=1e-8
        ).items():
            maximum = max(abs(float(r[key])) for r in rows)
            print(key, maximum)
            assert maximum < bound
    old = {r["id"]: r for r in csv.DictReader(open("ReferenceZ2.csv"))}
    for u in (4, 6):
        for law, phase, label in [("A", "radiusA", "cylinder"), ("R", "retryA", "released")]:
            r = runs[f"main/{u}-base-{law}"]
            z = old[f"{phase}-{u}1-0.025-{label}"]
            for j in range(1, 6):
                assert float(r[str(j)]) == float(z["L" + str(j)])
    print("Z2 identical through fifth 5")
    for r in read("table"):
        if r["measured"]:
            e = float(r["computed"]) - float(r["measured"])
            assert (abs(e) <= float(r["band"])) == (r["point"] == "pass")
        if r["zeroG"]:
            assert abs(float(r["computed"]) - float(r["gravity"]) - float(r["zeroG"])) < 1e-12
    projected = [r for r in inverse.values() if r["phase"] == "projection"]
    assert len(projected) == 18 and all(r["all5"] == "1" for r in projected)
    print("band and gravity checks passed")


if __name__ == "__main__":
    placement()
    verify()
