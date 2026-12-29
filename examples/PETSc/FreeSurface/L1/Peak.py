# Distributed under the Boost Software License, Version 1.0.
"""Nondimensional rigid nose drag on rolling 0.05 R/V windows."""
import csv
import math
from pathlib import Path


def peak(rows):
    step = rows[0]["t"]
    size = round(.05/step)
    assert abs(size*step-.05) < 1e-10
    cf = [2*r["lift"]/math.pi/step for r in rows]
    smoothed = [sum(cf[i:i+size])/size for i in range(len(cf)+1-size)]
    return max(smoothed), (smoothed.index(max(smoothed))+size/2)*step, max(cf)


if __name__ == "__main__":
    for f in Path("runs").glob("*/steep*.csv"):
        with f.open() as stream:
            rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
        if rows and rows[-1]["t"]>.9999:
            print(f, *peak(rows),sum(r["steep"] for r in rows))

