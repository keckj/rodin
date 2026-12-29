# Distributed under the Boost Software License, Version 1.0.
"""Compare every recorded digit apart from elapsed wall times."""
import csv
from pathlib import Path
import sys


def check(old, new, n, prefix=False):
    def states(path):
        with open(path/"history.csv") as f:
            return [{k:v for k,v in row.items() if k != "wall"} for row in csv.DictReader(f)]
    a, b = states(old), states(new)
    assert len(a) == n and (len(b) >= n if prefix else len(b) == n)
    for k, (x, y) in enumerate(zip(a, b)):
        assert x == y, (new, k, [(i, x[i], y.get(i)) for i in x if x[i] != y.get(i)])
    print(old, new, n, "identical states excluding wall time")


for h in (.075, .05):
    check(Path(f"e2/R-{h}-PETSc_Window"), Path(f"runs/R-{h}"), 41)
check(Path("runs/short-PETSc_E2"), Path("runs/short-PETSc_Window"), 201)
assert len(Path("runs/short-PETSc_Window/window.csv").read_text().splitlines()) > 2
check(Path("e2/W7-PETSc_Window"), Path("runs/prefix"), 2448)
if "--full" in sys.argv:
    check(Path("e2/W7-PETSc_Window"), Path("runs/W7-0.25-0.75"), 2448, True)
if "--rescue" in sys.argv:
    for dt in (1.5, .75):
        old = Path(f"runs/W7-0.1875-{dt}")
        length = len((old/"history.csv").read_text().splitlines())-1
        check(old, Path(f"runs/W7-rescue-{dt}"), length, True)
