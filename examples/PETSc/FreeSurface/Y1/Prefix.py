# Distributed under the Boost Software License, Version 1.0.
"""Check fully written stages of an active run without scoring a partial interval."""
import sys
import numpy as np
from Compare import history
from Campaign import root
from Ledger import ledger

for name in sys.argv[1:]:
    path = root / "runs" / name
    a = history(path)
    row = dict(speed=-a.vz[0], mode=(path/"command").read_text().split()[-2])
    steps = []
    sector_x = None
    if row["mode"].startswith("sector"):
        cuts = np.genfromtxt(path/"cuts.csv", delimiter=",", skip_header=1,
                             usecols=(0, 8), invalid_raise=False, ndmin=2)
        sector_x = 4*np.bincount(cuts[:,0].astype(int), weights=cuts[:,1], minlength=len(a))[1:]
    ledger(path, a, row, steps, sector_x)
    print(name, len(a)-1, "wall", a.wall[-1], "complete budgets", len(steps))
    print({k: float(v) for k,v in row.items() if k.endswith(("_error", "_gains"))})
