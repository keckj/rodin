# Distributed under the Boost Software License, Version 1.0.
"""Check fully written stages of an active run without scoring a partial interval."""
import sys
from Compare import history
from Campaign import root
from Ledger import ledger

for name in sys.argv[1:]:
    path = root / "runs" / name
    a = history(path)
    row = dict(speed=-a.vz[0], mode=(path/"command").read_text().split()[-2])
    steps = []
    ledger(path, a, row, steps)
    print(name, len(a)-1, "wall", a.wall[-1], "complete budgets", len(steps))
    print({k: float(v) for k,v in row.items() if k.endswith(("_error", "_gains"))})
