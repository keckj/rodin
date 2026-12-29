# Distributed under the Boost Software License, Version 1.0.
"""Compare the unadjusted steel and soft histories to the E1 archive."""
import csv
from pathlib import Path
import numpy as np


def read(path):
    with path.open() as stream:
        return [{k:v for k,v in r.items() if k != "wall"} for r in csv.DictReader(stream)]


pairs = [(f"N_W{i}-frozen-base-01",f"W{i}-base") for i in range(1,5)]
pairs += [(f"S_{i}-100",f"S_{i}-100") for i in ("V2","A","B")]
for original,key in pairs:
    old = read(Path("e1")/(original+".csv"))
    new = read(Path("runs")/key/"history.csv")
    print(key,len(old),len(new),"identical except elapsed time",old==new)
    for k in ("time","x","z","vx","vz","ix","iz"):
        a = np.array([float(i[k]) for i in old])
        b = np.array([float(i[k]) for i in new])
        n = min(len(a),len(b))
        if not np.array_equal(a,b):
            print(k,"common steps max absolute difference",max(abs(a[:n]-b[:n])))
