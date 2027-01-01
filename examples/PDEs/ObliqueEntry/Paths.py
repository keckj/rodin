# Distributed under the Boost Software License, Version 1.0.
"""Integrate the end velocities with the original right rectangle rule."""
import csv
from math import hypot, atan2, degrees

for case in ("W2", "W4", "cap"):
    with open(case+".csv") as raw, open(case+".dat","w") as out:
        print(0,0,0,file=out)
        x = z = t = error = 0.
        for r in csv.DictReader(raw):
            end=float(r["t"])
            if case=="cap":
                z=-float(r["d"])
            else:
                x+=float(r["vx"])*(end-t)
                z+=float(r["vz"])*(end-t)
                error=max(error,abs(z+1-float(r["z"])))
            print(end,x,z,file=out)
            t=end
        print(case,t,x,z,error)
        if error>1e-10:
            raise ValueError("trajectory mismatch")
open("E1.dat","w").write("0 0 0\n0.03 0.09 -0.03\n")
open("Z2.dat","w").write("0 0 0\n0.2 0 -0.2\n")
