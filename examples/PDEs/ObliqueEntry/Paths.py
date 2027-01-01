# Distributed under the Boost Software License, Version 1.0.
"""Integrate the end velocities with the original right rectangle rule."""

import csv
from math import hypot

for case in ("W2", "W4", "cap"):
    with open(case + ".csv") as raw, open(case + ".dat", "w") as out:
        print(0, 0, 0, file=out)
        x = z = t = error = 0.0
        for r in csv.DictReader(raw):
            end = float(r["t"])
            if case == "cap":
                z = -float(r["d"])
            else:
                x += float(r["vx"]) * (end - t)
                z += float(r["vz"]) * (end - t)
                error = max(error, abs(z + 1 - float(r["z"])))
            print(end, x, z, file=out)
            t = end
        print(case, t, x, z, error)
        if error > 1e-10:
            raise ValueError("trajectory mismatch")
open("E1.dat", "w").write("0 0 0\n0.03 0.09 -0.03\n")
open("Z2.dat", "w").write("0 0 0\n0.2 0 -0.2\n")

# Centre a 200-step window on peak resultant. Integrate a smooth velocity ramp.
for case in ("W2", "W4"):
    with open(case + ".csv") as raw:
        data = list(csv.DictReader(raw))

    def cumulative(name):
        out = [0.0]
        for row in data:
            out.append(out[-1] + float(row[name]))
        return out

    b, lift = cumulative("drag"), cumulative("lift")
    mid = max(
        range(100, len(data) - 99),
        key=lambda j: hypot(b[j + 100] - b[j - 100], lift[j + 100] - lift[j - 100]),
    )
    row = data[mid - 1]
    z = float(row["z"]) - 1
    v = float(row["vx"])
    print("peak", case, mid * 0.005, z, v)
    with open("tow" + case + ".dat", "w") as out:
        for i in range(2401):
            t = i * 0.005
            s = min(t / 4, 1.0)
            x = v * (4 * (s**3 - s**4 / 2) + max(0.0, t - 4))
            print(t, x, z, file=out)
    # Isolate a short constant-speed segment at small travel.
    with open("coast" + case + ".dat", "w") as out:
        for i in range(401):
            t = i * 0.005
            s = min(t, 1.0)
            x = 0.05 * v * (s**3 - s**4 / 2 + max(0.0, t - 1))
            print(t, x, z, file=out)
