# Distributed under the Boost Software License, Version 1.0.
"""Independent comparison with De Backer et al. (2010), Fig. 9, p. 126."""

from pathlib import Path
import numpy as np
from Reduce import write, history

# Visual readings of the solid grey Battistin and Iafrati curve.
# The displayed graph corners align with x=139..1340, y=1242..90 in the crop.
# Read against the five major grid lines, omitting the ambiguous origin.
data = [(0.1, 1.045), (0.2, 0.955), (0.3, 0.770), (0.4, 0.585)]
table = []
for stage, tag in [
    ("radiusA", "0.025"),
    ("radiusA", "0.032"),
    ("radiusA", "0.04"),
    ("radiusD", "fine"),
    ("radiusD", "slow"),
    ("radiusB", "wide"),
    ("radiusB", "cut"),
    ("radiusC", "start"),
    ("radiusF", "0.025"),
    ("radiusG", "0.025"),
    ("radiusH", "0.025"),
]:
    base = "extra" if stage == "radiusD" else "prefix"
    identifier = f"{stage}-60-{tag}-sphere"
    a = history(Path("runs", base, f"{base}-60-{tag}", "history.csv"))
    b = history(Path("runs", stage, identifier, "history.csv"))
    t, y, J = (np.r_[a[k][:-1], b[k]] for k in ("t", "L", "J"))
    for time, reading in data:
        value = np.interp(time, t, y)
        avg = (
            2
            * np.diff(np.interp([time - 0.005, time + 0.005], t, J))[0]
            / (np.pi * 0.01)
        )
        table.append(
            dict(
                id=identifier,
                depth=time,
                figure=reading,
                readingAllowance=0.015,
                wall=value,
                difference=value - reading,
                meanOver01=avg,
            )
        )
write("z2-published.csv", table)
for time, reading in data:
    values = np.array([r["wall"] for r in table if r["depth"] == time])
    print(time, reading, values[0], min(values), max(values))
