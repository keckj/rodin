# Distributed under the Boost Software License, Version 1.0.
"""Independent checks on the scale of the lip inferred from Antolik et al. v3."""

import math
from pathlib import Path
import re
import subprocess
import sys

r, a = 29.64, 44.45 / 2
h = r - math.sqrt(r**2 - a**2)
vol = math.pi * h * h * (r - h / 3)
hemisphere = 2 * math.pi * 22.23**3 / 3
print("r/R, angle degrees, rise mm and rise/R", a / r, math.degrees(math.asin(a / r)), h, h / r)
print("volumes in cm^3 and ratio", vol / 1000, hemisphere / 1000, vol / hemisphere)
print("mass ratio if common .514 kg body", (0.537 - 0.514) / (0.578 - 0.514))
pdf = Path(sys.argv[1])
raw = subprocess.check_output(["pdftocairo", "-svg", "-f", "8", "-l", "8", str(pdf), "-"]).decode()
lines = []
for line in raw.splitlines():
    pts = [(float(x), float(y)) for x, y in re.findall(r"[ML] ([0-9.]+) ([0-9.]+)", line)]
    if not pts:
        continue
    x, y = zip(*pts)
    if (
        138 < min(x) < 139
        and 245 < max(x) < 246
        and 58 < min(y) < 59
        and 150 < max(y) < 151
        and len(x) <= 5
    ):
        axes = min(x), max(x)
    if 138 < min(x) < 139 and 165 < max(x) < 185 and min(y) > 60 and max(y) < 138 and len(x) > 100:
        lines.append(max(x))
print("abscissa at 0 and 1", *axes)
assert len(lines) == 3
for end in lines:
    print("last dashed ink x and scaled time", end, (end - axes[0]) / (axes[1] - axes[0]))
