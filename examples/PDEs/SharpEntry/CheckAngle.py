# Distributed under the Boost Software License, Version 1.0.
"""Check axisymmetric integration against analytical and published profiles."""

import csv

import numpy as np

from Angle import layer, limit
from Records import measures

assert np.allclose([limit(x) for x in (60000, 220000, 350000)], [86, 80, 77])
for n in [200, 400, 800, 1600]:
    s = np.arange(0.5, n) * (1.55 / n)
    # For q = sin(s), the integrand is sin(s)^7.
    c = np.cos(s[:-1])
    exact = 0.45 * c * (16 / 35 - c + c**3 - 3 * c**5 / 5 + c**7 / 7) / np.sin(s[:-1]) ** 8
    test = layer(s, np.sin(s))
    print("error away from pole", n, max(abs(test - exact)[s[:-1] > 0.4]))
    assert min(test) > 0
    # Tassin Leger & Ceccio, Eqs. 6.7 and 6.8 and Table 2.
    for a, b, d, ref in [(0.994, 0.218, -0.151, 80), (0.980, 0.272, -0.201, 75)]:
        q = s * (a + s * s * (b + d * s * s))
        values = layer(s, q)
        i = np.flatnonzero(values <= -0.09)[0]
        angle = np.degrees(np.interp(-0.09, values[i - 1 : i + 1][::-1], s[i - 1 : i + 1][::-1]))
        print(ref, angle)
        assert abs(angle - ref) < 4
        assert np.allclose(values, layer(s, 2 * q))
assert max(abs(test - exact)[s[:-1] > 0.4]) < 2e-6
with open("code/z3-records.csv") as data_file:
    records = list(csv.DictReader(data_file))
reduced = [r for u in range(2, 7) for r in measures(u)]
assert len(records) == len(reduced)
for x, y in zip(records, reduced):
    assert (
        x["bin"] == str(y["bin"]) and int(x["U"]) == y["U"] and abs(float(x["L"]) - y["L"]) < 1e-12
    )
print("checked records", len(reduced))
