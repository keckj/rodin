# Distributed under the Boost Software License, Version 1.0.
"""Integrate supported windows of the body accelerometer records."""

import csv
from pathlib import Path
import numpy as np


def save(name, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with Path("out", "z4-" + name + ".csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Record:
    def __init__(self, path):
        self.name = path.stem
        self.u = int(self.name[1])
        self.cap = "2964" in self.name
        self.r = 0.02964 if self.cap else 0.02223
        self.rigid = "rigid" in self.name
        self.printed = "012" in self.name
        self.m = 0.537 if self.cap else 0.578 if self.rigid else 0.592
        self.typical = self.m if self.rigid else 0.616 if self.printed else 0.713
        self.scale = 9.81 / (500 * np.pi * (self.r * self.u) ** 2)
        self.sec, self.g, self.sd = np.loadtxt(path, delimiter=",", skiprows=1).T
        self.x = self.sec * self.u / self.r
        assert self.x[0] == 0 and min(np.diff(self.x)) > 0 and min(self.sd) >= 0
        self.sample = self.u / self.r * 5e-5

    def mean(self, a, b, y=None):
        if a < 0 or b > self.x[-1]:
            return None
        x = self.x
        y = self.g if y is None else y
        t = np.r_[a, x[(x > a) & (x < b)], b]
        return np.trapezoid(np.interp(t, x, y), t) / (b - a)

    def rows(self):
        for i in range(1, int(5 * self.x[-1]) + 1):
            a, b = (i - 1) / 5, i / 5
            v = self.mean(a, b)
            # Independent integral of piecewise-linear basis functions.
            x = self.x
            h = np.diff(x)
            left, right = [np.clip((z - x[:-1]) / h, 0, 1) for z in (a, b)]
            w = h * (right - left) / (b - a)
            w1 = w * (left + right) / 2
            weights = np.r_[w - w1, 0] + np.r_[0, w1]
            assert abs(sum(weights) - 1) < 1e-11 and abs(v - weights @ self.g) < 1e-11
            sd = self.sd @ weights
            y = self.g * self.scale * self.typical
            q = np.linspace(1 / 1.025, 1 / 0.975, 101)
            sweep = [p * p * self.mean(a * p, b * p, y) for p in q] if b * q[-1] <= x[-1] else []
            yield dict(
                record=self.name,
                U=self.u,
                bin=i,
                start=a,
                end=b,
                support=x[-1],
                n=len(x),
                mLead=self.m,
                mNom=self.typical,
                meanG=v,
                lead=v * self.scale * self.m,
                L=v * self.scale * self.typical,
                sdUpper=sd * self.scale * self.typical,
                firstG=self.g[0],
                earlier=self.mean(a - self.sample, b - self.sample, y),
                later=self.mean(a + self.sample, b + self.sample, y),
                speedMin=min(sweep, default=None),
                speedMax=max(sweep, default=None),
            )


if __name__ == "__main__":
    rows = []
    for path in sorted(Path(".").glob("V*.csv")):
        record = Record(path)
        data = list(record.rows())
        rows.extend(data)
        print(path.stem, round(record.x[-1], 4), *[round(r["lead"], 3) for r in data])
    save("records", rows)
