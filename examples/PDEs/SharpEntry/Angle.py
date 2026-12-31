# Distributed under the Boost Software License, Version 1.0.
"""Test the two predeclared predictions without importing any force record."""

import sys
from types import SimpleNamespace

import numpy as np

from Flow import project
from Series import Test, controls


def limit(reynolds):
    if not 60000 <= reynolds <= 350000:
        raise ValueError(reynolds)
    return np.interp(np.log(reynolds), np.log([60000, 220000, 350000]), [86, 80, 77])


def layer(s, q):
    """Instantaneous Thwaites parameter, up to loss of forward flow."""
    stop = next(iter(np.flatnonzero(q <= 0)), len(s))
    s, q = np.r_[0.0, s[:stop]], np.r_[0.0, q[:stop]]
    if len(s) < 3:
        return np.empty(0)
    r2 = np.sin(np.minimum(s, np.pi / 2)) ** 2
    integrand = r2 * q**5
    integral = np.cumsum(0.5 * np.diff(s) * (integrand[1:] + integrand[:-1]))
    return 0.45 * np.gradient(q, s)[1:-1] * integral[:-1] / (r2[1:-1] * q[1:-1] ** 6)


class Prediction(Test):
    def __init__(self, a):
        super().__init__(a)
        self.low = self.err = self.clear = 0.0
        self.limit = limit(2 * self.radius * a.speed / 1e-6) + a.offset if a.rule == "M" else None
        self.parameter = self.first = self.startCut = self.ratio = None
        self.count = 0

    def compute(self, state):
        rate, info = super().compute(state)
        if state is self.state:
            # Hit the two Z3 restart boundaries without writing duplicate states.
            for target in (0.2, 1.0):
                if self.t < target - 1e-12:
                    info["dt"] = min(info["dt"], target - self.t)
            if state.inner is None and self.a.rule == "T":
                s = self.profile[:, :2].mean(axis=1)
                values = layer(s, self.profile[:, 3])
                self.parameter = min(values, default=None)
                crossing = np.flatnonzero(values <= -0.09)
                self.limit = np.degrees(s[crossing[0]]) if len(crossing) else None
            if (
                state.inner is None
                and self.limit is not None
                and info["angle"] >= self.limit
                and self.first is None
            ):
                self.first = self.t
            info.update(
                limit=self.limit,
                first=self.first,
                minLambda=self.parameter,
                startCut=self.startCut,
                patchRatio=self.ratio,
                patchPanels=self.count,
            )
        return rate, info

    def contact(self, x, side):
        if self.a.contacts and self.count and not hasattr(self, "sampled"):
            self.sampled = True
            arc, gap = project(x.inner, x.d, side)
            np.savetxt(
                "opening.csv",
                np.column_stack((arc, gap)),
                delimiter=",",
                header="arc,gap",
                comments="",
            )
        if self.a.contacts:
            original = x.inner.copy()
            try:
                return super().contact(x, side)
            except ArithmeticError:
                arc, gap = project(original, x.d, side)
                np.savetxt(
                    "collision.csv",
                    np.column_stack((arc, gap)),
                    delimiter=",",
                    header="arc,gap",
                    comments="",
                )
                raise
        return super().contact(x, side)

    def depart(self):
        if self.state.inner is not None:
            return super().depart()
        if self.limit is None:
            return False
        j = np.searchsorted(np.degrees(self.profile[:, 0]), self.limit)
        if self.a.trace:
            strip = self.profile[j:-1, 2]
            # Save the pressure test before any opening. Keep stdout identical.
            with open("test.csv", "a") as out:
                print(
                    self.t,
                    self.limit,
                    len(strip),
                    max(strip, default=np.nan),
                    min(strip, default=np.nan),
                    np.count_nonzero(strip >= 0),
                    np.degrees(self.profile[-1, 1]),
                    self.parameter,
                    sep=",",
                    file=out,
                )
        if j < 1 or len(self.profile) - 1 - j < 3 or np.max(self.profile[j:-1, 2]) >= 0:
            return False
        gap = project(self.state.f[0], self.state.d, self.cyl)[1]
        ratio = (self.profile[-2, 1] - self.profile[j, 0]) / gap
        if ratio < self.a.patch:
            return False
        self.onset = self.t
        self.startCut = np.degrees(self.profile[-1, 1])
        self.ratio, self.count = ratio, len(self.profile) - 1 - j
        self.a.angle = self.a.finalAngle = self.limit
        np.savetxt(
            "onset.csv", self.profile, delimiter=",", header="left,right,pressure,slip", comments=""
        )
        self.state.inner = self.wall[2 * j :: 2]
        return True


if __name__ == "__main__":
    speed, tag, rule, offset, *extra = sys.argv[1:]
    # Last complete fifth of the supplied time support, independent of force.
    ends = {2: 1.2, 3: 1.6, 4: 2.2, 5: 2.0, 6: 1.8}
    a = SimpleNamespace(
        speed=int(speed),
        pitch=0.025,
        start=0.005,
        width=6.0,
        cut=0.85,
        cap=0.002,
        cfl=0.58,
        filter=0.55,
        transition=0.25,
        drain=0.2,
        jet=0.30,
        patch=2.0,
        limit=100000,
        guard=True,
        debug=False,
        cylinder=True,
        release=True,
        free=True,
        forced=True,
        bound=True,
        ramp=False,
        rule=rule,
        offset=float(offset),
        trace=bool(extra),
        contacts=tag in ("intermediate", "diagnose", "trace", "short"),
        end=ends[int(speed)],
    )
    if tag in ("trace", "short"):
        a.pitch = 0.016
        if tag == "short":
            a.cap = 0.001
    elif tag in ("intermediate", "diagnose"):
        a.pitch = 0.018 if tag == "intermediate" else 0.016
    elif tag in ("bath", "bathFine"):
        a.width = 0.5 / Prediction.radius
        a.tankDepth = 1 / Prediction.radius
        a.pitch = 0.020 if tag == "bath" else 0.016
    elif tag == "tank":
        vars(a).update(controls["fine"], **controls["wide"])
    else:
        vars(a).update({"pitch": 0.016} if tag == "finer" else controls[tag])
    Prediction(a).run()
