# Distributed under the Boost Software License, Version 1.0.
"""Run one prefix, continuation or diagnostic from a saved moving boundary."""

import pickle
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from Flow import Entry, M, project

controls = {
    "base": {},
    "slow": dict(cap=0.001, cfl=0.29),
    "fine": dict(pitch=0.02),
    "step": dict(cap=0.001),
    "cut": dict(cut=1.15, drain=0.25, jet=0.33),
    "wide": dict(width=9.0),
    "start": dict(start=0.0025),
    "mid": dict(pitch=0.032),
    "coarse": dict(pitch=0.04),
    "moderate": dict(cut=1.0, drain=0.25, jet=0.33),
    "length": dict(cut=1.15),
    "late": dict(drain=0.25, jet=0.33),
    "early": dict(transition=0.20),
    "later": dict(transition=0.30),
    "last": dict(transition=0.35),
    "guard": dict(guard=True),
    "patch": dict(patch=3.0),
}


class Test(Entry):
    def compute(self, state):
        if self.t >= 1 and state.d >= self.width - self.h:
            raise ArithmeticError("tank bottom")
        rate, info = super().compute(state)
        if self.t > 1 and self.state is state:
            val = np.array([info["volume"], info["P"], info["E"]])
            defect = val - self.initial + self.out + [0.0, self.impulse - self.tank, -self.work]
            if np.any(abs(defect) >= [0.01, 0.02, 0.02]):
                raise ArithmeticError(f"balance at {self.t} {defect}")
        self.low = min(self.low, info["pmin"])
        self.err = max(self.err, info["residual"])
        if state.inner is not None:
            theta, gap = project(self.tab, state.d, True)
            self.clear = min(self.clear, float(gap.min()))
            if (not self.a.forced and theta[0] > np.pi / 2) or self.clear < -1e-4:
                raise ArithmeticError(f"contact {np.degrees(theta[0])}, clearance {self.clear}")
        info.update(stageMin=self.low, stageResidual=self.err, clearance=self.clear)
        return rate, info

    def depart(self):
        if not self.a.forced:
            return super().depart()
        if self.state.inner is not None:
            if not self.a.bound:
                return super().depart()
            # Inverse only. Restrict additional release to panels above the
            # imposed wet angle. Keep the existing slip and recontact update.
            lower = self.a.angle if self.t < 0.8 else self.a.finalAngle
            if self.a.ramp:
                lower = self.a.angle + (self.a.finalAngle - self.a.angle) * np.clip(
                    (self.t - 0.75) / 0.1, 0.0, 1.0
                )
            j = len(self.profile)
            while (
                j > 1 and self.profile[j - 1, 2] < 0 and np.degrees(self.profile[j - 1, 0]) >= lower
            ):
                j -= 1
            if j == len(self.profile):
                return False
            self.state.inner = np.vstack((self.wall[2 * j : -1 : 2], self.state.inner))
            return True
        if self.t < self.a.when - 1e-12:
            return False
        j = np.argmin(abs(np.degrees(self.profile[:, 0]) - self.a.angle))
        if j < 1 or len(self.profile) - j < 3 or self.a.angle > np.degrees(self.profile[-1, 1]):
            raise ValueError("unavailable arc")
        self.onset = self.t
        self.state.inner = self.wall[2 * j :: 2]
        return True


if __name__ == "__main__":
    u, tag, law, end, resume, *extra = sys.argv[1:]
    a = SimpleNamespace(
        speed=float(u) or 6.0,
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
        guard=False,
        debug=False,
        cylinder=True,
        release=law in ("R", "I", "B"),
        free=True,
        end=float(end),
        forced=law in ("I", "B"),
        bound=law == "B",
    )
    vars(a).update(controls[tag])
    if a.forced:
        a.when, a.angle = map(float, extra[:2])
        a.finalAngle = float(extra[2]) if len(extra) > 2 else a.angle
        a.ramp = len(extra) > 3
        if a.ramp and extra[3] == "project":
            a.guard = True
    if resume == "-":
        test = Test(a)
        test.low = test.err = test.clear = 0.0
        if u == "0":
            test.G = 0.0
            test.state.v = 1 - test.j0 / M
    else:
        with Path(resume).open("rb") as stream:
            test = pickle.load(stream)
        test.a = a
        assert test.G == (9.81 * 0.02223 / a.speed**2 if u != "0" else 0.0)
    test.run()
