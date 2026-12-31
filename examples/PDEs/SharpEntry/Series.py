# Distributed under the Boost Software License, Version 1.0.
"""Run one prefix, continuation or diagnostic from a saved moving boundary."""
import os
import pickle
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from Flow import Entry, M, project

controls = {
    "base": {}, "slow": dict(cap=.001, cfl=.29), "fine": dict(pitch=.02),
    "step": dict(cap=.001), "cut": dict(cut=1.15, drain=.25, jet=.33),
    "wide": dict(width=9.), "start": dict(start=.0025),
    "mid": dict(pitch=.032), "coarse": dict(pitch=.04),
    "late": dict(drain=.25, jet=.33), "early": dict(transition=.20),
    "later": dict(transition=.30), "last": dict(transition=.35),
    "guard": dict(guard=True), "patch": dict(patch=3.),
}


class Test(Entry):
    def compute(self, state):
        if self.t >= 1 and state.d >= self.width - self.h:
            raise ArithmeticError("tank bottom")
        rate, info = super().compute(state)
        if self.t > 1 and self.state is state:
            val = np.array([info["volume"],info["P"],info["E"]])
            defect = val-self.initial+self.out+[0.,self.impulse-self.tank,-self.work]
            if np.any(abs(defect) >= [.01,.02,.02]):
                raise ArithmeticError(f"balance at {self.t} {defect}")
        self.low = min(self.low, info["pmin"])
        self.err = max(self.err, info["residual"])
        if state.inner is not None:
            theta, gap = project(self.tab, state.d, True)
            self.clear = min(self.clear, float(gap.min()))
            if theta[0] > np.pi/2 or self.clear < -1e-4:
                raise ArithmeticError("contact outside hemisphere or intrusion")
        info.update(stageMin=self.low, stageResidual=self.err, clearance=self.clear)
        return rate, info

    def depart(self):
        if self.state.inner is not None or not self.a.forced:
            return super().depart()
        if self.t < self.a.when - 1e-12:
            return False
        j = np.argmin(abs(np.degrees(self.profile[:,0])-self.a.angle))
        if j < 1 or len(self.profile)-j < 3 or self.a.angle > np.degrees(self.profile[-1,1]):
            raise ValueError("unavailable arc")
        self.onset = self.t
        self.state.inner = self.wall[2*j::2]
        return True


if __name__ == "__main__":
    u, tag, law, end, resume, *extra = sys.argv[1:]
    a = SimpleNamespace(speed=float(u) or 6., pitch=.025, start=.005, width=6.,
        cut=.85, cap=.002, cfl=.58, filter=.55, transition=.25, drain=.2, jet=.30,
        patch=2., limit=100000, guard=False, debug=False, cylinder=True,
        release=law in ("R","I"), free=True, end=float(end), forced=law=="I")
    vars(a).update(controls[tag])
    if a.forced:
        a.when, a.angle = map(float, extra)
    if resume == "-":
        test = Test(a)
        test.low = test.err = test.clear = 0.
        if u == "0":
            test.G = 0.
            test.state.v = 1 - test.j0/M
    else:
        with Path(resume).open("rb") as stream:
            test = pickle.load(stream)
        test.a = a
        assert test.G == (9.81*.02223/a.speed**2 if u != "0" else 0.)
    test.run()
