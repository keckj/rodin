# Distributed under the Boost Software License, Version 1.0.
"""Free axial entry of a spherical cap. The sharp lip fixes the wet radius."""

import pickle
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.interpolate import CubicSpline
from Flow import Entry, project, curve, arc
from Series import controls

radius = 0.02964
rim = 0.04445 / (2 * radius)
edge = np.arcsin(rim)


controls.update(
    tank=dict(width=0.5 / radius, tankDepth=1 / radius),
    tankFine=dict(width=0.5 / radius, tankDepth=1 / radius, pitch=0.014),
    tankFiner=dict(width=0.5 / radius, tankDepth=1 / radius, pitch=0.012),
    ultraTwelve=dict(width=12.0, pitch=0.014),
    finer=dict(pitch=0.016),
    ultra=dict(pitch=0.014),
    ultraWide=dict(pitch=0.014, width=9.0),
    fineMod=dict(pitch=0.016, cut=1.0, drain=0.25, jet=0.33),
    fineTransition=dict(pitch=0.016, transition=0.20, seed=0.15),
    fineWide=dict(pitch=0.016, width=9.0),
    fineStep=dict(pitch=0.016, cap=0.001),
    fineStart=dict(pitch=0.016, start=0.0025),
    fineCut=dict(pitch=0.016, cut=1.15, drain=0.25, jet=0.33),
    fineJet=dict(pitch=0.016, jet=0.27),
    fineLength=dict(pitch=0.016, cut=1.0),
    fineJetSmall=dict(pitch=0.016, jet=0.31),
    fineLate=dict(pitch=0.016, drain=0.25, jet=0.33),
    fineSeed=dict(pitch=0.016, seed=0.15),
    fineEarly=dict(pitch=0.016, transition=0.20),
    fineInside=dict(pitch=0.016, interior=True, seed=0.15),
    fineSlowSeed=dict(pitch=0.016, cap=0.001, cfl=0.29, seed=0.15),
    fineSlow=dict(pitch=0.016, cap=0.001, cfl=0.29),
    fineAlt=dict(pitch=0.018),
    earlySeed=dict(transition=0.20, seed=0.15),
    insideSeed=dict(interior=True, seed=0.15),
    seed=dict(seed=0.3),
    interior=dict(interior=True),
    cubic=dict(cubic=True),
    fineCubic=dict(pitch=0.016, cubic=True),
    first=dict(seed=0.0),
    firstCoarse=dict(seed=0.0, pitch=0.04),
    slope=dict(wall=False),
    wallCoarse=dict(pitch=0.04, wall=True),
    short=dict(seed=0.15),
    long=dict(seed=0.6),
    wall=dict(wall=True),
)


for key in ("tank", "tankFine", "tankFiner", "ultraTwelve"):
    controls[key + "Seed"] = dict(controls[key], seed=0.15)


class Cap(Entry):
    radius = radius
    mass = 0.537 / (1000 * radius**3)

    def __init__(self, a):
        super().__init__(a)
        self.low = self.err = self.clear = 0.0
        self.hit = self.trigger = None
        self.before = 0.0

    def depart(self):
        if self.state.inner is not None:
            return False
        angle = self.profile[-1, 1]
        if angle < edge:
            if self.trigger is None and super().depart():
                self.trigger = self.t
                self.state.inner = None
            self.before = self.t
            return False
        if self.hit is None:
            self.hit = self.t
            self.bracket = self.before
        # Resolve the newborn strip on the smooth continuation before freeing it.
        if angle - edge < self.a.seed * self.h:
            return False
        x = self.state
        theta = np.linspace(edge, angle, max(4, 1 + round((angle - edge) / self.h / 0.3)))
        phi = CubicSpline(project(self.wall, x.d, True)[0], self.wall[:, 2])(theta)
        x.inner = np.column_stack((curve(theta, x.d, True), phi))
        self.onset = self.t
        self.strip = angle - edge
        return True

    def contact(self, x, side):
        x.inner[0, :2] = curve(edge, x.d, True)

    def endpoint(self, a, V, q, da):
        # The edge moves with the body. Convect phi at that speed.
        if self.a.interior:
            # Extrapolate from the two panels behind the terminal one.
            s, t = self.panelCenters[-3:-1]
            p, v = self.slip[-3:-1]
            q = v + (edge - t) * (v - p) / (t - s)
        if getattr(self.a, "cubic", False):
            # One-sided cubic interpolant of wall potential on the last four nodes.
            wall = self.wall[-4:]
            phi = CubicSpline(project(wall, 1 - np.cos(edge) - a[0, 1], True)[0], wall[:, 2])
            q = phi(edge, 1) + V * np.sin(edge)
        if not self.a.wall:
            q = CubicSpline(arc(a), a[:, 2] + V * a[:, 1])(0, 1)
        da[0] = (0, -V, (V * V - q * q) / 2 - self.G * a[0, 1])

    def compute(self, state):
        if state.d >= getattr(self.a, "tankDepth", self.width) - self.h:
            raise ArithmeticError("tank bottom")
        rate, info = super().compute(state)
        if self.step and self.state is state:
            val = np.array([info["volume"], info["P"], info["E"]])
            defect = val - self.initial + self.out + [0.0, self.impulse - self.tank, -self.work]
            if np.any(abs(defect) >= [0.01, 0.02, 0.02]):
                raise ArithmeticError(f"balance at {self.t} {defect}")
        self.low = min(self.low, info["pmin"])
        self.err = max(self.err, info["residual"])
        if state.inner is not None:
            if abs(info["angle"] - np.degrees(edge)) > 1e-8:
                raise ArithmeticError("moving pin")
            z = self.tab[:, 1] + state.d - 1
            r = self.tab[:, 0]
            gap = np.where(z >= -np.cos(edge), r - rim, np.hypot(r, z) - 1)
            self.clear = min(self.clear, float(gap.min()))
            if self.clear < -1e-4:
                raise ArithmeticError(f"intrusion {self.clear}")
        info.update(
            lastPanel=self.lastPanel,
            strip=getattr(self, "strip", 0),
            bracket=getattr(self, "bracket", 0),
            stageMin=self.low,
            stageResidual=self.err,
            clearance=self.clear,
            trigger=self.trigger or 0,
            hit=self.hit or 0,
        )
        return rate, info


if __name__ == "__main__":
    u, tag, law, end, resume = sys.argv[1:]
    a = SimpleNamespace(
        speed=float(u),
        seed=0.0,
        wall=True,
        interior=False,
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
        release=True,
        free=True,
        end=float(end),
    )
    vars(a).update(controls[tag])
    if resume == "-":
        test = Cap(a)
    else:
        with Path(resume).open("rb") as stream:
            test = pickle.load(stream)
        test.a = a
        assert test.G == 9.81 * radius / a.speed**2
    test.run()
