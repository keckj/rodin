# Distributed under the Boost Software License, Version 1.0.
"""Run the archived Z2 moving boundary problem in the gravity-free limit."""

from types import SimpleNamespace
import os
import sys
import Flow


class Cavity(Flow.Entry):
    radius = 0.0035

    def freejet(self, x, rate):
        if "LATE" in os.environ and self.t >= 1:
            self.a.jet = jet
        super().freejet(x, rate)

    def depart(self):
        return self.t >= 0.2 and super().depart()


pitch, width, cap, cfl, jet, end = map(float, sys.argv[1:])
a = SimpleNamespace(
    speed=57.0,
    free=False,
    cylinder=False,
    start=0.005,
    release=True,
    pitch=pitch,
    width=width,
    cap=cap,
    cfl=cfl,
    end=end,
    jet=jet,
    cut=0.85,
    filter=0.55,
    transition=0.25,
    drain=0.20,
    patch=2.0,
    debug=False,
    limit=100000,
)
if "LATE" in os.environ:
    a.jet = 0.30
    original_grid = Flow.grid

    def grid(length, first, growth, cap):
        if run.state.inner is not None and cap == 2 * width * pitch and first < pitch / 2:
            growth *= float(os.environ["LATE"])
        return original_grid(length, first, growth, cap)


run = Cavity(a)
if "LATE" in os.environ:
    Flow.grid = grid
run.G = 0.0
run.run()
