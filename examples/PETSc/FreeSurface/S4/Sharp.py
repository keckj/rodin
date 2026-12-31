# Distributed under the Boost Software License, Version 1.0.
"""Run the archived Z2 moving boundary problem in the gravity-free limit."""
from types import SimpleNamespace
import sys
import Flow


class Cavity(Flow.Entry):
    radius = .0035

    def depart(self):
        return self.t >= .2 and super().depart()


pitch, width, cap, cfl, jet, end = map(float, sys.argv[1:])
a = SimpleNamespace(speed=57., free=False, cylinder=False, start=.005, release=True,
                    pitch=pitch, width=width, cap=cap, cfl=cfl, end=end, jet=jet,
                    cut=.85, filter=.55, transition=.25, drain=.20, patch=2.,
                    debug=False, limit=100000)
run = Cavity(a)
run.G = 0.
run.run()
