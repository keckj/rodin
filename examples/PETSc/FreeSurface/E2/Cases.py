"""Reproduce the short window failure and check diagnostic neutrality."""
import math
import sys
import Campaign


def commands(batch):
    for program in ("PETSc_Baseline", "PETSc_Window"):
        yield "W7-" + program, [program, 56.78, 10.23, .25, .25, .75,
                                240, 3, .75, 2200, 0, 0, "through", "arc"]
        for pitch in (.075, .05):
            yield f"R-{pitch}-{program}", [program, math.hypot(30, 10),
                math.degrees(math.atan2(10, 30)), pitch, pitch, .3,
                240, 2.25, 10.5 / 40, 10.5, 0, 0, "driven", "base"]


Campaign.commands = commands
sys.argv = [sys.argv[0], "window"]
Campaign.main()
