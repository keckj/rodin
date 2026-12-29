# Distributed under the Boost Software License, Version 1.0.
"""Independent serial solves, using the existing physical-core allocation."""
import math
import os
import sys
import Campaign

program = os.environ.get("R1_BINARY", "PETSc_Window")


def shallow(binary, h, count, label="base", mode="driven"):
    return [binary, math.hypot(30, 10), math.degrees(math.atan2(10, 30)),
            h, h, .30, 240, 2.25, 10.5/count, 10.5, 0, 0, mode, label]


def w7(h, dt, end, binary=program):
    return [binary, 56.78, 10.23, h, h, .75, 240, 3, dt, end, 0, 0, "through", "arc"]


def commands(batch):
    if batch == "control":
        for h in (.075, .05):
            yield f"R-{h}", shallow(program, h, 40)
        # Compare an unaffected translating history through multiple shifts.
        for binary in ("PETSc_E2", program):
            yield "short-"+binary, w7(.25, .75, 150, binary)
        yield "prefix", w7(.25, .75, 1835.25)
    elif batch == "bits":
        for binary in ("PETSc_Old", "PETSc_Fresh"):
            for h in (.075, .05):
                yield f"bits-{h}-{binary}", shallow(binary, h, 40)
            yield "bits-short-"+binary, w7(.25, .75, 150, binary)
            yield "bits-prefix-"+binary, w7(.25, .75, 1835.25, binary)
    elif batch == "rescue":
        for dt in (1.5, .75):
            yield f"W7-rescue-{dt}", w7(.1875, dt, 2200)
    elif batch == "window":
        for h in (.25, .1875):
            for dt in (1.5, .75):
                yield f"W7-{h}-{dt}", w7(h, dt, 2200)
    elif batch in ("steep", "wide", "screen", "refine", "thin", "paired"):
        for label in sys.argv[2:] or ["base"]:
            for angle in (90, 60):
                grid = [(.15, 100), (.15, 200), (.10, 100), (.10, 200)]
                if batch == "wide":
                    grid = [(.10, 200)]
                if batch == "screen":
                    grid = [(.15, 100)]
                if batch == "refine":
                    grid = [(.10, 400), (.075, 200), (.075, 400)]
                for h, steps in grid:
                    duration = 3500/(6*math.sin(math.radians(angle)))
                    dt = duration/steps
                    yield f"{batch}-{label}-{angle}-{h}-{steps}", [
                        program, 6, angle, h, h/2 if batch=="thin" else h, 1, 240,
                        4.5 if batch=="wide" else 3,
                        dt, (steps-.25)*dt, 0, 0, "reference", label]
    elif batch == "shallow":
        for label in sys.argv[2:] or ["base"]:
            for h, n in ((.05, 160), (.0375, 80), (.0375, 160)):
                yield f"shallow-{label}-{h}-{n}", shallow(program, h, n, label, "drivenDeep")
    elif batch == "frozen":
        for label in sys.argv[2:] or ["base"]:
            for i in range(1, 5):
                _, args = Campaign.steel(i, half=1, width=3, reach=240)
                args[0], args[4] = program, args[3]
                yield f"W{i}-{label}", args + ["plunge", label]
    else:
        raise ValueError(batch)


Campaign.commands = commands
Campaign.main()
