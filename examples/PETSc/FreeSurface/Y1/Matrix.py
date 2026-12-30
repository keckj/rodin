# Distributed under the Boost Software License, Version 1.0.
"""Run the frozen vertical comparisons in independent, bound serial processes."""
from itertools import product

initial = .10, .05, 200
finest = .075, .0125, 400
neighbours = [(.1, .0125, 400), (.075, .025, 400), (.075, .0125, 200)]


def case(name, grid=initial, side=4.5, scheme="centralMaterial", free=None):
    h, hz, count = grid
    speed = free or 6
    step = 3500 / (speed * count)
    mode = "drop" if free else "referenceBox" if side > 4.5 else "reference"
    executable = "PETSc_Drop" if free or side > 4.5 else "PETSc_Y1"
    return name, [executable, speed, 90, h, hz, 1, 240, side, step,
                  (count - .25) * step, 0, 0, mode, scheme]


def commands(batch):
    if batch == "first":
        yield case("all")
    elif batch == "omit":
        yield case("donor", scheme="material")
        yield case("equal", (.1, .1, 200))
        yield case("narrow", side=3)
        yield case("slide", scheme="central")
    elif batch == "refine":
        for grid in product((.1, .075), (.05, .025, .0125), (200, 400)):
            if grid != initial:
                yield case("grid-%s-%s-%s" % grid, grid)
        yield case("wide", side=6)
        yield case("wide-fine", finest, side=6)
    elif batch == "free":
        for speed in [4, 6]:
            for grid in [initial, finest, *neighbours]:
                yield case(f"drop{speed}-" + "%s-%s-%s" % grid, grid, free=speed)
    else:
        raise ValueError(batch)


if __name__ == "__main__":
    import Campaign
    Campaign.commands = commands
    Campaign.main()
