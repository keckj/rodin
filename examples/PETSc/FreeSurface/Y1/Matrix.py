# Distributed under the Boost Software License, Version 1.0.
"""Run the frozen vertical comparisons in independent, bound serial processes."""
from itertools import product

initial = .10, .05, 200
finest = .075, .0125, 400
neighbours = [(.1, .0125, 400), (.075, .025, 400), (.075, .0125, 200)]


def case(name, grid=initial, side=4.5, scheme="centralMaterial", free=None, sector=False):
    h, hz, count = grid
    speed = free or 6
    step = 3500 / (speed * count)
    mode = "drop" if free else "referenceBox" if side > 4.5 else "reference"
    executable = "PETSc_Drop" if free or side > 4.5 else "PETSc_Y1"
    if sector:
        executable = "PETSc_Sector"
        mode = "sectorDrop" if free else "sector"
    if scheme in ("still", "stillShape", "gradedTank", "gradedShape", "referenceShape"):
        executable = "PETSc_Shape"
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
    elif batch == "match":
        yield case("quarter-all", sector=True)
        yield case("quarter-narrow", side=3, sector=True)
    elif batch == "geometry":
        for side, grid in ((4.5, (.1, .0125, 200)), (6, finest), (4.5, finest)):
            for label in ("still", "stillShape"):
                yield case(f"{label}-{side}-{grid[0]}", grid, side=side, scheme=label)
        yield case("graded-all", scheme="gradedTank")
        yield case("graded-narrow", side=3, scheme="gradedTank")
    elif batch == "grading":
        for series in ("refine", "free"):
            for name, args in commands(series):
                count = round(3500 / (args[1]*args[8]))
                if args[4] == .05 or (args[3], args[4], count) == (.1, .025, 400):
                    continue
                args[0], args[-1] = "PETSc_Shape", "gradedTank"
                yield "graded-" + name, args
    elif batch == "rescue":
        from Campaign import archive
        for series in ("shape", "recoil"):
            for name, args in commands(series):
                path = archive/"runs"/name
                if (path/"code").exists() and "Inverted water element" in (path/"log").read_text():
                    args[0], args[-1] = "PETSc_Rescue", "gradedRescue"
                    yield name.replace("shape-", "rescue-"), args
    elif batch in ("shape", "recoil"):
        for name, args in commands("refine" if batch == "shape" else "free"):
            args[0], args[-1] = "PETSc_Shape", "gradedShape"
            yield "shape-" + name, args
        if batch == "shape":
            yield case("shape-all", scheme="gradedShape")
            yield case("shape-narrow", side=3, scheme="gradedShape")
    elif batch in ("refine", "quarter-refine"):
        sector = batch.startswith("quarter")
        prefix = "quarter-" if sector else ""
        for grid in product((.1, .075), (.05, .025, .0125), (200, 400)):
            if grid != initial:
                yield case(prefix + "grid-%s-%s-%s" % grid, grid, sector=sector)
        yield case(prefix + "wide", side=6, sector=sector)
        yield case(prefix + "wide-fine", finest, side=6, sector=sector)
    elif batch in ("free", "quarter-free"):
        sector = batch.startswith("quarter")
        prefix = "quarter-" if sector else ""
        for speed in [4, 6]:
            for grid in [initial, finest, *neighbours, (.1, .025, 200)]:
                yield case(prefix + f"drop{speed}-" + "%s-%s-%s" % grid, grid,
                           free=speed, sector=sector)
    else:
        raise ValueError(batch)


if __name__ == "__main__":
    import Campaign

    def pending(batch):
        for name, args in commands(batch):
            # A second recovery group may become eligible while the first
            # is running. Leave its existing attempts with their manager.
            if batch == "rescue" and (Campaign.root/"runs"/name).exists():
                continue
            yield name, args

    Campaign.commands = pending
    Campaign.main()
