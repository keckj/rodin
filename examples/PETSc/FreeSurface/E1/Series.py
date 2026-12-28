# Distributed under the Boost Software License, Version 1.0.
"""Dispatch the predeclared cases through D1's bound, sampled serial slots."""
import math
import sys
import Campaign

variants = ('base', 'sharp', 'tangent', 'midpoint', 'central', 'recover',
            'height', 'pressure', 'relax', 'tight', 'sweep', 'deep', 'thin')
grid_changes = ('deep', 'thin', 'isotropic')


def driven(label, h, steps, width=2.25):
    speed = math.hypot(30, 10)
    angle = math.degrees(math.atan2(10, 30))
    hz = h / {'thin':4, 'isotropic':1}.get(label,2)
    depth = .6 if label == 'deep' else .3
    name = f"R-{label}-{h}-{steps}-b{width}"
    key = 'base' if label in grid_changes else label
    return name, ["PETSc_Lyu", speed, angle, h, hz, depth, 240, width,
                  10.5 / steps, 10.5, 0, 0, "driven", key]


def shot(label, i, fine=0, half=0):
    name, args = Campaign.steel(i, fine, half, width=3, reach=240)
    if label == 'deep':
        args[5] *= 2
    if label == 'thin':
        args[4] /= 2
    if label == 'isotropic':
        args[4] = args[3]
    key = 'base' if label in grid_changes else label
    return f"W{i}-{label}-{fine}{half}", args + ["layers", key]


def commands(batch):
    if batch == "reference":
        for h in (.075, .05):
            for steps in (10, 20):
                yield driven('base', h, steps)
    elif batch == "controls":
        for label in sys.argv[2:] or variants:
            for i in (2, 4):
                yield shot(label, i)
            yield driven(label, .075, 20)
    elif batch == "opening":
        for label in ('stock', 'sealed', 'bound', 'outlet', 'repair', 'capillary', 'inviscid'):
            for name,args in [shot(label, 2), shot(label, 4), driven(label, .075, 20)]:
                args[0] = "PETSc_Opening"
                if label == "stock":
                    args[-1] = "base"
                yield name, args
    elif batch == "follow":
        # Compare tangential quality repair separately at smaller step
        # and finer pitch. D1 has both controls. Retry thin W4 at half step.
        for i in (2, 4):
            for f, t in [(0, 1), (1, 0)]:
                name, args = shot("repair", i, f, t)
                args[0] = "PETSc_Opening"
                yield name, args
        name, args = driven("repair", .05, 20)
        args[0] = "PETSc_Opening"
        yield name, args
        yield shot('thin', 4, 0, 1)
    elif batch in ("replay", "cross"):
        tag, path = ('P', 'path') if batch == "replay" else ('T', 'cross')
        for i in (2, 4):
            for label in ('base', 'repair'):
                _, args = shot(label, i)
                args[0] = 'PETSc_Path'
                args[-2] = 'replay'
                args.append(Campaign.root / f'{path}{i}.txt')
                yield f'{tag}{i}-{label}-00', args
    elif batch == "isotropic":
        for i in (2,4):
            yield shot(batch, i)
        for h, n in [(.075,20),(.05,20),(.05,40)]:
            yield driven(batch,h,n)
    elif batch == "confirm":
        for i in (2,4):
            for f,t in [(0,1),(1,0),(1,1)]:
                yield shot('isotropic',i,f,t)
        for n in (20,40):
            yield driven('isotropic',.0375,n)
    elif batch == "repeat":
        for label in sys.argv[2:]:
            yield driven(label, .05, 20)
            for i in (2, 4):
                for f, t in [(0, 1), (1, 0), (1, 1)]:
                    yield shot(label, i, f, t)
    elif batch == "resolution":
        for label in sys.argv[2:] or ['base']:
            for h, n in [(.05, 20), (.05, 40), (.0375, 20), (.0375, 40)]:
                yield driven(label, h, n)
    else:
        raise ValueError(batch)


if __name__ == '__main__':
    Campaign.commands = commands
    Campaign.main()
