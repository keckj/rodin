# Distributed under the Boost Software License, Version 1.0.
"""Run the numerical extension using the same physical groups as the launch tests."""
import os
import sys
import Campaign
import Series

options = ['base', 'smooth', 'interface', 'focus', 'combined']
program = os.getenv('STEEL_TEST', 'PETSc_Next')


def reference(label,h,n):
    name, args = Series.driven(label,h,n)
    args[0] = program
    return 'N_'+name, args


def shot(i,label,f,t,tag='trial',plunge=False,width=3):
    _, args = Campaign.steel(i,f,t,width=width,reach=240)
    args[0] = program
    args += ['plunge' if plunge else 'layers',label]
    return f'N_W{i}-{tag}-{label}-{f}{t}', args


def angle(theta,label,h=.1875,dt=1.5,tag='scan',width=3):
    name = f'N_C-{tag}-{label}-{theta}'
    args = [program,57.7,theta,h,h/2,.75,240,width,dt,50000,0,0,'plunge',label]
    return name,args


def commands(batch):
    selected = sys.argv[2:] or options
    if batch=='benchmark':
        for h,n in [(.075,20),(.05,20),(.05,40)]:
            for label in selected:
                yield reference(label,h,n)
    elif batch=='trials':
        for f in (0,1):
            for i in (2,4):
                for label in selected:
                    yield shot(i,label,f,0)
    elif batch=='entry':
        for t in (1,0):
            for label in selected:
                yield shot(7,label,0,t,plunge=True)
    elif batch=='angle':
        for value in sys.argv[3:]:
            yield angle(float(value),sys.argv[2])
    elif batch=='depth':
        yield shot(7,'base',0,2,'wide',True,4.5)
        for t in (0,1,2):
            name,args = shot(7,'base',0,t,'iso',True)
            args[4] = args[3]
            yield name,args
        yield shot(7,'base',0,2,'deep',True)
    elif batch=='equal':
        for value in sys.argv[2:]:
            name,args = angle(float(value),'base',tag='iso')
            args[4] = args[3]
            yield name,args
    else:
        raise ValueError(batch)


if __name__ == '__main__':
    Campaign.commands = commands
    Campaign.main()
