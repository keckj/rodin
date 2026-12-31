# Distributed under the Boost Software License, Version 1.0.
"""Check individual volume and turning steps before combining their work."""
from Reduce import np, Path
import collections
stats=collections.defaultdict(list)
for tag in ('wetsurface','wetwide','wetfine','wetextra'):
    for path in Path('runs').glob(tag+'-*'):
        if (path/'code').is_file() and (path/'code').read_text()!='0':
            print('stopped',path)
            continue
        with (path/'history.csv').open() as stream:
            keys=stream.readline().strip().split(',')
            lines=stream.readlines()
        raw=np.loadtxt(lines[:-1],delimiter=',',usecols=[keys.index(k) for k in (
            't','projection','turnLoss','mixing','turnGap','wallMin')])
        v=raw[:,1]-raw[:,2]
        stats[tag].append((min(v),path.name,min(raw[:,2]),min(raw[:,3]),max(raw[:,4]),
                           min(raw[:,5])*int(path.name.split('-')[1][0])**2))
        if min(v)<-1.e-9 or min(raw[:,2]) < -1.e-9:
            print(path.name, min(v), min(raw[:,2]))
for tag,s in stats.items():
    print(tag,len(s),min(s)[:2], min(x[2] for x in s),min(x[3] for x in s),max(x[4] for x in s),min(x[5] for x in s))
