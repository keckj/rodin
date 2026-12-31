# Distributed under the Boost Software License, Version 1.0.
import sys, csv, math, statistics
from pathlib import Path
for r in sorted(Path('runs').glob(sys.argv[1]+'*')):
    data=list(csv.DictReader((r/'history.csv').open()))
    if not data:
        print(r, 'empty')
        continue
    col=lambda k:[float(x[k]) for x in data]
    t=col('t')[-1]
    print(r.name, len(data), '%.5f'%t, 'L', ' '.join('%.4f'%(sum(j for j,e in zip(col('J'),col('t')) if a/5<e-1e-8<=(a+1)/5)*10/math.pi) for a in range(5) if t>a/5), 'proj/mix', ' '.join('%.6g/%.3g'%(sum(col(k)),min(col(k))) for k in ['projection','mixing']), 'err', ' '.join('%.1g'%max(map(abs,col(k))) for k in ['transpose','massError','energyError']), 'umax',max(col('umax')), 'minstep',min(col('dt')))
