# Distributed under the Boost Software License, Version 1.0.
"""Signed increments and matched slopes. No extrapolation."""
import csv
from pathlib import Path
from Reduce import write

pairs = {
    'pitch': ('coarse','base','pitch','finer'),
    'angle': ('base','angular40','angular'),
    'radial': ('base','layers40','layers','radial'),
    'step': ('base','half','quarter'),
    'radius': ('base','size8','size10','size12'),
    'mesh': ('base','mesh6','mesh8'),
    'chart': ('base','chart'),
    'pitch_12R': ('h50','h40','joint'),
    'pitch_12R_25us': ('t40','t33'),
    'step_12R': ('t40','h40','short'),
    'step_12R_fine': ('t33','joint'),
    'radius_fine': ('r8','r10','joint'),
    'mesh_fine': ('n4','joint','n8'),
    'all': ('base','joint'),
}
keys = ('et','en','contact_ms','plane_ms','plane_span_ms','load_to_plane_ms','t99_ms',
        'I_brake_Ns','front_brake_Ns','rest_brake_Ns','I_lift_Ns','front_lift_Ns','rest_lift_Ns',
        'projection_frac_K0','mixing_frac_K0','depth_mm','compression_pct')
rows = {}
with Path('report/s5-table.csv').open() as f:
    for r in csv.DictReader(f):
        if r['status']=='done' and r['ledger_pass']=='True':
            rows[r['run'].split('/')[0],r['case']] = r
changes = []
for case in 'AB':
    for series,path in pairs.items():
        for start,end in zip(path,path[1:]):
            if (start,case) not in rows or (end,case) not in rows:
                continue
            before, after = rows[start,case], rows[end,case]
            delta = dict(case=case,series=series,start=start,end=end,
                         eligible=before['eligible']==after['eligible']=='True')
            h = float(after['h_R'])-float(before['h_R'])
            for k in keys:
                if before.get(k) and after.get(k):
                    delta[k] = float(after[k])-float(before[k])
                    if series.startswith(('pitch','angle')) and k in keys[:7]:
                        delta['slope_'+k] = delta[k]/h
            changes.append(delta)
write('changes',changes)
