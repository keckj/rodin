# Distributed under the Boost Software License, Version 1.0.
"""Compare the two archived campaigns before and after the launcher change."""
import csv
from pathlib import Path

base = Path("runs")
checked = 0
for old,new in zip(["verify","wet","sharp","front"],["controls","water","fitted","moving"]):
    for case in sorted((base/new).iterdir()):
        old_case = base/old/case.name
        a, = csv.DictReader(open(old_case/"values.csv"))
        b, = csv.DictReader(open(case/"values.csv"))
        for r in (a,b):
            r.pop("steps_s",None)
        assert a==b,(case.name,[(k,v,b.get(k)) for k,v in a.items() if b.get(k)!=v])
        for path in case.glob("*.csv"):
            if path.name!="values.csv":
                assert path.read_bytes()==(old_case/path.name).read_bytes(),path
        checked+=1
print(checked,"cases identical excluding wall rate")
assert checked==239
