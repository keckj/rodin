# Distributed under the Boost Software License, Version 1.0.
"""Display selected fields, optionally for runs matching a regular expression."""
import csv
import re
import sys

file,pattern,*cols=sys.argv[1:]
with open("l1-"+file+".csv") as stream:
    for row in csv.DictReader(stream):
        if not re.search(pattern,row.get("batch","")+"/"+row.get("run","")+"/"+row.get("status","")):
            continue
        def display(val):
            try:
                return f"{float(val):.6g}"
            except ValueError:
                return val or "-"
        print(*(display(row[k]) for k in cols))

