# Distributed under the Boost Software License, Version 1.0.
"""Explicit job lists. Read the checked F2 pair index for physical tests."""
import csv
from pathlib import Path
import sys

def experiments(stage,rule):
    if stage=="smooth":
        for kind in ("fixed","moving","wall"):
            for n in (8,16,32,64):
                for k in (8,16):
                    yield f"smooth,{rule},{n},{k},{kind},exact"
            yield f"smooth,{rule},16,8,{kind},uniform"
        for n in (8,16,32,64):
            yield f"smooth,{rule},{n},8,fixed,computed"
        return
    old = [Path(r["run"]).name for r in csv.DictReader(open("baseline/records.csv")) if r["stage"]==stage]
    if stage=="drag":
        for n in (100,75,60,50,40):
            for k in (80,160):
                for radius in (5,9):
                    key = f"tow-prism-{n}-{k}-{radius}-2-ls-full"
                    if key not in old:
                        yield key.replace("prism","donor").replace("-",",")
                    yield key.replace("prism",rule).replace("-",",")
        return
    assert old,stage
    for name in old:
        args = name.split("-")
        args[1] = rule
        yield ",".join(args)
    if stage in ("a","v"):
        for r in ("donor",rule):
            yield ("A" if stage=="a" else "V2")+f",{r},4,25,0.04,4,rotate,ls,full,split"

if __name__=="__main__":
    print(*experiments(*sys.argv[1:]),sep="\n")
