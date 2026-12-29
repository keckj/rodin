# Distributed under the Boost Software License, Version 1.0.
"""Compact tables for the matched tests, computed only on archived observations."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
import shutil
import numpy as np
from Campaign import archive


def read(key):
    with open(f"out/r1-{key}.csv") as stream:
        return list(csv.DictReader(stream))


runs = {r["run"]:r for r in read("table")}
bins, angles, edges = (defaultdict(list) for _ in range(3))
for r in read("bins"):
    bins[r["run"]].append(r)
for r in read("pressure"):
    if r["depth_lo"]=="0.8":
        angles[r["run"],r["part"]].append(float(r["Cp"]))
for r in read("separation"):
    if r["depth_lo"]=="0.8":
        edges[r["run"],r["kind"]].append(r)
for key in bins:
    if runs[key]["event"]=="prescribed":
        assert len(bins[key])==5
lines = []


def section(label, text, cols):
    lines.extend(["", "## "+label, "", text, "", "|"+cols+"|",
                  "|---|"+"---:|"*cols.count("|")])


def put(*items):
    def fmt(x):
        if x is None or x=="":
            return "—"
        if isinstance(x,str):
            return x
        return f"{x:.4f}"
    lines.append("|"+"|".join(map(fmt,items))+"|")


def get(rows, key):
    return [float(r[key]) for r in rows]


def name(case, angle):
    return case.replace("ANGLE",str(angle))


def value(case,angle,key,late=False):
    keyrun = name(case,angle)
    if runs.get(keyrun,{}).get("event")=="prescribed":
        return float(bins[keyrun][-1][key] if late else runs[keyrun][key])


def selected(cases):
    for case in cases:
        yield case, case.replace("-ANGLE-"," / ")


lines += ["# Entry force and separation tables", "",
          "All forces are divided by ½ρV²πR². B points upstream and L upwards. "
          "Each run label gives the test, treatment, horizontal pitch in radii and steps per vertical radius. "
          "The thin tests halve only the vertical pitch. Other tests have equal pitches. "
          "A dash indicates missing coverage. The detailed table retains early stops."]
groups = list(dict.fromkeys(k.replace("-90-","-ANGLE-").replace("-60-","-ANGLE-")
                            for k,r in runs.items() if r["mode"]=="reference" and r["event"]!="excluded"))
complete = []
for k in groups:
    p,method,_,h,n = k.split("-")
    if p=="screen":
        continue
    if method in ("base","central") or (h=="0.1" and n=="200"):
        complete.append(k)

section("Coarse checks","At .15 R and 100 steps. Compare central and smooth to midpoint. "
        "Compare centralMaterial and centralBound to central. All means extend to one radius. "
        "Late means cover .8–1 R. Each column uses the full force scale.",
        "Treatment|Vertical mean|Vertical late|60° B mean|60° L mean|60° B late|60° L late")
for screen in (True,False):
    if not screen:
        section("Crossed tests","The base and central rows show the individual refinements. "
                "Other variants show the .10 R, 200 step test. See r1-checks.csv for individual errors.",
                "Test|Vertical mean|Vertical late|60° B mean|60° L mean|60° B late|60° L late")
    for case,label in selected(groups if screen else complete):
        if screen and not case.endswith("-0.15-100"):
            continue
        put(label.split(" / ")[0] if screen else label,value(case,90,"mean_L"),
            value(case,90,"L",True),value(case,60,"mean_B"),value(case,60,"mean_L"),
            value(case,60,"B",True),value(case,60,"L",True))

section("Drag and lift along and across the oblique path",
        "60° below horizontal. Each pair is drag / lift. The last column is the radius mean.",
        "Test|0–.2|.2–.4|.4–.6|.6–.8|.8–1|Mean")
def pair(d,l):
    return f"{d:.3f} / {l:.3f}"
ref = {r["source"]:np.array([float(v) for v in list(r.values())[1:]]) for r in read("reference")}
for p in ("oblique","half"):
    b,l = ref[p+"_B"],ref[p+"_L"]
    put("Miloh "+p,*map(pair,.5*b+np.sqrt(.75)*l,.5*l-np.sqrt(.75)*b))
for case,label in selected(complete):
    k = name(case,60)
    if runs.get(k,{}).get("event")!="prescribed":
        continue
    put(label,*map(pair,get(bins[k],"drag"),get(bins[k],"lift")),
        pair(float(runs[k]["mean_drag"]),float(runs[k]["mean_lift"])))

section("Work in the final vertical interval",
        "Positive signs denote losses. Divide work by dynamic force times distance travelled. "
        "Total loss includes contact, pressure, velocity projection and net transfer. "
        "Mixing is part of transfer. Remainder equals drag less total loss.",
        "Test|Drag|Contact|Pressure|Projection|Mixing|Transfer|Total loss|Remainder")
for case,label in selected(complete+["screen-midpoint-ANGLE-0.15-100"]):
    k = name(case,90)
    if len(bins[k])==5:
        r = bins[k][-1]
        put(label,*(float(r[key]) for key in ("drag","contact_loss","pressure_loss","projection_loss",
                                               "mixing_loss","total_loss","afterTransfer_loss","remainder")))

section("Opening and pressure sign at .8–1 R",
        "At .10 R and 200 steps, separate compressive and tensile cuts by the sign of normal impulse. "
        "The last column counts only the tensile contribution to L from polar angles of 60° or more.",
        "Test|Angle|Push B|Pull B|Push L|Pull L|Total L|Pull L past 60°")
for case,label in selected(complete):
    if not case.endswith("-0.1-200") or case.split("-")[1] not in (
            "base","central","bound","sealed","centralBound") or not case.startswith(("paired","steep")):
        continue
    for angle in (90,60):
        k = name(case,angle)
        if len(bins[k])==5:
            r = bins[k][-1]
            put(label,str(angle),*(float(r[key]) for key in ("push_B","pull_B","push_L","pull_L",
                                                              "L","pull_L_past60")))

section("Angular pressure at .8–1 R",
        "Mean normal pressure divided by ½ρV² on 10° bands from the downward pole. "
        "All means include dry area. The front has positive x normal. See r1-pressure.csv for every bin.",
        "Run|Half|0–10|10–20|20–30|30–40|40–50|50–60|60–70|70–80|80–90")
for (k,part),values in angles.items():
    if k.startswith(("steep-base-","steep-central-","refine-base-","refine-central-")):
        put(k,part,*values[:9])
section("Outer edge at .8–1 R",
        "Median polar angle in degrees within each azimuth sector, conditional on a witness. "
        "Minimum coverage is the smallest fraction of occupied steps across the six sectors. "
        "A geometric witness is close to the sphere. A loaded witness carries positive normal impulse.",
        "Run|Edge|0–30|30–60|60–90|90–120|120–150|150–180|Min coverage")
for (k,kind),rows in edges.items():
    if k.startswith(("steep-base-","steep-central-","refine-base-","refine-central-")):
        put(k,kind,*(float(r["median"]) if r["coverage"]!="0.0" else None for r in rows),
            min(get(rows,"coverage")))
file = Path("out/r1-details.md")
file.write_text("\n".join(lines)+"\n")
shutil.copyfile(file,archive/file.name)
print("Coverage",len(runs),Counter(r["event"] for r in runs.values()))
print("Missing placement", [k for k,r in runs.items() if not r["samples"]])
print("Terminal failures", [k for k,r in runs.items() if r["status"] not in ("0","active")])
print("Taper proximity", [k for k,r in runs.items() if r["taper_within_radius"]=="True"])
print("Warnings",[(k,r["quality_warnings"]) for k,r in runs.items()
                  if k.startswith("W") and r["quality_warnings"] not in ("","0")])
