# Distributed under the Boost Software License, Version 1.0.
"""Make the vertical tables from accepted intervals and fixed comparisons."""
from collections import defaultdict
import csv
import math
import shutil
from Campaign import root, archive

out = root/"out"


def read(name):
    with (out/name).open() as stream:
        return list(csv.DictReader(stream))


rows = {r["run"]: r for r in read("y1-table.csv")}
refs = {r["source"]: list(r.values())[1:] for r in read("r1-reference.csv")}
changes = read("y1-changes.csv")
steps = defaultdict(list)
for r in read("y1-steps.csv"):
    steps[r["run"]].append(r)
lines = []
line = lines.append


def table(head):
    line("")
    line("|"+head+"|")
    line("|---|"+"---:|"*head.count("|"))


def fmt(x, digits=".4f"):
    return format(float(x), digits) if x else "—"


def entry(*items):
    line("|"+"|".join(map(str, items))+"|")


def tag(r):
    return f'{r["h"]} / {r["hz"]} / {r["count"]}'


def selected(*groups):
    return sorted([r for r in rows.values() if r["batch"] in groups and r["mode"] != "static"],
                  key=lambda r: (r["speed"], -float(r["h"]), -float(r["hz"]), int(r["count"]),
                                 float(r["side"])))


def coverage(r):
    if r["status"] == "complete":
        return r["steps"]
    return (r["steps"] or "0")+" "+(r["status"] if r["status"] != "failed"
                                    else " ".join(r["stop"].split()[:2]))


head = "0–.2|.2–.4|.4–.6|.6–.8|.8–1"
fields = ["L1", "L2", "L3", "L4", "L5"]
grid = [r for r in selected("first", "refine") if r["side"] == "4.5"]
free = selected("free")


def force(r, label):
    entry(label, coverage(r), *(fmt(r[k]) for k in [*fields, "mean_L", "mean_B"]))


line("# Vertical force by interval")
line("")
line("Each grid label gives horizontal pitch / vertical pitch in radii / steps per radius. "
     "L is the mean upward force divided by ½ρπR²U² over the indicated interval in Ut/R. "
     "The last two columns average over the full radius. Positive B points along −x. "
     "A dash means no complete interval or no corresponding quantity. The accepted step "
     "count precedes any stop reason. See the [protocol](y1-plan.md) for all limits.")
line("")
line("## Prescribed 6 m/s with sides and floor at 4.5 R")
table("Grid or reference|Steps|"+head+"|L|B")
for label, key in [("Rigid 6 measured", "rigid6"), ("Sphere theory", "sphere")]:
    entry(label, "—", *map(fmt, refs[key]), "—")
for r in grid:
    force(r, tag(r))
line("")
line("### Changes at fixed other inputs")
line("")
line("Each difference is the indicated grid minus its coarser neighbour. Bold values "
     "exceed the rigid 6 m/s change allowance in that interval. A partial pair can "
     "show a discrepancy but cannot establish stability.")
table("Grid|Change|"+head)
for d in changes:
    r = rows[d["run"]]
    if r not in grid or d["axis"] not in ("horizontal", "vertical", "time"):
        continue
    if not d["L1"]:
        continue
    vals = []
    for key, ref in zip(fields, refs["rigid6"]):
        s = fmt(d[key], "+.4f")
        if d[key] and abs(float(d[key])) > max(.05, .1*float(ref)):
            s = "**"+s+"**"
        vals.append(s)
    entry(tag(r), d["axis"], *vals)
line("")
line("### Side distance at fixed 4.5 R depth")
table("Grid and side|Steps|"+head+"|L|B")
for name in ("narrow", "all", "wide", "grid-0.075-0.0125-400", "wide-fine"):
    r = rows[name]
    force(r, tag(r)+", "+r["side"]+" R")
line("")
line("### Early context")
line("")
line("The visual [JMSE Fig. 7](https://www.mdpi.com/2077-1312/7/5/122#fig_body_display_jmse-07-00122-f007) "
     "readings used in R1 have about ±.03 uncertainty and concern a different numerical "
     "case at 16 m/s and R = .15 m. Y1 averages over ±.05 about the listed centres.")
table("Source|.1|.2|.3|.4")
entry("JMSE, approximate", "1.04", ".95", ".76", ".59")
for r in grid:
    if r["mean_L"]:
        entry(tag(r), *(fmt(r[f"C_{j}0"]) for j in range(1,5)))

line("")
line("## Free recoil at 4 and 6 m/s")
for speed in ("4", "6"):
    table("Grid at "+speed+" m/s|Steps|"+head+"|L|B")
    entry("Rigid "+speed+" measured", "—", *map(fmt, refs["rigid"+speed]), "—")
    for r in free:
        if r["speed"] == speed:
            force(r, tag(r))
line("")
line("The depth at Ut/R = 1 is computed with the moving body. The V1 peak uses a rolling "
     ".05-wide average and the late mean uses .5–1. Last column gives physical normal impulse "
     "on the body beyond 45° from the downward pole.")
table("Complete free grid|m/s|Depth / R|Peak|Late mean|Impulse (N s)")
entry("V1 targets", 4, "—", "1.05", ".26707", ">0")
for r in free:
    if r["mean_L"]:
        entry(tag(r), r["speed"], *(fmt(r[k], ".5f") for k in ("depth_R", "peak", "late_half", "past45_Ns")))

line("")
line("## Separate geometry checks")
line("")
line("The quarter tank imposes B = 0. Grading alone retains the half tank. The shape "
     "series also changes the quality target. A recovery keeps that change and retries "
     "an inversion. Here are the matched coarse controls and all prescribed attempts at "
     ".0125 R with a .075 R horizontal pitch. [All attempts](y1-table.csv) include "
     "the static controls, the 6 R cases and the free series.")
table("Case|Steps|"+head+"|L|B")
for r in selected("match", "geometry", "grading", "shape", "rescue"):
    if r["mode"] == "drop" or r["side"] == "6":
        continue
    if r["run"].endswith(("-all", "-narrow")) or (r["h"] == "0.075" and r["hz"] == "0.0125"):
        force(r, r["run"])

line("")
line("## Energy over accepted steps")
line("")
line("Divide full reflected work by ρr³U² in model units. These are signed sums and sums "
     "of absolute step values. Positive values are losses. The [ledger](y1-methods.md) "
     "includes gravity, explicit forces and recoil. The donor omission provides a control "
     "for numerical mixing.")
table("Complete prescribed grid|Projection|Gross projection|Mixing|Gross mixing|Transfer|Gross transfer")
for r in [rows["donor"], *grid]:
    if r["mean_L"]:
        entry("donor" if r["run"] == "donor" else tag(r),
              *(fmt(r[key+"_"+kind], ".5g") for key in ("projection", "mixing", "transfer")
                for kind in ("sum", "gross")))
line("")
line("### Joint change on the common interval")
line("")
line("Compare .10 / .025 / 200 to .075 / .0125 / 400 through the last common fifth "
     "with complete budgets. Each pair uses the same lateral grading. A shorter interval "
     "leaves the full energy refinement test open. Entries give absolute sums.")
table("Pair|End Ut/R|Projection coarse|Projection fine|Mixing coarse|Mixing fine|Transfer coarse|Transfer fine")
for prefix in ("", "graded-"):
    for role in ("grid", "drop4", "drop6"):
        name = prefix+role
        pair = [steps[name+suffix] for suffix in ("-0.1-0.025-200", "-0.075-0.0125-400")]
        fifths = min(len(pair[0])//40, len(pair[1])//80)
        if fifths:
            entry(name, fifths/5, *(f"{math.fsum(abs(float(x[k])) for x in s[:n*fifths]):.5g}"
                  for k in ("projection", "mixing", "transfer") for s,n in zip(pair,(40,80))))
line("")
line("### Kinetic gains on incomplete records")
line("")
line("These steps gain more kinetic energy than wall and gravity work supply by over "
     "1e−9. The predictor column is the signed work of explicit forces on the worst step. "
     "These entries cannot count as passes.")
table("Attempt|Steps with gain|Worst step|Gain|Predictor work")
for name, data in steps.items():
    gains = [r for r in data if float(r["full_loss"]) < -1e-9]
    if gains:
        r = min(gains, key=lambda x: float(x["full_loss"]))
        entry(name, len(gains), r["step"], f'{-float(r["full_loss"]):.6g}', fmt(r["explicit"], ".6g"))
file = out/"y1-details.md"
file.write_text("\n".join(lines)+"\n")
shutil.copyfile(file, archive/file.name)
