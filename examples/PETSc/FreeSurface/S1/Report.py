# Distributed under the Boost Software License, Version 1.0.
"""Compact physical observables and independent review of the loaded intervals."""
import csv
import math
import os
from pathlib import Path
from statistics import median

report=Path(os.environ["STORE"])/"report"
with (report/"s1-table.csv").open() as stream:
    table=list(csv.DictReader(stream))
keys="run case status event h_R dt_us last_ms first_ms observed_span_ms saved_t99_ms bottom_return_ms last_load_ms duration_ms depth_mm max_compression min_J min_capacity last_depth_mm last_brake_N last_lift_N last_film_lift_N last_pressure_lift_N brake_Ns lift_Ns fit_et fit_en et en initial_K_J net_projection_J mixing_J numerical_loss_J min_numerical_loss_J peak_gain_J extended_steps multi_steps max_separation_R repairs reason".split()
shots=[r for r in table if r["mode"]=="soft"]
with (report/"s1-shots.csv").open("w") as stream:
    writer=csv.DictWriter(stream,fieldnames=keys,extrasaction="ignore",lineterminator="\n")
    writer.writeheader()
    writer.writerows(shots)
for row in shots:
    def data(k):
        return f'{float(row[k]):.6g}' if row.get(k) else "-"
    with (report/"s1-histories"/(row["run"]+".csv")).open() as f:
        curve=list(csv.DictReader(f))
    loaded=[i for i,r in enumerate(curve) if float(r["normal_Ns"])>0]
    gap=max([0]+[j-i-1 for i,j in zip(loaded,loaded[1:])]+[len(curve)-1-loaded[-1]])*float(row["dt_us"])/1000
    assert (row["event"]!="exit" or gap+1.e-6>=2)
    print(row["run"],row["event"],*(data(k) for k in (
        "last_ms","observed_span_ms","saved_t99_ms","bottom_return_ms",
        "depth_mm","max_compression","last_depth_mm","last_brake_N","last_lift_N","fit_et","fit_en")),
        "gap",round(gap,6),row["reason"])
    if row["event"]=="unresolved":
        assert gap<2
for batch in ("S3","S5"):
    rows=[r for r in shots if r["run"].startswith(batch)]
    if not rows:
        continue
    for key in ["cpu_fraction","steps_s","max_speed_U","max_displacement_R","net_projection_J",
                "mixing_J","constraint_J","solid_loss_J","film_residual","shape_dp"]:
        data=[float(r[key]) for r in rows if r.get(key)]
        print(batch,key,min(data),median(data),max(data))
    print(batch,"complete",sum(r["status"]=="done" for r in rows))

print("Energy in joules. Run, initial K, projection, mixing, combined, minimum combined, biggest one-step gain, projection and mixing to bottom return")
for row in shots:
    if row["run"].startswith("S5") and row["case"]!="B":
        continue
    with (report/"s1-histories"/(row["run"]+".csv")).open() as f:
        curve=list(csv.DictReader(f))
    cross=next((x for x in curve if row.get("bottom_return_ms") and float(x["time_ms"])>=float(row["bottom_return_ms"])),None)
    print(row["run"],*(round(float(row[k]),5) for k in ("initial_K_J","net_projection_J","mixing_J",
          "numerical_loss_J","min_numerical_loss_J","peak_gain_J")),
          (round(float(cross["projection_J"]),5),round(float(cross["mixing_J"]),5)) if cross else "")
