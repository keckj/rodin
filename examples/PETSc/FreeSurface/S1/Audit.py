# Distributed under the Boost Software License, Version 1.0.
"""Audit placement, reductions, load histories and all frozen shot scores."""
from pathlib import Path
import csv
import math
import os
import statistics
import sys
import itertools

report = Path(os.environ["STORE"])/"report"

def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

table = read(report/"s1-table.csv")
runs = {r["run"]:r for r in table}
assert len(runs)==len(table)
mode = sys.argv[1]
if mode=="final":
    assert len(table)==len(list(Path("runs").glob("*/*/result")))
    assert all((d/"result").exists() for d in Path("runs").glob("*/*") if d.is_dir())

def values(rows,key):
    return [float(r[key]) for r in rows if r.get(key)]

placed = [r for r in table if r.get("samples")]
print("Attempts",len(table),"completed",sum(r["status"]=="done" for r in table))
print("Sampling missed",[r["run"] for r in table if not r.get("samples")])
print("Domains",sorted(set(r["domain"] for r in placed)))
print("Samples",sum(values(placed,"samples")),"CPU mismatches",sum(values(placed,"cpu_miss")),
      "local",sum(values(placed,"local")),"remote",sum(values(placed,"remote")))
assert sum(values(placed,"cpu_miss"))==0
for key in ["cpu_fraction","steps_s"]:
    series = values(placed,key)
    print(key,"min median max",min(series),statistics.median(series),max(series))

def audit(group,label):
    print(label,len(group),"accepted histories")
    for key in ["max_dm","max_dx","max_dz","max_dE","max_over","max_speed_U",
                "translation_dp","translation_de","shape_dp","shape_de","combined_de",
                "fsi_peak","fsi_residual","film_residual","bisections"]:
        data = values(group,key)
        if data:
            print("maximum",key,max(data))
    for key in ["min_J","min_capacity"]:
        print("minimum",key,min(values(group,key)))
    for row in group:
        assert row["ledger"]=="pass",row["run"]
        assert row["scheme"]=="35"
        if row.get("combined_de"):
            assert float(row["combined_de"])<1.e-6
        if row["mode"] not in ("soft","balance"):
            continue
        a = read(report/"s1-histories"/(row["run"]+".csv"))
        assert len(a)==int(row["steps"])
        dt = float(row["dt_us"])*1.e-6
        time = brake = lift = diff = 0
        for step in a:
            t = float(step["time_ms"])*.001
            assert 0<t-time<dt+1.e-10
            b,l = float(step["brake_N"]),float(step["lift_N"])
            brake += b*(t-time)
            lift += l*(t-time)
            if b or l:
                assert abs(float(step["angle_from_up_deg"])-math.degrees(math.atan2(b,l)))<1.e-10
            time = t
        assert math.hypot(brake-float(row["brake_Ns"]),lift-float(row["lift_Ns"]))<1.e-10
        assert math.isclose(max(values(a,"depth_mm")),float(row["depth_mm"]),rel_tol=1.e-14,abs_tol=1.e-13)
        assert max(values(a,"compression"))==float(row["max_compression"])
    print("Integrated forces and checked angles and extrema.")

checks=[r for r in table if r["run"].split("_")[0] in ("B3","V3","R1","R2","R3")]
assert all(r["status"]=="done" for r in checks)
audit(checks,"Entry controls")
assert float(runs["G1_gcl"]["uniform_error"])<1.e-10
assert float(runs["C2_still"]["max_speed_U"])<1.e-9
assert float(runs["C2_still"]["max_dm"])<1.e-10
assert float(runs["D4_tangent"]["stress_error"])<1.e-7
for degree,k in enumerate(["dipole","quadrupole"],1):
    assert abs(float(runs["C2_added0.05"][k])*(degree+1)-1)<.1
for key in ["early",".08"]:
    left=read(Path(f"runs/R1/{key}-M1/trace.csv"))
    right=read(Path(f"runs/R3/{key}-M3/trace.csv"))
    assert len(left)==len(right)
    for x,y in zip(left,right):
        assert all(x[k]==y[k] for k in x)
print("Same stiff records through all M1 fields at .08 and early.")
old=read(Path("runs/T2/balance/trace.csv"))
new=read(Path("runs/B3/balance/trace.csv"))
assert len(old)==len(new)
for x,y in zip(old,new):
    assert all(x[k]==y[k] for k in x if k!="shapeDE")
    assert abs(float(x["shapeDE"])-float(y["shapeDE"])-float(y["constraintWork"]))<1.e-12
print("T2 and B3 coincide except for independently recorded multiplier work.")

if mode!="preview":
    assert len(checks)==15
    for name in ("R2_.04-M1","R2_.04-Original"):
        assert runs[name]["event"]=="exit"
if mode!="final":
    sys.exit(0)

cases = [r for r in table if r["mode"]=="soft" and r["run"].startswith("S3_")]
assert len(cases)==12
assert {(r["case"],float(r["h_R"]),round(float(r["dt_us"]))) for r in cases}==set(
       itertools.product(("V2","A","B"),(.1,.125),(25,50)))
print("Completed shots",sum(r["status"]=="done" for r in cases))
audit([r for r in cases if r["steps"]!="0"],"Soft shots including prefixes")
bands={"V2":[("fit_et",.475,.439,.517),("fit_en",.573,.533,.650)],
       "A":[("et",.825,.785,.865),("en",.700,.660,.740)],
       "B":[("duration_ms",15,13,17)]}
scores=[]
for tag,tests in bands.items():
    group=[r for r in cases if r["case"]==tag]
    for k,target,lo,hi in tests:
        data=values(group,k)
        print(tag,k,len(data),"available",sorted(data),sum(lo<=v<=hi for v in data),"inside")
        for r in group:
            number = r.get(k)
            scores.append(dict(run=r["run"],observable=k,target=target,lower=lo,upper=hi,
                computed=number,difference=float(number)-target if number else "",
                verdict=("inside" if lo<=float(number)<=hi else "outside") if number else "unresolved"))
with (report/"s1-comparison.csv").open("w") as stream:
    writer=csv.DictWriter(stream,lineterminator="\n",fieldnames=list(scores[0]))
    writer.writeheader()
    writer.writerows(scores)
continued = [r for r in table if r["mode"]=="soft" and r["run"].startswith("S5_")]
if continued:
    assert len(continued)==12
    audit(continued,"Numerical continuation")
    print("Completed continuations",sum(r["status"]=="done" for r in continued))
    for row in continued:
        label = row["run"][3:]
        original = read(Path("runs/S3")/label/"trace.csv")
        replay = read(Path("runs/S5")/label/"trace.csv")
        assert len(replay)>=len(original)
        differences = [(j,k) for j,(x,y) in enumerate(zip(original,replay))
                       for k in x if x[k]!=y[k]]
        print(label,"prefix",len(original),"different fields",len(differences),
              "extended steps",row["extended_steps"],"multiple",row["multi_steps"],
              "max gap R",row["max_separation_R"])
        assert not differences,differences[:3]
repair = [r for r in table if r["mode"]=="soft" and r["run"].startswith("S6_")]
if repair:
    assert len(repair)==2
    audit(repair,"Capacity repair")
    for row in repair:
        label=row["run"][3:]
        original=read(Path("runs/S5")/label/"trace.csv")
        replay=read(Path("runs/S6")/label/"trace.csv")
        assert len(replay)>=len(original)
        differences=[(j,k) for j,(x,y) in enumerate(zip(original,replay))
                     for k in x if x[k]!=y[k]]
        print(label,"S5 prefix",len(original),"different fields",len(differences),
              "repairs",row["repairs"],"last_ms",row["last_ms"])
        assert not differences,differences[:3]
# Verify the fit from the SI samples, independently of the raw trace reduction.
for row in table:
    if row["mode"]!="soft" or row["status"]!="done":
        continue
    samples=read(report/"s1-histories"/(row["run"]+".csv"))
    wet=[i for i,x in enumerate(samples) if float(x["normal_Ns"])>0]
    if row["event"]=="unresolved":
        assert wet==list(range(wet[0],len(samples)))
    if row["case"]!="V2":
        continue
    u=float(row["U"])
    angle=math.radians(float(row["angle_deg"]))
    down=u*math.sin(angle)
    contact=(math.sqrt(down**2+2*9.81*.002)-down)/9.81
    offsets=[i*.0005 for i in range(-12,13)]
    def slope(key):
        moment=0
        j=1
        for offset in offsets:
            t=contact+.022+offset
            while float(samples[j]["time_ms"])<1000*t:
                j+=1
            left,right=samples[j-1:j+1]
            a,b=float(left["time_ms"]),float(right["time_ms"])
            position=((b-1000*t)*float(left[key])+(1000*t-a)*float(right[key]))/(b-a)
            moment+=offset*position
        return moment/sum(x*x for x in offsets)
    for k,value in [("fit_et",slope("centre_x_m")/(u*math.cos(angle))),
                    ("fit_en",slope("centre_z_m")/down)]:
        assert abs(float(row[k])-value)<1.e-10
        print(row["run"],k,"independent SI fit",value)
print("Audit complete")
