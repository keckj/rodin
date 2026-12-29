# Distributed under the Boost Software License, Version 1.0.
"""Apply the predeclared tests to complete prescribed trajectories only."""
import csv
from pathlib import Path
import shutil
import numpy as np
from Campaign import archive


def read(key):
    with open(f"out/r1-{key}.csv") as stream:
        return list(csv.DictReader(stream))


reference = {r["source"]: np.array([float(v) for v in list(r.values())[1:]])
             for r in read("reference")}
runs = {r["run"]: r for r in read("table")}
bins = read("bins")


def values(name, component):
    if runs.get(name, {}).get("event") != "prescribed":
        return None
    curve = [float(b[component]) for b in bins if b["run"] == name]
    assert len(curve) == 5
    return np.array(curve+[np.mean(curve)])


checks = []
for name, row in runs.items():
    if row["mode"] != "reference" or row["event"]=="excluded":
        continue
    batch, label, angle, pitch, steps = name.split("-")
    tests = [("sphere","L"), ("rigid6","L")] if angle=="90" else [
        ("oblique_B","B"), ("oblique_L","L"), ("half_B","B"), ("half_L","L")]
    for source, component in tests:
        b = component == "B"
        target = reference[source]
        actual = values(name, component)
        limits = np.maximum(.04 if b else .08, (.30 if b else .20)*abs(target))
        limits[-1] = (.25 if b else .15)*abs(target[-1])
        refine = np.maximum(.025 if b else .05, (.15 if b else .10)*abs(target))
        mesh = time = None
        if batch in ("steep","thin","paired") and pitch=="0.1" and steps=="200":
            mesh = values(f"{batch}-{label}-{angle}-0.15-200", component)
            time = values(f"{batch}-{label}-{angle}-0.1-100", component)
        if batch=="refine" and pitch=="0.075" and steps=="400":
            mesh = values(f"{batch}-{label}-{angle}-0.1-400", component)
            time = values(f"{batch}-{label}-{angle}-0.075-200", component)
        for i in range(6):
            check = dict(run=name, reference=source, component=component,
                         bin=i+1 if i<5 else "mean", reference_C=target[i],
                         limit=limits[i], refinement_limit=refine[i] if i<5 else "")
            checks.append(check)
            if actual is None:
                continue
            err = actual[i]-target[i]
            check.update(computed_C=actual[i], error=err, inside=abs(err)<=limits[i])
            if i<5:
                for key, old in [("mesh",mesh),("time",time)]:
                    if old is not None:
                        diff = actual[i]-old[i]
                        check[key+"_change"] = diff
                        check[key+"_inside"] = abs(diff)<=refine[i]
        if actual is None:
            continue
        row[source+"_inside"] = bool(np.all(abs(actual-target)<=limits))
        if mesh is None or time is None:
            continue
        row[source+"_refined"] = all(np.all(abs(actual[:-1]-old[:-1])<=refine[:-1])
                                      for old in (mesh,time))
        print(name, source, "signed differences", np.round(actual-target,4),
              "component", row[source+"_inside"], "refinement", row[source+"_refined"])
    if all(src+"_refined" in row for src,_ in tests):
        row["force_pass"] = all(row[src+"_inside"] and row[src+"_refined"] for src,_ in tests[:2])
        if angle=="90":
            row["force_pass"] &= abs(float(row["mean_B"]))<=.03
        print(name, "pass", row["force_pass"])
for name, row in runs.items():
    if not name.startswith("shallow-") or row["event"] != "prescribed":
        continue
    f = np.array([float(row[k]) for k in ("mean_B_N", "mean_L_N")])
    target = np.array([.10584,1.470])
    error = f/target-1
    row.update(error_B=error[0], error_L=error[1])
    if not name.endswith("-0.0375-160"):
        continue
    ok = np.all(abs(error)<=np.array([.3,.2]))
    for key, suffix in (("mesh","0.05-160"), ("time","0.0375-80")):
        old = runs.get(name.rsplit("-",2)[0]+"-"+suffix, {})
        if old.get("event") != "prescribed":
            ok = False
            break
        delta = (f-np.array([float(old[k]) for k in ("mean_B_N","mean_L_N")]))/target
        row[key+"_B"], row[key+"_L"] = delta
        ok &= np.all(abs(delta)<=np.array([.15,.10]))
    row["shallow_pass"] = ok
    print(name, "shallow", f, error, "pass", ok)
for name, records in [("checks",checks),("table", list(runs.values()))]:
    if not records:
        continue
    file = Path("out")/f"r1-{name}.csv"
    with file.open("w") as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(k for r in records for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    shutil.copyfile(file, archive/file.name)
