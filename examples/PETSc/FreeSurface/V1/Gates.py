# Distributed under the Boost Software License, Version 1.0.
"""Test nominal and wide coefficients using the independent changes to the final resolution."""
from Reduce import data,save
from Sources import references

target = dict(references())["steep"]
rows = data("v1-table.csv")
tests = {}
for r in rows:
    if r["status"]!="done" or r["batch"] in ("check","smoke","holdout","refine"):
        continue
    if r["case"] not in ("steep","early"):
        continue
    run = (int(r["scheme"]),r["skin"])
    key = r["case"],float(r["h_R"]),int(r["steps"]),int(r["outer_R"])
    tests.setdefault(run,{})[key]=r

result = []
for (scheme,skin),cases in sorted(tests.items()):
    entry = dict(scheme=scheme,skin=skin)
    for case,box,settings in [("early",3,[(.025,80),(.03333,80),(.025,40)]),
                              ("steep",4,[(.05,400),(.06667,400),(.05,200)]),
                              ("steep",8,[(.05,400),(.06667,400),(.05,200)])]:
        check = [cases.get((case,h,n,box)) for h,n in settings]
        if not all(check):
            continue
        tests_at_box = ([("mean_B_N",.10584,.30,.15),("mean_L_N",1.470,.20,.10)] if box==3
                        else [("CF_mean_peak",1.05,.25,.125),("CF_late",target[-1],.25,.125)])
        passed = True
        for key,ref,level,change in tests_at_box:
            f,m,t = (float(row[key]) for row in check)
            label = key+"_"+str(box)
            entry[label] = f
            entry[label+"_dh"] = f-m
            entry[label+"_dt"] = f-t
            passed &= abs(f-ref)<=level*ref and max(abs(f-m),abs(f-t))<change*ref
        if box!=3:
            passed &= abs(float(check[0]["signed_steep"]))>0
            entry["full_mean_"+str(box)] = float(check[0]["CF_integral"])
        entry["pass_"+str(box)] = passed
    for case,n in [("early",80),("steep",100)]:
        row = cases.get((case,.04,n,4))
        if row:
            entry["levels_"+case+"_04"] = row["levels_ok"]
            if case=="steep":
                entry["late_04"] = row["CF_late"]
    result.append(entry)
    print(*(entry.get(k,"-") for k in ("scheme","skin","pass_3","pass_4","pass_8","levels_early_04","levels_steep_04","late_04")))
save("v1-gates.csv",result)
