# Distributed under the Boost Software License, Version 1.0.
"""Check every independent measured interval at the additional resolutions."""
from Reduce import data,save
from Sources import references

ref = dict(references())["drop6"]
group = [r for r in data("v1-table.csv") if r["batch"]=="refine6"]
assert len(group)==8
def at(h,n):
    return next(r for r in group if float(r["h_R"])==h and int(r["steps"])==n and r["outer_R"]=="4")

rows = []
for r in group:
    assert r["status"]=="done"
    print(r["run"],r["levels_ok"],r["mean_lateral"],r["CF_integral"],r["C5"])
    for i,k in enumerate(["C1","C2","C3","C4","C5","CF_integral"]):
        value = float(r[k])
        a = ref[i]
        tol = max(.08,.2*a) if i<5 else .15*a
        item = dict(run=r["run"],interval=k,target=a,computed=value,
                    error=value-a,allowance=tol,inside=abs(value-a)<=tol)
        if i<5 and r == at(.03333,400):
            dh,dt = value-float(at(.04,400)[k]),value-float(at(.03333,200)[k])
            limit = max(.05,.1*a)
            item.update(mesh_delta=dh,time_delta=dt,change_limit=limit,
                        changes_ok=max(abs(dh),abs(dt))<=limit)
        if not item["inside"] or "changes_ok" in item:
            print(item)
        rows.append(item)
save("v1-transfer.csv",rows)
