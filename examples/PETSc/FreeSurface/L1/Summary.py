# Distributed under the Boost Software License, Version 1.0.
"""Freeze the final scheme and compare its independent changes at a common crossing."""
import csv
import os
from pathlib import Path
import math
import shutil


def load(name):
    with open("l1-"+name+".csv") as stream:
        return list(csv.DictReader(stream))


def write(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    path=Path(f"l1-{name}.csv")
    with path.open("w") as stream:
        output=csv.DictWriter(stream,fieldnames=fields,lineterminator="\n")
        output.writeheader()
        output.writerows(rows)
    shutil.copy2(path,os.environ["STORE"])


def num(row,key):
    return float(row[key])


rows=[r for r in load("comparison") if r["binary"]=="P13"]
rows.sort(key=lambda r:(r["case"],num(r,"outer_R"),-num(r,"h_R"),-num(r,"dt_U_R")))
write("frozen",rows)
zones=load("sectors")
differences=[]
attribution=[]
for case in sorted({r["case"] for r in rows}):
    values=[r for r in rows if r["case"]==case]
    print(case,"outcomes",[(r["h_R"],r["dt_U_R"],r["event"]) for r in values])
    for quantity in ("vx_m_s","speed","angle","time_ms","depth_R"):
        x=[num(r,quantity) for r in values if r["event"]=="exit"]
        if x:
            print(quantity,*(round(q,6) for q in (min(x),max(x),max(x)-min(x))))
    for a in values:
        for b in values:
            diff=[x for x in ("h_R","dt_U_R","outer_R") if a[x]!=b[x]]
            if len(diff)!=1:
                continue
            key,=diff
            if (num(a,key)<num(b,key))!=(key=="outer_R"):
                continue
            d=dict(case=case,change=key,first=a["run"],second=b["run"],first_event=a["event"],second_event=b["event"])
            if a["event"]==b["event"]=="exit":
                for j in ("speed","angle","time_ms","vx_m_s","vz_m_s","depth_R","B_mNs","L_mNs","mean_full_mm2","mean_film_mm2"):
                    d["delta_"+j]=num(b,j)-num(a,j)
                if a["allowance"]:
                    d["half_speed_limit"]=.5*num(a,"allowance")
                    d["half_angle_limit"]=.15
                    d["inside_half_limits"]=abs(d["delta_speed"])<=d["half_speed_limit"] and abs(d["delta_angle"])<=.15
            differences.append(d)
        if a["event"]!="exit" or not a["E1_time_ms"]:
            continue
        t1=num(a,"E1_time_ms")
        t2=num(a,"time_ms")
        z=[r for r in zones if r["batch"]==a["batch"] and r["run"]==a["run"]]
        for sector in ["total"]+[r["sector"] for r in z]:
            r=a if sector=="total" else next(v for v in z if v["sector"]==sector)
            for k in ("B","L"):
                i1=num(r,"E1_"+k+"_mNs")
                i2=num(r,k+"_mNs")
                f1=i1/t1
                f2=i2/t2
                time_term=.5*(f1+f2)*(t2-t1)
                force_term=.5*(t1+t2)*(f2-f1)
                assert math.isclose(i2-i1,time_term+force_term,abs_tol=1.e-10)
                attribution.append(dict(case=case,run=a["run"],sector=sector,component=k,E1_mNs=i1,L1_mNs=i2,
                    E1_mean_N=f1,L1_mean_N=f2,difference_mNs=i2-i1,duration_term_mNs=time_term,force_term_mNs=force_term))
        for k in ("B","L"):
            for prefix in ("","E1_"):
                field=prefix+k+"_mNs"
                assert math.isclose(sum(num(r,field) for r in z),num(a,field),abs_tol=1.e-7), (a["run"],field)
write("refinement",differences)
write("attribution",attribution)

