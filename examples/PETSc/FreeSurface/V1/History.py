# Distributed under the Boost Software License, Version 1.0.
"""Index L1's evidence by original batch and input, preserving malformed records."""
from collections import Counter
import csv
from Reduce import data,save

rows = data("prior.csv")
keys = ("batch","binary","run","case","scheme","skin","h_R","dr_R","outer_R","dt_U_R",
        "status","event","steps","vx_m_s","max_umax","max_dE","mean_B_N","mean_L_N",
        "CF_mean_peak","CF_late","CF_integral","signed_steep")
save("v1-history.csv",[{k:r.get(k,"") for k in keys} for r in rows])
print(len(rows),"rows",Counter(r["scheme"] for r in rows))
for batch in dict.fromkeys(r["batch"] for r in rows):
    group = [r for r in rows if r["batch"]==batch]
    print(batch,group[0]["binary"],len(group),sum(r["status"]!="done" for r in group),
          sorted(set(r["scheme"] for r in group)))
for s in range(36):
    group = [r for r in rows if r["scheme"]==str(s) and r["case"]=="steep" and r["skin"]=="slip" and r["status"]=="done"]
    if group:
        last = group[-1]
        print(s,last["batch"],last["run"],last["CF_late"],last["CF_mean_peak"])
