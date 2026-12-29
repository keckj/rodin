# Distributed under the Boost Software License, Version 1.0.
"""Notify at the end of each nominal shot group without waiting for the wider domain."""
from pathlib import Path
import sys
import time
from Summary import report,save

batch = sys.argv[1]
folder = Path("runs")/batch
jobs = [j for j in (folder/"inputs").read_text().splitlines() if j.split()[0].endswith("_4")]
ready = set()
while jobs:
    completed = []
    for job in jobs:
        name = job.split()[0]
        path = folder/(name+".status")
        if not path.exists() or "seconds=" not in path.read_text():
            continue
        completed.append(job)
        if name not in ready:
            r = report(folder,job)
            print(name,r["status"],r.get("event"),r.get("vx_m_s"),r.get("filmB_mNs"),r.get("min_total_Pa"),flush=True)
            ready.add(name)
    if len(completed)==len(jobs) or "once" in sys.argv:
        rows = [report(folder,j) for j in completed]
        if rows:
            save("v1-"+batch+".csv",rows)
            for r in rows:
                print(r["run"],*(f"{r[k]:.7g}" for k in ("B_mNs","pressureB_mNs","filmB_mNs",
                      "mixedB_mNs","filmPullB_mNs","pullB_mNs","direct_pct","min_total_Pa","numerical_pct") if k in r))
        break
    time.sleep(60)
