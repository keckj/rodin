# Distributed under the Boost Software License, Version 1.0.
"""Cross-check archived outputs, including every incomplete record."""
import ast
import csv
import os
from pathlib import Path
import re
import shutil

store=Path(os.environ["STORE"])
available=ast.literal_eval(os.getenv("CHECK_AFFINITY","[]"))


def read(name):
    with open("l1-"+name+".csv") as stream:
        return list(csv.DictReader(stream))


table=read("table")
by_key={(r["batch"],r["run"]):r for r in table}
assert len(by_key)==len(table)
shots=[r for r in table if r["case"].startswith("W")]
assert len(read("comparison"))==len(shots)
assert len(read("sectors"))==5*sum(int(r["steps"])>0 for r in shots)
for row in read("steep"):
    if row["start_tU_R"]=="0.5":
        r=by_key[row["batch"],row["run"]]
        assert abs(float(row["computed_mean_CF"])-float(r["CF_late"]))<1.e-9
for r in table:
    if r["status"]=="done":
        assert int(r["steps"])>0
        if r["case"]=="early":
            assert abs(float(r["time_ms"])-.0105)<1.e-10
for f in Path(".").glob("l1-*.csv"):
    assert f.read_bytes()==(store/f).read_bytes()
print(len(table),"total,",len(shots),"shots,",len(read("steep"))//7,"vertical")
with open("l1-placement.csv","w") as stream:
    out=csv.writer(stream,lineterminator="\n")
    out.writerow(["batch","host","domain","samples","earliest_sample_s","last_sample_s","CPUs","peak_cpu_equiv",
                  "peak_anon_pages","peak_remote_pages","max_mean_csv_bytes_s","finished_steps_per_wall_s"])
    for folder in sorted(Path("runs").iterdir()):
        batch=folder.name
        host=(folder/"node").read_text() if (folder/"node").exists() else "kraken-c1"
        allocated=ast.literal_eval((folder/"slots").read_text()) if (folder/"slots").exists() else available
        jobs=(folder/"inputs").read_text().splitlines()
        assert len(jobs)==sum(r["batch"]==batch for r in table)
        for group in folder.glob("group-*"):
            node=group.name.split("-")[-1]
            steps=sum(int(by_key[batch,l.split()[0]]["steps"]) for l in group.read_text().splitlines())
            samples=[]
            last=0
            for line in (folder/"placement").read_text().splitlines():
                t,pid,n,rest=line.split(" ",3)
                if n!=node:
                    continue
                last=float(t)
                cores=ast.literal_eval(rest.split(" Counter")[0])
                pages=dict(re.findall(r"'N([0-9]+)': ([0-9]+)",rest))
                if not pages:
                    continue
                local=int(pages.get(n,0))
                total=sum(map(int,pages.values()))
                cpu,rate=map(float,rest.split()[-2:])
                samples.append((float(t),cores,cpu,total,total-local,rate))
            if samples:
                observed=sorted({c for s in samples for c in s[1]})
                if allocated:
                    assert set(observed)<={cpu for domain,cpu in allocated if str(domain)==node}
                out.writerow([batch,host,node,len(samples),samples[0][0],samples[-1][0]," ".join(map(str,observed)),
                              *(max(s[j] for s in samples) for j in range(2,6)),steps/last])
            else:
                print("no live page sample",batch)
                out.writerow([batch,host,node,0])
shutil.copy2("l1-placement.csv",store)
sampled=[r for r in read("placement") if int(r["samples"])]
print("sampled",len(sampled),"worst remote",max(int(r["peak_remote_pages"]) for r in sampled))

