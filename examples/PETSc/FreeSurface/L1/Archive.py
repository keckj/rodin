# Distributed under the Boost Software License, Version 1.0.
"""Check the staged report, archived raw runs, and the known worker PIDs."""
import csv
import os
from pathlib import Path
import re
import shutil
import socket
import sys

store=Path(os.environ["STORE"])
host=socket.gethostname().split(".")[0]
n=0
for folder in Path("runs").iterdir():
    node=(folder/"node").read_text() if (folder/"node").exists() else "kraken-c1"
    if node!=host:
        continue
    for pid in {s.split()[1] for s in (folder/"placement").read_text().splitlines()}:
        proc=Path("/proc")/pid
        if proc.exists() and proc.stat().st_uid==os.getuid():
            assert (proc/"cwd").resolve()!=folder.resolve(), (folder,pid)
        n+=1
print(host,n,"monitored teams no longer running")
if len(sys.argv)==1:
    sys.exit(0)
report=Path(sys.argv[1])
for f in report.glob("l1-*.md"):
    for path in re.findall(r"\]\((l1-[^)]+)\)",f.read_text()):
        assert (report/path).is_file(),(f,path)
for path in (*report.glob("l1-*.csv"),*report.glob("l1-*.svg")):
    assert path.read_bytes()==(store/path.name).read_bytes(),path
for file in ("e1-frozen.csv","e1-accuracy-zones.csv","placement.py"):
    shutil.copy2(file,store)
for batch in (store/"runs").iterdir():
    assert (store/(batch/"program").read_text().strip()).is_file(),batch
    assert (Path("runs")/batch.name).is_dir()
with open("l1-table.csv") as f:
    rows=list(csv.DictReader(f))
assert len(rows)==len({(r["batch"],r["run"]) for r in rows})
assert {r["batch"] for r in rows}=={p.name for p in (store/"runs").iterdir()}
frozen=[r for r in rows if r["use"]=="diagnostic_pressure_gain"]
print("reported",len(rows),"failed",sum(r["status"]!="done" for r in rows),
      "frozen",len(frozen),"returns",sum(r["event"]=="exit" for r in frozen))
for name in ("max_dm","max_dx","max_dz","max_dE","closure_Ns","sector_error_Ns"):
    print(name,max(float(r[name]) for r in frozen))
shutil.copytree(report,store/"report",dirs_exist_ok=True)
for path in report.iterdir():
    if path.is_file():
        assert path.read_bytes()==(store/"report"/path.name).read_bytes()
print("Verified",store/"report")
