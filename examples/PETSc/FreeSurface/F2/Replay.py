# Distributed under the Boost Software License, Version 1.0.
"""Run an archived batch in separate scratch, preserving every worker source."""
from pathlib import Path
import os,sys,shutil,subprocess
from collections import deque
import time
sys.path.insert(0,os.environ["Q1"])
from placement import slots,bind

root = Path(os.environ["Q1"])
archive = Path(os.environ["STORE"])
name = sys.argv[1]
assert name.isalnum() and root!=archive and (archive/"MANIFEST.sha256").exists()
pending = deque(sorted((archive/"runs"/name).iterdir()))
out = root/"runs"/name
out.mkdir()
assert pending and len(pending)<=len(slots())
live = {}
for path,(node,cpu) in zip(pending,slots()):
    target = out/path.name
    target.mkdir()
    for source in path.glob("*.py"):
        shutil.copyfile(source,target/source.name)
    (target/"slot").write_text(f"{node} {cpu}\n")
    with (target/"log").open("w") as log:
        proc = subprocess.Popen(bind(node,cpu)+["python3","-u","Entry.py",*path.name.split("-")],
                                cwd=target,stdout=log,stderr=subprocess.STDOUT,
                                preexec_fn=lambda: os.sched_setaffinity(0,{cpu}))
    (target/"pid").write_text(str(proc.pid)+"\n")
    live[proc] = target,path
while live:
    time.sleep(.5)
    for worker,(target,path) in list(live.items()):
        if worker.poll() is None:
            continue
        del live[worker]
        (target/"result").write_text(str(worker.returncode)+"\n")
        print(target.name,worker.returncode,flush=True)
        for file in ("history.csv","partial.csv"):
            if (path/file).exists():
                print(file,"identical" if (path/file).read_bytes()==(target/file).read_bytes() else "changed")
