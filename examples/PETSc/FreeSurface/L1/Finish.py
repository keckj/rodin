# Distributed under the Boost Software License, Version 1.0.
"""Wait for this particular batch when its original terminal has disconnected."""
import os
from pathlib import Path
import shutil
import sys
import time

batch,launcher,solver=sys.argv[1:]
dest=Path("runs")/batch
store=Path(os.environ["STORE"])/dest


def active(pid,folder):
    proc=Path("/proc")/pid
    try:
        return (proc.stat().st_uid==os.getuid() and (proc/"cwd").resolve()==folder.resolve()
                and (proc/"stat").read_text().split()[2]!="Z")
    except FileNotFoundError:
        return False


while active(solver,dest) or active(launcher,Path.cwd()):
    time.sleep(20)
for line in (dest/"inputs").read_text().splitlines():
    path=dest/(line.split()[0]+".status")
    print(path.stem,path.read_text().strip() if path.exists() else "interrupted")
if not store.exists():
    print("Recovering local archive after terminal disconnect")
    shutil.copytree(dest,store)
for f in dest.iterdir():
    if f.is_file():
        assert f.read_bytes()==(store/f.name).read_bytes(),f.name
print("Verified",store)
