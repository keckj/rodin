# Distributed under the Boost Software License, Version 1.0.
"""Check prior records on the assigned node. Copy only matched controls."""
import csv
import hashlib
from pathlib import Path
import shutil

src = Path(__file__).resolve().parents[1]/"F2"
old = Path("/hoyt/keckj/splash-fold/f2")

def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1048576),b""):
            h.update(chunk)
    return h.hexdigest()

catalogue = old/"MANIFEST.sha256"
assert digest(catalogue)==(src/"f2-archive.sha256").read_text().split()[0]
hashes = {Path(p):key for key,p in (s.split(None,1) for s in catalogue.read_text().splitlines())}
root = Path("baseline")
root.mkdir(exist_ok=True)
shutil.copyfile(catalogue,root/"f2-manifest")
checked = {}
def verify(key,p):
    d = digest(p)
    assert d==hashes[Path(key)],(key,p)
    checked[str(key)] = d

for name in ["stack.tar.gz","ball4h.mesh","ball6h.mesh","FoldForms","FoldStep"]:
    verify(name,Path("build/examples/PETSc/FreeSurface" if name.startswith("Fold") else ".")/name)
for directory in [src,src.parent/"F1"]:
    for p in directory.glob("*.py"):
        verify(p.relative_to(Path.cwd()),p)
for key in ["table","s3","reference","V2","A","drag"]:
    verify(f"report/f2-{key}.csv",src/f"f2-{key}.csv")

def group(r):
    tag,c,n,k,opts = (r[key] for key in ["batch","case","n","k","options"])
    name = Path(r["run"]).name
    if n in ("8","16","32","64"):
        if (tag=="axis" and k in ("8","16") and name.endswith("0.5-0-ls-full-vent") or
            tag=="vent" and k=="8" and c=="glide" and name.endswith("-ls-full-vent") or
            tag=="contactmask" and k=="16" and c=="glide" and name.endswith("-0.5-ls-full-vent") or
            tag=="three" or tag=="zfull" and c=="glide" and k=="16" and name.endswith("-ls-full-vent")):
            return "contact"
    if tag in ("foldsfull","coupled"):
        return "fold"
    if tag=="zfull" and c=="drop":
        return "z"
    if tag=="efull":
        return "e"
    if tag=="dfull" and name.endswith("-2-ls-full"):
        return "drag"
    if tag=="split" or r["run"]=="runs/rotate/A-prism-4-25-0.1-4-rotate-ls-full":
        return "a"
    if tag=="v2":
        return "v"

records = {}
for r in csv.DictReader((src/"f2-table.csv").open()):
    stage = group(r)
    if stage is None:
        continue
    path = Path(r["run"])
    assert r["status"] in ("done","recovered"),r
    if path.name in records:
        continue
    target = root/path
    target.mkdir(parents=True,exist_ok=True)
    for name in ("history.csv","worker","slot","ready","placement","pid"):
        if path/name not in hashes and name=="placement":
            continue
        shutil.copyfile(old/path/name,target/name)
        verify(path/name,target/name)
    records[path.name] = dict(stage=stage,run=str(path),seconds=r["seconds"])
with (root/"records.csv").open("w") as f:
    w = csv.DictWriter(f,["stage","run","seconds"])
    w.writeheader()
    w.writerows(records.values())
with (root/"verified").open("w") as f:
    for s,d in sorted(checked.items()):
        print(d,"",s,file=f)
for stage in ("contact","fold","z","e","drag","a","v"):
    selected = [k for k,r in records.items() if r["stage"]==stage]
    print(stage,len(selected),*selected)
print("Verified",len(checked))
