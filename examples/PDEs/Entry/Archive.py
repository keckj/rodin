# Distributed under the Boost Software License, Version 1.0.
"""Check node-local outputs against the complete shared archive."""
from pathlib import Path
import csv
import hashlib
import os
import shutil
import subprocess
import sys

root = Path(os.environ['Z1'])
here = Path(os.environ['Q1'])
assert here==Path.cwd() and root==Path('/hoyt/keckj/splash-axis/z1')
code = Path('src/examples/PDEs/Entry')
build = Path('build/examples/PDEs')
origin = root/'inputs'
origin.mkdir(exist_ok=True)
for path in ('src/src','src/cmake','src/examples/PDEs/Entry','r1-ref'):
    ignore = shutil.ignore_patterns('__pycache__','*.pyc','*.pdf','V[235]_*.csv')
    shutil.copytree(path,origin/path,dirs_exist_ok=True,ignore=ignore)
for name in ('placement.py','src/LICENSE','src/CMakeLists.txt','src/examples/PDEs/CMakeLists.txt',
             'build/CMakeCache.txt'):
    target=origin/name
    target.parent.mkdir(exist_ok=True,parents=True)
    shutil.copy2(name,target)
for binary in ('AxisEntry','AxisRemesh','Diagnostic','Wetted','OpenEnd','Surface','Extended'):
    shutil.copy2(build/binary,origin/binary)
for script in build.glob('*.sh'):
    shutil.copy2(script,origin/script.name)
for f in ('flags.make','link.txt'):
    shutil.copy2(build/'CMakeFiles/AxisEntry.dir'/f,origin/f)
for f in ('env.sh','z1-launch.sh'):
    if (root.parent/f).is_file():
        shutil.copy2(root.parent/f,origin/f)
for f in code.glob('z1-*.md'):
    shutil.copy2(f,root/f.name)
with (origin/'environment.txt').open('w') as stream:
    for args in (['uname','-a'],['lscpu'],['g++','--version'],['cmake','--version'],
                 ['ldd',str(build/'Extended')]):
        subprocess.run(args,stdout=stream,check=True)
    print(sys.version,file=stream)
rows=list(csv.DictReader((root/'z1-table.csv').open()))


def digest(path):
    d=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(2**20),b''):
            d.update(chunk)
    return d.hexdigest()


if '--verify' in sys.argv:
    assert {x.name for x in Path('runs').iterdir()}=={r['id'] for r in rows}
    assert {x.name for x in (root/'runs').iterdir()}=={r['id'] for r in rows}
    for r in rows:
        path=Path('runs')/r['id']
        assert (root/r['stage']).is_file()
        assert (path/'code').read_text()==r['code']
        assert len((path/'args').read_text().split())==10
        assert (path/'history.csv').read_bytes().count(b'\n')==int(r['steps'])+1
        for f in path.iterdir():
            assert digest(f)==digest(root/f), f.name
    print('Compared',len(rows),'attempts, including unsuccessful prefixes.')
    listing=root/'SHA256SUMS'
    count=0
    with listing.open('w') as stream:
        for f in sorted(root.rglob('*')):
            if f.is_file() and f!=listing:
                print(digest(f),' ',f.relative_to(root),file=stream,sep='')
                count+=1
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=root,check=True)
    print('Verified',count,'files in',root)
else:
    print('Archived solver and input snapshot in',origin)
