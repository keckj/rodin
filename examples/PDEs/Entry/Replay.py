# Distributed under the Boost Software License, Version 1.0.
"""Repeat a saved case from its stage executable in private scratch space."""
import os
from pathlib import Path
import tempfile
import shutil
import subprocess
import sys

root=Path(os.environ['Z1'])
for label in sys.argv[1:]:
    assert label==Path(label).name
    saved=root/'runs'/label
    stage=label.split('-')[0]
    assert (saved/'code').read_text()=='0'
    with tempfile.TemporaryDirectory(dir=os.environ['Q1']) as work:
        d=Path(work)
        executable=d/'solver'
        shutil.copy2(root/stage,executable)
        shutil.copy2(saved/'args',d/'args')
        args=(d/'args').read_text().split()
        env=os.environ.copy()
        if args[7]=='tall':
            env['ENTRY_TALL']='1'
        if (saved/'wall.csv').is_file():
            env['ENTRY_CONTACT']=str(d)
        with (d/'history.csv').open('w') as stream:
            subprocess.run([executable,*args],stdout=stream,env=env,cwd=d,check=True)
        for name in ('history.csv','contact.csv','wall.csv'):
            if (saved/name).is_file():
                assert (saved/name).read_bytes()==(d/name).read_bytes(),(label,name)
        print('Exact replay',label)
