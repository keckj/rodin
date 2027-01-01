# Distributed under the Boost Software License, Version 1.0.
"""Keep a reader on a surviving batch's stdout after loss of the SSH channel."""
import os
from pathlib import Path
import stat
import sys
import time

# Only use this for a verified S5 batch launched with the old tee pipeline.
batch, monitor, original = sys.argv[1:]
proc = Path('/proc')/monitor
assert proc.stat().st_uid == os.getuid()
assert (proc/'cwd').resolve() == Path(os.environ['Q1'])
assert f'Batch-{batch}.py'.encode() in (proc/'cmdline').read_bytes().split(bytes([0]))
output = proc/'fd/1'
assert stat.S_ISFIFO(output.stat().st_mode)
reader = Path('/proc')/original/'fd/0'
log = Path(os.environ['STORE'])/'logs'/f'supplement-{batch}'
print('Reader',os.getpid(),'monitor',monitor,'pipe',output.readlink(),flush=True)
with output.open('rb', buffering=0) as source, log.open('xb') as dest:
    # Let the original logger drain the pipe while it is still connected.
    while True:
        try:
            if os.fstat(source.fileno()).st_ino != reader.stat().st_ino:
                break
        except FileNotFoundError:
            break
        time.sleep(2)
    for line in source:
        dest.write(line)
        dest.flush()
