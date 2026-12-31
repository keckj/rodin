# Distributed under the Boost Software License, Version 1.0.
"""Run independent serial meridians, never sharing a physical core."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from placement import slots, bind

archive = Path(os.environ["Z1"])
binary = "build/examples/PDEs/AxisEntry"
phase = sys.argv[1]
cases = []


def add(n, steps, speed=6, free=0, cylinder=0, outer=6, mode='water',
        radial=None, growth=.1):
    h = 1.6/(radial or n)
    name = f"{phase}-{speed}{free}{cylinder}-{n}-{steps}-{outer}-{mode}-{radial or n}-{growth}"
    end = .2 if phase.startswith('early') else 1
    args = list(map(str, (n, h, outer, cylinder, growth, speed, free, mode, 1/steps, end)))
    cases.append((name, args))


if phase == "match":
    for speed, free in ((6,0),(6,1),(4,1)):
        for cylinder in (0,1):
            add(80,2000,speed,free,cylinder)
elif phase.startswith("wet"):
    binary = "build/examples/PDEs/Extended"
    if phase.startswith("wetcheck"):
        for n in (80,160,320):
            add(n,4000,6,1,1,mode="wetted")
    elif phase.startswith("wetpilot"):
        for n in (80,160,320):
            for cylinder in (1,0):
                add(n,4000,6,1,cylinder,mode="wetted")
    elif phase == "wetextra":
        for cyl in (0,1):
            for mode in ("minmod","wetdry"):
                add(320,4000,6,1,cyl,mode=mode)
        for speed,free in ((6,0),(6,1),(4,1)):
            add(320,4000,speed,free,1,mode="tall")
    elif phase in ("wetdiff","wettest"):
        add(320,4000,6,1,1,mode="centred")
        add(320,4000,6,1,1,mode="wetdry")
        add(320,4000,6,1,0,mode="centred")
    else:
        for speed,free in ((6,0),(6,1),(4,1)):
            for cylinder in (0,1):
                def wet(n,steps,**kw):
                    add(n,steps,speed,free,cylinder,mode="wetted",**kw)
                if phase in ("wetbase","wetsurface"):
                    for n in (80,160,320):
                        for steps in (2000,4000):
                            wet(n,steps)
                elif phase == "wetfine":
                    wet(640,8000)
                    wet(640,8000,outer=8)
                    wet(640,4000)
                    wet(640,8000,radial=320)
                    wet(320,8000,radial=640)
                    wet(320,8000)
                elif phase == "wetwide":
                    wet(320,4000,outer=8)
                    wet(320,4000,outer=12)
                    wet(320,4000,growth=.05)
                else:
                    raise ValueError(phase)
        cases.sort(key=lambda c:(-int(c[1][0]),float(c[1][8]),-int(c[1][2])))
elif phase == "remaining":
    binary = "build/examples/PDEs/Diagnostic"
    phases = ("signedfine","signedaxes","signedwide","model")
    for group in phases:
        shutil.copy2(binary,archive/group)
    # Longest cases first. Each tuple fixes stage, angular and radial
    # resolution, inverse cap, outer radius and independent physical closure.
    for group,n,r,steps,box,mode in (
        ("signedfine",640,640,8000,8,"attached"),
        ("signedfine",640,640,8000,6,"attached"),
        ("signedaxes",640,320,8000,6,"attached"),
        ("signedfine",640,640,4000,6,"attached"),
        ("signedaxes",320,640,8000,6,"attached"),
        ("signedaxes",320,320,8000,6,"attached"),
        ("signedwide",320,320,4000,12,"attached"),
        ("signedwide",320,320,4000,8,"attached"),
        ("model",320,320,4000,6,"stress"),
        ("model",320,320,4000,6,"release")):
        for speed,free in ((6,0),(6,1),(4,1)):
            for cylinder in (0,1):
                add(n,steps,speed,free,cylinder,box,mode,r)
                name,args = cases.pop()
                cases.append((name.replace("remaining-",group+"-"),args))
elif phase in ("signedgrade", "attached", "signedfine", "signedaxes", "signedwide", "repair", "grading"):
    binary = "build/examples/PDEs/Diagnostic"
    for speed, free in ((6, 0), (6, 1), (4, 1)):
        for cylinder in (0,1):
            def signed(n,steps,**kw):
                add(n,steps,speed,free,cylinder,mode="attached",**kw)
            if phase == "signedgrade":
                signed(320,4000,growth=.05)
            elif phase == "attached":
                for n in (80,160,320):
                    for steps in (2000,4000):
                        signed(n,steps)
            elif phase == "signedfine":
                signed(640,8000)
                signed(640,4000)
                signed(640,8000,outer=8)
            elif phase == "signedaxes":
                signed(640,8000,radial=320)
                signed(320,8000,radial=640)
                signed(320,8000)
            elif phase == "signedwide":
                signed(320,4000,outer=8)
                signed(320,4000,outer=12)
            elif phase == "repair":
                add(320,4000,speed,free,cylinder,mode="jet")
            else:
                add(320,4000,speed,free,cylinder,growth=.025)
elif phase in ("diagnose", "profile", "wider", "model", "grade"):
    binary = "build/examples/PDEs/Diagnostic"
    for speed, free in ((6, 0), (6, 1), (4, 1)):
        for cylinder in (0,1):
            if phase == "diagnose":
                add(160, 2000, speed, free, cylinder)
            elif phase == "profile":
                add(320,4000,speed,free,cylinder)
            elif phase == "grade":
                add(320,4000,speed,free,cylinder,growth=.025)
            elif phase == "wider":
                add(320,4000,speed,free,cylinder,outer=12)
            else:
                for mode in ("release","stress"):
                    add(320,4000,speed,free,cylinder,mode=mode)
elif phase.startswith("early"):
    for n in (320, 160, 80, 40):
        for steps in (4000, 2000, 1000):
            add(n, steps)
elif phase in ("radius", "controls", "fine"):
    for speed, free in ((6, 0), (6, 1), (4, 1)):
        for cylinder in (0, 1):
            def run(n=320, steps=4000, **kw):
                add(n, steps, speed, free, cylinder, **kw)
            if phase == "radius":
                run()
                run(320, 2000)
                run(160)
                run(160, 2000)
                run(80)
                run(40)
                run(outer=8)
            elif phase == "fine":
                run(640, 8000, outer=8)
                run(640, 8000)
                run(640)
                run(640, 8000, radial=320)
                run(320, 8000, radial=640)
                run(320, 8000)
            else:
                run(radial=160)
                run(160, radial=320)
                for mode in ("air", "jet", "vent"):
                    run(mode=mode)
                run(growth=.05)
else:
    raise ValueError(phase)

pool = slots()[:-2]
if phase == "fine":
    pool = pool[:len(cases)]
if phase == "controls":
    pool = pool[int(os.environ.get("ENTRY_OFFSET", "0")):]
if not pool:
    raise ValueError("No available physical core")
if "ENTRY_CPUS" in os.environ:
    allowed = set(map(int, os.environ["ENTRY_CPUS"].split(',')))
    pool = [(node,cpu) for node,cpu in pool if cpu in allowed]
    assert len(pool)==len(allowed)>0
if phase=="attached":
    cases.sort(key=lambda c:(int(c[1][0]),-float(c[1][8])))
print(pool, flush=True)
if phase == "fine":
    print("Next offset",len(pool),flush=True)
active = {}
previous = {}
waiting = {}
if phase in ("remaining","match","wetextra","wetsurface","wetbase","wetfine","wetwide"):
    # Only use slots of this job whose previous monitored runs have returned.
    for log in (archive/'logs').glob('*.jsonl'):
        for line in log.read_text().splitlines():
            if line.endswith('}'):
                sample = json.loads(line)
                previous.setdefault(sample["cpu"],set()).add(sample["case"])
    reserved = {int(s) for s in os.getenv("ENTRY_RESERVED","").split(",") if s}
    pool = [(node,cpu) for node,cpu in pool if cpu not in reserved]
    waiting = {cpu:{r for r in past if not (Path("runs")/r/"code").exists()}
               for cpu,past in previous.items()}
    print("Unfinished on entry",waiting,flush=True)
path = archive/'logs'/f'{phase}.jsonl'
shutil.copy2(binary, archive/phase)
while active or cases:
    for node, cpu in pool:
        if not cases or cpu in active:
            continue
        if any(not (Path("runs")/r/"code").exists()
                                       for r in waiting.get(cpu,())):
            continue
        name, args = cases.pop(0)
        dest = Path('runs')/name
        dest.mkdir(exist_ok=False)
        (dest/'args').write_text(' '.join(args))
        with (dest/'history.csv').open('w') as out, (dest/'log').open('w') as log:
            proc = subprocess.Popen(bind(node, cpu) + [binary, *args], stdout=out, stderr=log,
                                    env=dict(os.environ, ENTRY_CONTACT=str(dest),
                                             **({"ENTRY_TALL":"1"} if args[7]=="tall" else {})))
        active[cpu] = node, dest, proc, time.monotonic()
    time.sleep(.6 if phase.startswith("early") else 3)
    for cpu, (node, dest, proc, start) in list(active.items()):
        code = proc.poll()
        elapsed = time.monotonic() - start
        hist = dest/'history.csv'
        with hist.open('rb') as raw:
            raw.seek(max(0, hist.stat().st_size-2048))
            lines = raw.read().decode().splitlines()
        last = lines[-1].split(',')[0] if len(lines) > 1 else '0'
        if code is None:
            with hist.open('rb') as raw:
                steps = max(0, raw.read().count(b'\n')-1)
            try:
                root = Path('/proc')/str(proc.pid)
                stat = (root/'stat').read_text().split()
                pages = {}
                for line in (root/'numa_maps').read_text().splitlines():
                    if 'anon=' in line:
                        for token in line.split():
                            if token.startswith('N') and '=' in token:
                                k, v = token.split('=')
                                pages[k] = pages.get(k, 0) + int(v)
                sample = dict(case=dest.name, pid=proc.pid, cpu=cpu, node=node,
                              observed=int(stat[38]), pages=pages, elapsed=elapsed,
                              load=(int(stat[13])+int(stat[14]))/os.sysconf('SC_CLK_TCK')/elapsed,
                              rate=steps/elapsed, t=last)
                with path.open('a') as stream:
                    print(json.dumps(sample), file=stream)
            except (OSError, IndexError):
                pass
        else:
            (dest/'code').write_text(str(code))
            (dest/'seconds').write_text(str(elapsed))
            shutil.copytree(dest, archive/dest)
            print(dest.name, code, hist.read_bytes().count(b"\n")-1, last, round(elapsed, 2),
                  (dest/'log').read_text()[-300:], flush=True)
            del active[cpu]
