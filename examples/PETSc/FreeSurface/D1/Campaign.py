# Distributed under the Boost Software License, Version 1.0.
"""Run independent serial trajectories in the allocated physical NUMA groups."""
import fcntl
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from placement import slots, bind

root = Path(os.environ["Q1"])
archive = Path(os.environ["D1_STORE"])
fs = root / "src/examples/PETSc/FreeSurface"
groups = defaultdict(list)
for node, cpu in slots():
    groups[node].append(cpu)
print("Physical cores by NUMA domain", dict(groups), flush=True)
cases = [(58.58, 1.04), (58.41, 2.60), (58.66, 3.69), (56.69, 4.53),
         (57.88, 5.89), (57.68, 6.01), (56.78, 10.23)]


def steel(i, fine=0, half=0, spin=0, mu=0, width=6, reach=None):
    if i == 1:
        h, hz, layer, dt = ((.0625, 1/64) if fine else (.09375, 1/32)) + (.125, 1.5)
    elif i == 2:
        h, hz, layer, dt = ((.1, .05) if fine else (.15, .075)) + (.45, 2.5)
    else:
        h, hz, layer, dt = ((.125, .0625) if fine else (.1875, .09375)) + (.75, 3)
    length = reach or [36, 54, 64, 72, 210, 210, 80][i-1]
    title = f"W{i}-m{fine}-t{half}-s{spin}-f{mu}-b{width}-l{length}"
    return title, ["PETSc_Lyu", *cases[i-1], h, hz, layer, length, width,
                   dt / (2**half), 50000, spin, mu]


def commands(batch):
    if batch == "control":
        for tag in ("dense", "sparse"):
            yield tag, ["PETSc_Lyu", *cases[0], .25, .25, 1.2, 9, 3, 5, 80,
                        0, 0] + (["dense"] if tag == "dense" else [])
    elif batch == "dry":
        for n in (4, 6, 8):
            for height in (.53, 1.53, 2.26):
                for dt, wall in [(20, 400), (10, 400), (10, 800)]:
                    name = f"S-{height}-n{n}-d{dt}-p{wall}"
                    yield name, ["PETSc_Hurd", root / f"data/q{n}.mesh", height, dt,
                                 80000, wall, root / f"data/q{n}.hex"]
    elif batch in ("grid", "sensitivity", "marginal", "main", "shallow", "replace",
                   "survey", "audit", "refine", "shear", "walls", "quarter"):
        program = os.getenv("LYU_BINARY", "PETSc_Lyu")
        series = os.getenv("LYU_SERIES", "columns")
        mode = os.getenv("LYU_MODE", "window")
        limit = 8 if batch in ("survey", "refine", "shear", "walls", "quarter") else 5
        selected = os.getenv("LYU_CASES", "1234" if batch in ("shear", "walls") else "1234567")
        for i in range(5 if batch in ("marginal","quarter") else 1, limit):
            if str(i) not in selected:
                continue
            if batch == "shallow" and i != 1:
                continue
            if batch == "replace" and i == 1:
                continue
            runs = [(f,t,0,0,3) for f in (0,1) for t in (0,1)]
            if batch == "survey":
                runs = [(0,0,0,0,3), (0,1,0,0,3), (0,0,0,0,4.5)]
            if batch == "refine":
                runs = [(1,t,0,0,3) for t in (0,1)]
            if batch == "quarter":
                runs = [(f,2,0,0,3) for f in (0,1)]
            if batch == "walls":
                runs = [(0,0,0,0,3)]
                mode = series = "walls"
            if batch == "shear":
                runs = [(0,0,s,.06,3) for s in (-1,0,1)]
                if i == 1:
                    runs += [(0,0,s,0,3) for s in (-1,1)]
            if batch == "audit":
                runs += [(0,0,s,.06,3) for s in (-1,0,1)] + [(0,0,0,0,4.5)]
                if i == 1:
                    runs += [(0,0,s,0,3) for s in (-1,1)]
            if batch == "grid":
                runs.pop(0)
            if batch == "replace":
                runs.pop(0)
                runs += [(0,0,s,.06,3) for s in (-1,0,1)] + [(0,0,0,0,4.5)]
            if batch in ("sensitivity", "shallow"):
                runs = [(0,0,s,.06,3) for s in (-1,0,1)] + [(0,0,0,0,4.5)]
                if i == 1:
                    runs += [(0,0,s,0,3) for s in (-1,1)]
            for f, t, s, ratio, width in runs:
                name, args = steel(i,f,t,s,ratio,width,240)
                yield name+"-"+series, [program, *args[1:], mode]
    elif batch in ("primary", "threshold"):
        for fine in (0, 1):
            for half in (0, 1):
                for i in (range(1, 5) if batch == "primary" else range(5, 8)):
                    yield steel(i, fine, half)
    elif batch == "bounds":
        for i in range(1, 5):
            for spin in (-1, 0, 1):
                yield steel(i, spin=spin, mu=.06)
            yield steel(i, width=10)
        for spin in (-1, 1):
            yield steel(1, spin=spin)
    elif batch == "custom":
        for arg in sys.argv[2:]:
            tag, *args = arg.split(":")
            yield tag, args
    else:
        raise ValueError(batch)


def reserve():
    for node, cpu in slots():
        lock = (root / f"slot-{cpu}").open("a")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.close()
            continue
        return node, cpu, lock
    return None


def sample(proc, folder, node, cpu, elapsed):
    try:
        p = Path("/proc") / str(proc.pid)
        pages = Counter()
        for row in (p / "numa_maps").read_text().splitlines():
            if "anon=" in row:
                for word in row.split():
                    if word.startswith("N") and "=" in word:
                        n, count = word[1:].split("=")
                        pages[int(n)] += int(count)
        stat = (p / "stat").read_text().split()
        seconds = sum(map(int, stat[13:15])) / os.sysconf("SC_CLK_TCK")
        history = folder / "history.csv"
        with history.open("rb") as stream:
            stream.seek(max(history.stat().st_size - 2048, 0))
            last = stream.read().decode().strip().splitlines()[-1].split(",")
        simulated = float(last[0 if "PETSc_Hurd" in (folder / "command").read_text() else 1])
        with (folder / "placement.jsonl").open("a") as out:
            print(json.dumps(dict(node=node, core=cpu, pid=proc.pid, cpu=int(stat[38]),
                                  pages=dict(pages), elapsed=elapsed, load=seconds/elapsed,
                                  simulated=simulated, rate=simulated/elapsed)), file=out)
        return simulated
    except (OSError, ValueError, IndexError):
        return None


def main():
    batch = sys.argv[1]
    if batch == "dry":
        node, cpu, lock = reserve()
        for n in (4, 6, 8):
            subprocess.run(bind(node, cpu) + ["env", "-u", "LD_LIBRARY_PATH", "python3", str(fs / "QuadraticBall.py"),
                           str(root / f"data/q{n}"), str(n)], check=True)
        lock.close()
    todo = list(commands(batch))
    active = {}
    report = 0
    failed = []
    while todo or active:
        while todo:
            slot = reserve()
            if slot is None:
                break
            node, cpu, lock = slot
            name, args = todo.pop(0)
            folder = root / "runs" / name
            if (archive / "runs" / name / "code").exists():
                lock.close()
                continue
            folder.mkdir()
            cmd = bind(node, cpu) + [str(root / args[0])] + list(map(str, args[1:]))
            (folder / "host").write_text(os.uname().nodename + "\n")
            (folder / "command").write_text(" ".join(cmd) + "\n")
            with (folder / "log").open("w") as out:
                proc = subprocess.Popen(cmd, cwd=folder, stdout=out, stderr=subprocess.STDOUT,
                                        pass_fds=(lock.fileno(),))
            active[proc] = folder, node, cpu, lock, time.monotonic()
        now = time.monotonic()
        refresh = now >= report
        progress = {}
        for proc, (folder, node, cpu, lock, start) in list(active.items()):
            status = proc.poll()
            dest = archive / "runs" / folder.name
            if status is None:
                if refresh:
                    progress[folder.name] = sample(proc, folder, node, cpu, now - start)
                    dest.mkdir(exist_ok=True)
                    for file in ("history.csv", "command", "placement.jsonl"):
                        if (folder / file).is_file():
                            shutil.copyfile(folder / file, dest / file)
                continue
            lock.close()
            del active[proc]
            if status:
                failed.append(folder.name)
            print(folder.name, status, (folder / "log").read_text()[-250:], flush=True)
            shutil.copytree(folder, dest, dirs_exist_ok=True)
            (dest / "code").write_text(str(status))
        if refresh:
            print(time.strftime("%T"), batch, len(active), "running", len(todo), "left",
                  "ms", {k: round(v*1000, 4) for k,v in progress.items() if v is not None},
                  flush=True)
            report = now + 22
        if active or todo:
            time.sleep(2)
    if failed:
        sys.exit(f"Failed {failed}")


if __name__ == "__main__":
    main()
