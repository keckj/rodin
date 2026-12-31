# Distributed under the Boost Software License, Version 1.0.
"""S4 prescribed cases. Slot locks and placement sampling follow S3."""

from collections import Counter, defaultdict
import fcntl
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
from placement import slots, bind


def matrix():
    for tag, h, outer, dt, cfl, jet in [
        ("base", 0.04, 16, 0.002, 0.58, 0.30),
        ("fine", 0.032, 16, 0.002, 0.58, 0.30),
        ("time", 0.04, 16, 0.001, 0.29, 0.30),
        ("wide", 0.04, 24, 0.002, 0.58, 0.30),
        ("cut", 0.04, 16, 0.002, 0.58, 0.33),
        ("joint", 0.032, 24, 0.001, 0.29, 0.30),
    ]:
        yield "sharp", "Z", "release", tag, h, dt, outer, cfl, jet, 10
    for tag, jet in [("retain", 0.05), ("light", 0.12), ("moderate", 0.20), ("grading", 0.12)]:
        yield "spray", "Z", "release", tag, 0.04, 0.002, 16, 0.58, jet, 10
    for tag, h in [("quarter", 0.04), ("eighth", 0.04), ("quarterFine", 0.032)]:
        yield "refine", "Z", "release", tag, h, 0.002, 16, 0.58, 0.12, 10
    yield "prefix", "Z", "release", "quarterTime", 0.04, 0.001, 16, 0.29, 0.12, 5.5
    yield "prefix", "Z", "release", "quarterWide", 0.04, 0.002, 24, 0.58, 0.12, 5.5
    for law in ("bound", "on"):
        yield "tow", "B10", law, "edge", 0.075, 0.0125, 5, 6, 0, 10
    for law in ("off", "vent"):
        yield "tow", "B8", law, "edgeFine", 0.06, 0.0125, 5, 6, 0, 10
        yield "tow", "B8", law, "edgeTime", 0.075, 0.00625, 5, 6, 0, 10
        yield "tow", "B8", law, "edgeWide", 0.075, 0.0125, 9, 6, 0, 10
        yield "tow", "B6", law, "time", 0.075, 0.00625, 5, 2.4, 0, 10
        yield "tow", "B6", law, "wide", 0.075, 0.0125, 9, 2.4, 0, 10
        for case in ("B6", "B8"):
            for tag, h, chart in [("base", 0.075, 2.4), ("fine", 0.06, 2.4), ("edge", 0.075, 6)]:
                yield "depth", case, law, tag, h, 0.0125, 5, chart, 0, 10
        for tag, edge in [("wake6", 6), ("wake10", 10)]:
            yield "wake", "A", law, tag, 0.075, 0.0125, 5, edge, 0, 10
        yield "extend", "A", law, "edgeFine", 0.06, 0.0125, 5, 6, 0, 10
        yield "extend", "B10", law, "edgeFine", 0.06, 0.0125, 5, 6, 0, 10
        for tag, h, step, outer, chart in [
            ("edgeTime", 0.075, 0.00625, 5, 6),
            ("edgeWide", 0.075, 0.0125, 9, 6),
            ("far", 0.075, 0.0125, 5, 10),
        ]:
            yield "rim", "B10", law, tag, h, step, outer, chart, 0, 10
        yield "rim", "A", law, "far", 0.075, 0.0125, 5, 10, 0, 10
    for case in ("A", "B4", "B7", "B10"):
        for law in ("off", "vent", "bound", "on"):
            for tag, h, dt, outer, edge in [
                ("base", 0.075, 0.0125, 5, 2.4),
                ("coarse", 0.1, 0.0125, 5, 2.4),
                ("fine", 0.06, 0.0125, 5, 2.4),
                ("time", 0.075, 0.00625, 5, 2.4),
                ("wide", 0.075, 0.0125, 9, 2.4),
                ("edge", 0.075, 0.0125, 5, 6),
            ]:
                if tag == "base" or law in ("off", "vent"):
                    yield case, case, law, tag, h, dt, outer, edge, 0, 10


def launch(name):
    root = Path(os.environ["Q1"])
    store = Path(os.environ["STORE"]) / "runs" / name
    jobs = [row for row in matrix() if row[0] == name]
    if not jobs:
        raise ValueError(name)
    groups = defaultdict(list)
    locks = {}
    chosen = []
    # Detached children no longer hold a compiler lock.
    occupied = set()
    for path in (root / "runs/sharp").glob("*/meta.json"):
        pid = json.loads(path.read_text())["pid"]
        if (Path("/proc") / str(pid) / "cwd").resolve() == path.parent:
            occupied.add(json.loads(path.read_text())["cpu"])
    for node, cpu in slots():
        if cpu in occupied:
            continue
        lock = (root / f"slot-{cpu}").open("a")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.close()
            continue
        groups[node].append(cpu)
        locks[cpu] = lock
        chosen.append((node, cpu))
        if len(locks) == len(jobs):
            break
    if len(locks) < len(jobs):
        raise RuntimeError("Insufficient free physical cores")
    print(socket.gethostname(), os.environ["OAR_JOB_ID"], os.getpid(), dict(groups))
    dest = root / "runs" / name
    dest.mkdir(parents=True)
    store.mkdir()
    workers = {}
    for row, (node, cpu) in zip(jobs, chosen, strict=True):
        _, case, law, tag, h, step, outer, edge, jet, end = row
        label = f"{case}-{law}-{tag}"
        folder = dest / label
        folder.mkdir()
        env = dict(os.environ, OMP_PROC_BIND="true")
        args = bind(node, cpu)
        tokens = []
        if case == "Z":
            env.pop("LD_LIBRARY_PATH", None)
            if name in ("refine", "prefix"):
                env["LATE"] = ".125" if tag == "eighth" else ".25"
            if name == "spray":
                env["LATE"] = "1" if tag == "grading" else "0.5"
            os.symlink(root / "Element.txt", folder / "Element.txt")
            args += [
                "python3",
                "-Bu",
                str(root / "Sharp.py"),
                *map(str, (h, outer, step, edge, jet, end)),
            ]
        else:
            angle, depth = (90, 0) if case == "A" else (0, int(case[1:]) / 10)
            tokens = (
                depth,
                edge,
                law,
                "both",
                "dual",
                57,
                "tow",
                0.0035,
                57,
                angle,
                0,
                h,
                2 * h,
                outer,
                end,
                step,
                35,
                0,
            )
            args += [str(root / ("Probe" if name == "wake" else "Loads"))]
        (folder / "input").write_text(" ".join(map(str, tokens)) + "\n")
        (folder / "command").write_text(" ".join(args) + "\n")
        with (
            (folder / "input").open() as stdin,
            (folder / "log").open("w") as log,
            (folder / "trace.csv").open("w") as trace,
        ):
            proc = subprocess.Popen(
                args, cwd=folder, stdin=stdin, stdout=trace, stderr=log, env=env
            )
        workers[proc] = folder, node, cpu, time.monotonic()
        data = dict(
            batch=name,
            case=case,
            law=law,
            tag=tag,
            h=h,
            dt=step,
            outer=outer,
            edge=edge,
            jet=jet,
            end=end,
            node=socket.gethostname(),
            job=os.environ["OAR_JOB_ID"],
            domain=node,
            cpu=cpu,
            pid=proc.pid,
        )
        (folder / "meta.json").write_text(json.dumps(data) + "\n")
        print(label, proc.pid, node, cpu)
    while workers:
        time.sleep(3)
        for proc, (folder, node, cpu, start) in list(workers.items()):
            elapsed = time.monotonic() - start
            if proc.poll() is None:
                base = Path(f"/proc/{proc.pid}")
                try:
                    pages = Counter()
                    for line in (base / "numa_maps").read_text().splitlines():
                        if "anon=" in line:
                            for word in line.split():
                                if word.startswith("N") and "=" in word:
                                    pages[int(word[1:].split("=")[0])] += int(word.split("=")[1])
                    stat = (base / "stat").read_text().split()
                    ticks = int(stat[13]) + int(stat[14])
                    size = sum(p.stat().st_size for p in folder.glob("*.csv"))
                    with (folder / "placement").open("a") as f:
                        print(
                            elapsed,
                            node,
                            cpu,
                            stat[38],
                            pages[node],
                            sum(pages.values()) - pages[node],
                            ticks / os.sysconf("SC_CLK_TCK") / elapsed,
                            size / elapsed,
                            file=f,
                        )
                except (OSError, ValueError, IndexError):
                    pass
                continue
            del workers[proc]
            locks[cpu].close()
            status = folder / "trace.status"
            result = status.read_text().strip() if status.exists() else ""
            (folder / "result").write_text(f"{proc.returncode} {elapsed} {result}\n")
            shutil.copytree(
                folder, store / folder.name, ignore=shutil.ignore_patterns("Element.txt")
            )
            print(
                folder.name, proc.returncode, elapsed, result, (folder / "log").read_text()[-160:]
            )


if __name__ == "__main__":
    launch(sys.argv[1])
