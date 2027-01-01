# Distributed under the Boost Software License, Version 1.0.
"""Run independent tests on the allocated physical cores, preserving every trace."""

import fcntl
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

from placement import bind, slots

root = Path(os.environ["Q1"])
phase = sys.argv[1]
folder = root / "runs" / phase
folder.mkdir()
source = folder / "src"
shutil.copytree(root / "code", source)
pool = slots()


def jobs():
    if phase == "early":
        for tag, h, step, width in [
            ("base", 0.03, 0.0005, 3),
            ("rough", 0.045, 0.0005, 3),
            ("fine", 0.0225, 0.0005, 3),
            ("time", 0.03, 0.00025, 3),
            ("wide", 0.03, 0.0005, 4.5),
        ]:
            yield (
                "E1-" + tag,
                "Water",
                [
                    root / "E1.dat",
                    step,
                    0.03,
                    h,
                    0.43,
                    width,
                    9.81 * 0.0035 / 100,
                    round(0.005 / step),
                    0,
                ],
            )
        for tag, h, step, width in [
            ("base", 0.05, 0.002, 5),
            ("rough", 0.075, 0.002, 5),
            ("fine", 0.04, 0.002, 5),
            ("time", 0.05, 0.001, 5),
            ("wide", 0.05, 0.002, 6.5),
        ]:
            for case, R in [("Z2", 0.02223), ("cap", 0.02964)]:
                yield (
                    case + "-" + tag,
                    "Water",
                    [
                        root / (case + ".dat"),
                        step,
                        0.2,
                        h,
                        0.9,
                        width,
                        9.81 * R / 36,
                        round(0.05 / step),
                        0,
                    ],
                )
    elif phase == "moving":
        for tag, h, step, width in [
            ("base", 0.03, 0.0005, 3),
            ("rough", 0.045, 0.0005, 3),
            ("fine", 0.0225, 0.0005, 3),
            ("time", 0.03, 0.00025, 3),
            ("wide", 0.03, 0.0005, 4.5),
        ]:
            for order in [1, 3]:
                yield (
                    f"E1-{tag}-{order}",
                    "Water",
                    [
                        root / "E1.dat",
                        step,
                        0.03,
                        h,
                        0.43,
                        width,
                        9.81 * 0.0035 / 100,
                        round(0.005 / step),
                        order,
                    ],
                )
    elif phase in ["W2", "W4"]:
        u = 58.41 if phase == "W2" else 56.69
        for tag, h, step, width, order in [
            ("base", 0.06, 0.01, 4, 3),
            ("rough", 0.08, 0.01, 4, 3),
            ("fine", 0.05, 0.01, 4, 3),
            ("time", 0.06, 0.005, 4, 3),
            ("wide", 0.06, 0.01, 5, 3),
            ("linear", 0.06, 0.01, 4, 1),
            ("long", 0.10, 0.04, 4, 3),
            ("longTime", 0.10, 0.02, 4, 3),
            ("longFine", 0.08, 0.04, 4, 3),
            ("longLinear", 0.10, 0.04, 4, 1),
            ("longWide", 0.10, 0.04, 5, 3),
        ]:
            long = tag.startswith("long")
            end = (30.2 if phase == "W2" else 46.0) if long else 2
            yield (
                tag,
                "Water",
                [
                    root / (phase + ".dat"),
                    step,
                    end,
                    h,
                    1.15 if long else 0.84,
                    width,
                    9.81 * 0.0035 / u**2,
                    round((0.4 if long else 0.1) / step),
                    order,
                ],
            )
    elif phase in ["S2W2", "S2W4"]:
        case = phase[-2:]
        u = 58.41 if case == "W2" else 56.69
        for tag, h, dt, width, end in [
            ("base", 0.06, 0.01, 4, 2),
            ("time", 0.06, 0.005, 4, 2),
            ("fine", 0.05, 0.01, 4, 2),
            ("wide", 0.06, 0.01, 5, 2),
            ("rough", 0.08, 0.01, 4, 2),
            ("match", 0.04, 0.005, 4, 1.6),
            ("long", 0.10, 0.04, 4, 30.2 if case == "W2" else 46.0),
        ]:
            yield (
                tag,
                "Replay",
                [
                    root / (case + ".dat"),
                    u,
                    h,
                    width,
                    end,
                    dt,
                    round((0.4 if tag == "long" else 0.1) / dt),
                ],
            )
    elif phase == "damping":
        for tag, h, step, width, patch in [
            ("base", 0.03, 0.0005, 3, 0.43),
            ("fine", 0.0225, 0.0005, 3, 0.43),
            ("time", 0.03, 0.00025, 3, 0.43),
        ]:
            yield (
                f"E1-{tag}",
                "Water",
                [
                    root / "E1.dat",
                    step,
                    0.03,
                    h,
                    patch,
                    width,
                    9.81 * 0.0035 / 100,
                    round(0.005 / step),
                    3,
                    1.0,
                ],
            )
        for tag, h, step in [("base", 0.05, 0.002), ("fine", 0.04, 0.002), ("time", 0.05, 0.001)]:
            for case, R in [("Z2", 0.02223), ("cap", 0.02964)]:
                yield (
                    case + "-" + tag,
                    "Water",
                    [
                        root / (case + ".dat"),
                        step,
                        0.2,
                        h,
                        0.9,
                        5,
                        9.81 * R / 36,
                        round(0.05 / step),
                        3,
                        1.0,
                    ],
                )
    elif phase in ["filterW2", "filterW4"]:
        case = phase[-2:]
        u = 58.41 if case == "W2" else 56.69
        for tag, h, step, width, strength in [
            ("base", 0.10, 0.04, 4, 1),
            ("fine", 0.08, 0.04, 4, 1),
            ("time", 0.10, 0.02, 4, 1),
            ("wide", 0.10, 0.04, 5, 1),
            ("mild", 0.10, 0.04, 4, 0.5),
            ("high", 0.10, 0.04, 4, 2),
            ("short", 0.06, 0.01, 4, 1),
            ("shortFine", 0.05, 0.01, 4, 1),
            ("shortTime", 0.06, 0.005, 4, 1),
        ]:
            short = tag.startswith("short")
            end = 2.0 if short else (30.2 if case == "W2" else 46.0)
            yield (
                tag,
                "Water",
                [
                    root / (case + ".dat"),
                    step,
                    end,
                    h,
                    0.84 if short else 1.15,
                    width,
                    9.81 * 0.0035 / u**2,
                    round((0.1 if short else 0.4) / step),
                    3,
                    strength,
                ],
            )
    elif phase == "diagonal":
        for case, u, stop, plane in [("W2", 58.41, 1.6, 30.2), ("W4", 56.69, 1.4, 46)]:
            for tag, h, dt, width, end in [
                ("s3", 1 / 30, 0.005, 4, stop),
                ("longfine", 0.08, 0.04, 4, plane),
                ("longtime", 0.10, 0.02, 4, plane),
                ("longwide", 0.10, 0.04, 5, plane),
            ]:
                yield (
                    case + "-" + tag,
                    "Replay",
                    [
                        root / (case + ".dat"),
                        u,
                        h,
                        width,
                        end,
                        dt,
                        round((0.1 if tag == "s3" else 0.4) / dt),
                    ],
                )
    elif phase in ["pairedW2", "pairedW4"]:
        case = phase[-2:]
        for tag, h, step, width, order, filtering in [
            ("base", 0.06, 0.01, 4, 3, 0),
            ("rough", 0.08, 0.01, 4, 3, 0),
            ("fine", 0.05, 0.01, 4, 3, 0),
            ("time", 0.06, 0.005, 4, 3, 0),
            ("wide", 0.06, 0.01, 5, 3, 0),
            ("linear", 0.06, 0.01, 4, 1, 0),
            ("damping", 0.06, 0.01, 4, 3, 1),
            ("match", 0.04, 0.005, 4, 3, 0),
            ("s3", 1 / 30, 0.005, 4, 3, 0),
        ]:
            yield (
                tag,
                "Water",
                [
                    root / (case + ".dat"),
                    step,
                    2,
                    h,
                    0.84,
                    width,
                    0,
                    round(0.1 / step),
                    order,
                    filtering,
                ],
            )
    elif phase == "tow":
        for case, u in [("W2", 58.41), ("W4", 56.69)]:
            for tag, h, dt, width, end in [
                ("base", 0.10, 0.04, 4, 12),
                ("time", 0.10, 0.02, 4, 12),
                ("wide", 0.10, 0.04, 5, 12),
                ("fine", 0.08, 0.04, 4, 12),
                ("start", 0.06, 0.01, 4, 1.2),
                ("startFine", 0.05, 0.01, 4, 1.2),
                ("startTime", 0.06, 0.005, 4, 1.2),
            ]:
                step = round((0.1 if end < 2 else 0.2) / dt)
                path = root / ("tow" + case + ".dat")
                for name, filtering in [("plain", 0), ("smooth", 1)]:
                    yield (
                        f"{case}-{name}-{tag}",
                        "Water",
                        [path, dt, end, h, 1.15, width, 0, step, 3, filtering],
                    )
                yield f"{case}-S2-{tag}", "Replay", [path, u, h, width, end, dt, step]
    elif phase == "towCheck":
        for case, u in [("W2", 58.41), ("W4", 56.69)]:
            for tag, h, dt, width in [
                ("base", 0.06, 0.01, 4),
                ("step", 0.06, 0.005, 4),
                ("fine", 0.05, 0.01, 4),
                ("extra", 0.04, 0.01, 4),
                ("wide", 0.06, 0.01, 5),
                ("joint", 0.05, 0.005, 4),
            ]:
                path = root / ("tow" + case + ".dat")
                for name, order in [("plain", 3), ("fixed", 0)]:
                    yield (
                        f"{case}-{name}-{tag}",
                        "Water",
                        [path, dt, 2, h, 1.15, width, 0, round(0.1 / dt), order, 0],
                    )
                if tag in ["extra", "wide", "joint"]:
                    yield (
                        f"{case}-S2-{tag}",
                        "Replay",
                        [path, u, h, width, 1.2, dt, round(0.1 / dt)],
                    )
    elif phase == "coast":
        for case, u in [("W2", 58.41), ("W4", 56.69)]:
            for tag, h, dt, width in [
                ("base", 0.06, 0.01, 4),
                ("step", 0.06, 0.005, 4),
                ("fine", 0.05, 0.01, 4),
                ("wide", 0.06, 0.01, 5),
            ]:
                path = root / ("coast" + case + ".dat")
                stride = round(0.1 / dt)
                yield f"{case}-S2-{tag}", "Replay", [path, u, h, width, 2, dt, stride]
                yield f"{case}-plain-{tag}", "Water", [path, dt, 2, h, 1.15, width, 0, stride, 3, 0]
                if tag == "base":
                    yield (
                        f"{case}-fixed-base",
                        "Water",
                        [path, dt, 2, h, 1.15, width, 0, stride, 0, 0],
                    )
    else:
        raise ValueError(phase)


def sample(proc, run, elapsed, node, cpu):
    base = Path("/proc") / str(proc.pid)
    pages = Counter()
    for line in (base / "numa_maps").read_text().splitlines():
        if "anon=" in line:
            for word in line.split():
                if word.startswith("N") and "=" in word:
                    pages[int(word[1:].split("=")[0])] += int(word.split("=")[1])
    stat = (base / "stat").read_text().split()
    load = (int(stat[13]) + int(stat[14])) / os.sysconf("SC_CLK_TCK") / elapsed
    with (run / "placement").open("a") as out:
        print(
            elapsed,
            node,
            cpu,
            stat[38],
            pages[node],
            sum(pages.values()) - pages[node],
            load,
            (run / "history.csv").stat().st_size / elapsed,
            file=out,
        )


queue = list(jobs())
active = {}
print(phase, len(queue), os.getpid(), pool)
while active or queue:
    for node, cpu in pool:
        if not queue or cpu in active:
            continue
        lock = (root / f"slot-{cpu}").open("a")
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            lock.close()
            continue
        name, script, args = queue.pop(0)
        run = folder / name
        run.mkdir()

        (run / "args").write_text(" ".join(map(str, args)) + "\n")
        command = bind(node, cpu)
        env = dict(os.environ, PYTHONPATH=f"{source}:{root}")
        if script == "Replay":
            env["LD_LIBRARY_PATH"] = ":".join(
                str(p) for p in (root / "stack").glob("*-install/lib")
            )
            env["OMP_PROC_BIND"] = "true"
            command += [str(root / script)]
        else:
            command += [str(root / script), *map(str, args)]
        with (
            (run / "args").open() as inp,
            (run / "history.csv").open("w") as out,
            (run / "log").open("w") as err,
        ):
            proc = subprocess.Popen(command, cwd=run, stdin=inp, stdout=out, stderr=err, env=env)
        (run / "meta.json").write_text(
            json.dumps({"command": command, "pid": proc.pid, "cpu": cpu, "node": node})
        )
        active[cpu] = node, run, proc, time.monotonic(), lock
        print("start", name, proc.pid, node, cpu)
    time.sleep(0.5)
    for cpu, (node, run, proc, start, lock) in list(active.items()):
        rc = proc.poll()
        elapsed = time.monotonic() - start
        if rc is None:
            try:
                sample(proc, run, elapsed, node, cpu)
            except (OSError, ValueError, IndexError):
                pass
            continue
        (run / "code").write_text(str(rc))
        (run / "seconds").write_text(str(elapsed))
        print("end", run.name, rc, round(elapsed, 2), (run / "log").read_text()[-160:])
        lock.close()
        del active[cpu]
