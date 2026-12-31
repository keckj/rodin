# Distributed under the Boost Software License, Version 1.0.
"""Finish observing sharp cases orphaned by the initial SSH connection loss."""

from collections import Counter
import json
import os
from pathlib import Path
import shutil
import time

root = Path(os.environ["Q1"])
for folder in (root / "runs/sharp").iterdir():
    if not (folder / "result").exists():
        print(folder.name)
while True:
    active = False
    for folder in (root / "runs/sharp").iterdir():
        if (folder / "result").exists():
            continue
        data = json.loads((folder / "meta.json").read_text())
        node, cpu = data["domain"], data["cpu"]
        base = Path("/proc") / str(data["pid"])
        try:
            if (base / "cwd").resolve() == folder:
                active = True
                pages = Counter()
                for line in (base / "numa_maps").read_text().splitlines():
                    if "anon=" in line:
                        for word in line.split():
                            if word.startswith("N") and "=" in word:
                                pages[int(word[1:].split("=")[0])] += int(word.split("=")[1])
                stat = (base / "stat").read_text().split()
                ticks = int(stat[13]) + int(stat[14])
                freq = os.sysconf("SC_CLK_TCK")
                elapsed = float(Path("/proc/uptime").read_text().split()[0]) - int(stat[21]) / freq
                with (folder / "placement").open("a") as f:
                    print(
                        elapsed,
                        node,
                        cpu,
                        stat[38],
                        pages[node],
                        sum(pages.values()) - pages[node],
                        ticks / freq / elapsed,
                        (folder / "trace.csv").stat().st_size / elapsed,
                        file=f,
                    )
                continue
        except OSError:
            continue
        elapsed = (folder / "trace.csv").stat().st_mtime - (folder / "input").stat().st_mtime
        (folder / "result").write_text(f"unknown {elapsed} lost-parent\n")
        shutil.copytree(
            folder,
            Path(os.environ["STORE"]) / "runs/sharp" / folder.name,
            ignore=shutil.ignore_patterns("Element.txt"),
        )
    if not active:
        break
    time.sleep(3)
