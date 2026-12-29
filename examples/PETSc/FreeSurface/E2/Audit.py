"""Identify the first invalid geometry in a captured window shift."""
import csv
import hashlib
import json
import os
from pathlib import Path
import numpy as np

root = Path(os.environ["Q1"])
archive = Path(os.environ["D1_STORE"])
results = {}
for folder in sorted((root / "runs").glob("*")):
    snapshot = folder / "window-failure-vertices.csv"
    if not snapshot.exists():
        continue
    points = np.loadtxt(snapshot, delimiter=",", skiprows=1)
    cells = np.loadtxt(folder / "window-failure-cells.csv", delimiter=",", skiprows=1, dtype=int)
    stages = {}
    metadata = dict(line.split() for line in (folder / "window-failure.txt").read_text().splitlines())
    for index, name in enumerate(("reference", "incoming", "tapered", "repaired")):
        coordinates = points[:, 3 * index:3 * index + 3]
        edges = coordinates[cells[:, 1:]] - coordinates[cells[:, :1]]
        determinants = np.linalg.det(edges)
        bad = np.flatnonzero(determinants <= 0)
        stages[name] = dict(minimum=float(determinants.min()), inverted=len(bad),
                            cells=bad.tolist(),
                            centres=coordinates[cells[bad]].mean(axis=1).tolist())
        if name == "repaired":
            reference = points[:, :3]
            distance = reference[:, 0] - reference[:, 0].min()
            clearance = float(metadata["centre"]) - float(metadata["pitch"]) - coordinates[:, 0]
            movable = (distance > 0) & (distance <= float(metadata["buffer"])) & (clearance >= 1 + float(metadata["pitch"]))
            stages[name]["eligible_vertices"] = movable[cells[bad]].sum(axis=1).tolist()
    stages["metadata"] = metadata
    results[folder.name] = stages

assert "W7-PETSc_Window" in results, "Missing window failure snapshot"
for prefix in ("R-0.075", "R-0.05", "W7"):
    histories = []
    for program in ("PETSc_Baseline", "PETSc_Window"):
        status = (archive / "runs" / f"{prefix}-{program}" / "code").read_text().strip()
        assert status == ("1" if prefix == "W7" else "0"), (prefix, program, status)
        with (root / "runs" / f"{prefix}-{program}" / "history.csv").open() as stream:
            histories.append(list(csv.DictReader(stream)))
    assert len(histories[0]) == len(histories[1]), prefix
    for before, after in zip(*histories):
        assert all(before[key] == after[key] for key in before if key != "wall"), prefix
    results[prefix + "-neutrality"] = len(histories[0])
    last = histories[1][-1]
    results[prefix + "-endpoint"] = dict(time=float(last["time"]),
        brake_N=-float(last["ix"]) / float(last["time"]),
        lift_N=float(last["iz"]) / float(last["time"]))

placement = dict(samples=0, cpu_misses=0, pages=0, remote_pages=0)
verified = 0
for folder in sorted((root / "runs").glob("*")):
    for path in folder.iterdir():
        if path.is_file():
            copied = archive / "runs" / folder.name / path.name
            assert hashlib.sha256(path.read_bytes()).digest() == hashlib.sha256(copied.read_bytes()).digest(), path
            verified += 1
    samples = folder / "placement.jsonl"
    if samples.exists():
        for line in samples.read_text().splitlines():
            sample = json.loads(line)
            placement["samples"] += 1
            placement["cpu_misses"] += sample["cpu"] != sample["core"]
            for node, pages in sample["pages"].items():
                placement["pages"] += pages
                if int(node) != sample["node"]:
                    placement["remote_pages"] += pages
results["placement"] = placement
results["archive_verified_files"] = verified
output = json.dumps(results, indent=2)
(archive / "geometry.json").write_text(output + "\n")
print(output)
