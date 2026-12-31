# Distributed under the Boost Software License, Version 1.0.
"""Seal the job-specific archive after comparing every run to node-local scratch."""
from hashlib import file_digest
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy
import scipy
import triangle

root = Path(os.environ["Z2"])
q1 = Path(os.environ["Q1"])
inputs = root / "inputs"
example = root / "examples/PDEs/SharpEntry"


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def verify():
    hashes = (root / "SHA256SUMS").read_text().splitlines()
    for line in hashes:
        expected, name = line.split("  ", 1)
        if digest(root / name) != expected:
            raise OSError(name)
    print("Verified", len(hashes), "archive files")


if __name__ == "__main__":
    if "--verify" in sys.argv:
        verify()
        sys.exit()
    count = 0
    for path in sorted(Path("runs").rglob("*")):
        if path.is_file():
            if digest(path) != digest(root / path):
                raise OSError(path)
            count += 1
    print("Compared", count, "files with local runs")
    for pattern in ("*.cpp", "*.sh", "*.py"):
        for path in example.glob(pattern):
            shutil.copy2(path, inputs)
    for path in Path("code").glob("z2-*"):
        if path.suffix == ".md":
            shutil.copy2(path, root / "out" / path.name)
        elif digest(path) != digest(root / "out" / path.name):
            raise OSError(path)
    for name in ("Link.sh", "placement.py", "Element.txt", "unit-again.txt", "Reference.txt"):
        shutil.copy2(name, inputs)
    for path in Path("r1-ref").glob("*.csv"):
        shutil.copy2(path, inputs)
    for name in ("flags.make", "link.txt"):
        shutil.copy2(q1 / "build/examples/PDEs/CMakeFiles/AxisEntry.dir" / name, inputs)
    for path in Path(".").glob("*-0.*"):
        if path.is_file():
            (inputs / "pilots").mkdir(exist_ok=True)
            shutil.copy2(path, inputs / "pilots")
    (inputs / "versions.txt").write_text(
        f"{sys.version}\nnumpy {numpy.__version__}\nscipy {scipy.__version__}\n"
        f"triangle {triangle.__version__}\n"
        + subprocess.check_output(["g++", "--version"], text=True)
    )
    manifest = root / "SHA256SUMS"
    paths = [root / name for name in ("out", "inputs", "logs", "deps", "runs")] + [example]
    with manifest.open("w") as stream:
        for directory in paths:
            for path in sorted(directory.rglob("*")):
                if path.is_file():
                    print(f"{digest(path)}  {path.relative_to(root)}", file=stream)
    verify()
