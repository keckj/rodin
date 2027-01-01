# A fitted water sheet on entry

[Result](z7-final.md) · [Validation](z7-gates.md) · [Method and archive replay](z7-methods.md) · [Failure analysis](z7-details.md)

The vertical benchmark passes. Read the oblique runs as diagnostics. A free rear edge where the annular outlet ends is still missing.

Element.cpp generates Element.txt with Rodin H1 elements. With Python, NumPy, SciPy and Triangle installed, run a single vertical case from this directory on a compute host. Use a fresh working directory because a saved calculation writes its state there.

```bash
export Q1=$PWD PYTHONPATH=$PWD OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
cd "$work"
mkdir out
python3 "$Q1/Check.py"
python3 "$Q1/Sheet.py" Z2 --pitch .05 --sectors 4 > vertical.csv
```

The last L should give 2L/(πτ) close to .94081 at τ = .2. Z4 also needs the archived cap.csv in Q1. Use the original batch sources in histories.tar.gz for exact repeats. The launcher records the original reservation and staging. Restore.sh uses a fresh directory on another allocated Kraken CPU node.
