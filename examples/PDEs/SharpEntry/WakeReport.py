# Distributed under the Boost Software License, Version 1.0.
"""Resolve force into positive and negative wall contributions at fixed contact."""

import os
from pathlib import Path

import numpy as np

os.environ["Z2"] = "."
from Reduce import history, write

rows, profiles = [], []
for run in sorted(
    p.parent for phase in ("steady", "reading") for p in Path("runs", phase).glob("*/code")
):
    h, radius, length, sigma, angle = map(float, (run / "args").read_text().split()[:5])
    x, w = (history(run / f) for f in ("history.csv", "wall.csv"))
    a, p, q = (w[k] for k in ("angle", "Cp", "q"))
    end = {k: v[-1] for k, v in x.items()}
    assert (run / "code").read_text() == "0"
    assert np.max(abs(p + q * q - 1 - sigma)) < 1e-12
    assert np.all(np.diff(a) > 0) and abs(sum(w["drag"]) - end["drag"]) < 1e-12
    assert abs(np.loadtxt(run / "rings.csv").sum() - end["drag"]) < 1e-12
    assert (
        abs(np.max(abs(np.loadtxt(run / "speed.csv") - np.sqrt(1 + sigma))) - end["peak"]) < 1e-12
    )
    # A separate trapezoidal integral uses only angle and wall speed.
    f = p * np.sin(2 * np.deg2rad(a))
    d = np.trapezoid(f, np.deg2rad(a))
    speedError = abs(np.loadtxt(run / "speed.csv") - np.sqrt(1 + sigma))
    for i in range(len(a)):
        profiles.append(dict(run=run.name, **{k: v[i] for k, v in w.items()}))
    e = abs(end["momentum"] - end["drag"])
    rows.append(
        dict(
            run=run.name,
            h=h,
            radius=radius,
            length=length,
            sigma=sigma,
            **end,
            drift=np.ptp(x["drag"][-5:]),
            peakPanel=np.argmax(speedError) // speedError.shape[1] + 1,
            wakePanels=len(speedError),
            peakInterior=speedError[1:-1].max(),
            fluxError=e,
            trap=d,
            trapError=d - end["drag"],
            CpNose=p[0],
            Cp45=np.interp(45, a, p),
            Cp60=np.interp(60, a, p),
            CpLast=p[-1],
            positive=end["drag"] - end["suction"],
            passSpeed=int(end["peak"] < 0.02),
            passPressure=int(p.min() > -0.02),
            passFlux=int(e < 0.01),
        )
    )
    if h == 0.005 or run.name.startswith("free"):
        print(
            run.name,
            *(
                round(rows[-1][k], 5)
                for k in [
                    "drag",
                    "momentum",
                    "peak",
                    "minCp",
                    "atMin",
                    "positive",
                    "suction",
                    "CpNose",
                    "Cp45",
                    "Cp60",
                    "CpLast",
                    "drift",
                ]
            ),
        )
write("z5-steady.csv", rows)
write("z5-wall.csv", profiles)
