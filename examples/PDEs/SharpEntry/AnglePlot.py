# Distributed under the Boost Software License, Version 1.0.
"""Force per measured fifth with two distinct sources of variation."""

import csv
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from plot_style import apply_style

apply_style()
plt.rcParams.update(
    {
        "svg.hashsalt": "z5",
        "font.size": 11,
        "axes.titleweight": "bold",
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
ink, grey, shade = "#162f47", "#4b637d", "#e2e8ef"
blue, red = plt.get_cmap("turbo")([0.135, 0.865])
with Path("out/z5-table.csv").open() as f:
    data = {
        (int(r["U"]), r["law"], int(r["bin"])): r for r in csv.DictReader(f) if r["bin"].isdigit()
    }
fig, axs = plt.subplots(2, 3, figsize=(14, 8.5))
fig.subplots_adjust(left=0.063, bottom=0.15, top=0.771, right=0.975, hspace=0.47, wspace=0.22)
fig.text(0.032, 0.934, "Water entry of the 22.23 mm hemisphere", size=22, weight="bold", color=ink)
fig.text(
    0.033,
    0.889,
    "Mean upward force in each fifth of scaled time. The last panel enlarges the late force at 4 m/s.",
    size=13,
    color=grey,
)
handles = [
    Line2D([], [], color=ink, marker="o", label="Measured", lw=1.5),
    Patch(facecolor=shade, label="Force tolerance"),
    Line2D([], [], color=blue, marker="s", label="Measured-angle rule", lw=2),
    Line2D([], [], color=blue, alpha=0.5, lw=5, label="Range for ±3°"),
    Line2D([], [], color=red, marker="^", ls="--", label="Shear rule", lw=1.7),
]
fig.legend(handles=handles, ncol=5, loc="center left", bbox_to_anchor=(0.025, 0.836), fontsize=12)
for i, (panel, u) in enumerate(zip(axs.flat, [2, 3, 4, 5, 6, 4], strict=True)):
    detail = i == 5
    k = np.array(
        sorted(b for v, law, b in data if u == v and law == "M" and (not detail or b >= 5))
    )
    x = (k - 0.5) / 5

    def series(field, law="M", k=k, u=u):
        return np.array([float(data.get((u, law, b), {}).get(field) or np.nan) for b in k])

    ref = series("measured")
    tol = series("tolerance")
    central = series("computed")
    low, high = series("minimum"), series("maximum")
    shear = series("computed", "T")
    panel.set_axisbelow(True)
    panel.grid(axis="y", color="#becbd9", lw=0.6, alpha=0.65)
    panel.bar(x, 2 * tol, bottom=ref - tol, width=0.19, color=shade, zorder=1)
    panel.vlines(x, low, high, color=blue, lw=5, alpha=0.5, zorder=2)
    panel.plot(x, ref, color=ink, marker="o", ms=5, lw=1.6, zorder=3)
    panel.plot(x, shear, color=red, marker="^", ms=6, lw=1.7, ls="--", zorder=4)
    panel.plot(x, central, color=blue, marker="s", ms=5, lw=1.8, zorder=5)
    panel.set_title(
        f"{u} m/s" + ("    Late force" if detail else ""),
        fontsize=15,
        loc="left",
        pad=11,
        color=ink,
    )
    if not detail:
        count = sum(data[u, "M", b]["point"] == "pass" for b in k)
        panel.text(
            1,
            1.055,
            f"{count}/{len(k)} within tolerance",
            transform=panel.transAxes,
            ha="right",
            color=grey,
            fontsize=10,
        )
        panel.set(
            xlim=(0, 2.2),
            ylim=(0, 1.26),
            xticks=np.arange(0, 2.21, 0.4),
            yticks=np.arange(0, 1.21, 0.3),
        )
    else:
        panel.set(
            xlim=(0.8, 2.2),
            ylim=(0, 0.35),
            xticks=np.arange(0.8, 2.21, 0.2),
            yticks=np.arange(0, 0.31, 0.1),
        )
    if i % 3 == 0:
        panel.set_ylabel(r"Force coefficient $L$", size=12)
    panel.tick_params(length=3, color=grey, labelcolor=grey)
fig.text(
    0.5,
    0.086,
    r"Scaled time $Ut/R$   ·   Each point lies at the interval midpoint",
    ha="center",
    size=12,
    color=ink,
)
fig.text(
    0.5,
    0.029,
    "The shear runs lose a valid mesh shortly after 1. Counts use the central angle before numerical uncertainty checks.",
    ha="center",
    size=11,
    color=grey,
)
fig.savefig(
    "out/z5-force.svg", metadata={"Date": None, "Title": "Measured and computed water entry force"}
)
if Path("preview").exists():
    fig.savefig("out/z5-preview.png", dpi=94, transparent=False, facecolor="white")
