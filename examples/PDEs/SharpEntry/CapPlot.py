# Distributed under the Boost Software License, Version 1.0.
"""Force and full-window errors for the cap."""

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
        "svg.hashsalt": "z4",
        "font.size": 11,
        "axes.titleweight": "bold",
        "axes.titlepad": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
ink = "#162f47"
muted = "#536579"
band = "#dce6ee"
blue, orange, purple = plt.get_cmap("turbo")([0.135, 0.865, 0.045])
fig, panels = plt.subplots(2, 2, figsize=(12, 8.35))
fig.subplots_adjust(left=0.075, bottom=0.115, right=0.965, top=0.798, wspace=0.21, hspace=0.46)
fig.text(0.032, 0.945, "Water entry of the 29.64 mm cap", weight="bold", size=21, color=ink)
fig.text(
    0.033,
    0.904,
    "Mean upward force coefficient over intervals of 0.2 in scaled time. Shading shows the test tolerances.",
    size=12,
    color=muted,
)


def rows(name):
    with open("out/z4-" + name + ".csv") as stream:
        return list(csv.DictReader(stream))


table = [o for o in rows("table") if o["measured"]]
water = [o for o in rows("water-fifths") if o["chart"] == "vertical"]
runs = [o for o in rows("water") if o["chart"] == "vertical"]
for i, (u, panel) in enumerate(zip((2, 4, 6), panels.flat)):
    sub = [o for o in table if int(o["U"]) == u]
    n = len(sub)
    x = np.arange(n) * 0.2 + 0.1
    observed = np.array([float(o["measured"]) for o in sub])
    computed = np.array([float(o["computed"]) for o in sub])
    limit = np.array([float(o["band"]) for o in sub])
    panel.set_title(f"{u} m/s", loc="left", color=ink, fontsize=15)
    panel.text(1, 1.05, f"{n} fifths", ha="right", color=muted, transform=panel.transAxes)
    panel.bar(x, 2 * limit, width=0.196, bottom=observed - limit, color=band, zorder=1)
    if i:
        for tag, color, style in [("h0.125us25", orange, "--"), ("finer", purple, ":")]:
            matching = [
                o for o in water if int(o["U"]) == u and o["tag"] == tag and o["law"] == "off"
            ]
            assert len(matching) == n
            if matching:
                panel.plot(
                    x,
                    [float(o["computed"]) for o in matching],
                    style,
                    lw=2.1,
                    color=color,
                    zorder=3,
                )
    panel.plot(x, computed, "-", color=blue, lw=2.25, zorder=4)
    panel.scatter(x, observed, color=ink, edgecolor="white", linewidth=0.65, s=33, zorder=5)
    panel.set_xlim(0, 0.2 * n)
    panel.set_xticks(np.unique(np.r_[np.arange(0, n + 1, 1 if n < 12 else 2), n]) * 0.2)
    panel.set_ylim(0.135, 1.26)
    panel.set_yticks([0.2, 0.4, 0.6, 0.8, 1, 1.2])
    panel.grid(axis="y", alpha=0.32, linewidth=0.7)
    panel.set_axisbelow(True)
    panel.set_xlabel(r"Entry time $Ut/R$", labelpad=4)
    panel.set_ylabel(r"$2F/(\rho\pi R^2 U^2)$", fontsize=13, labelpad=2)
fig.legend(
    handles=[
        Line2D([], [], marker="o", linestyle="none", color=ink, label="Measured"),
        Line2D([], [], color=blue, lw=2.25, label="Pinned edge"),
        Line2D([], [], ls="--", color=orange, lw=2.1, label=r"S2   $0.125R$"),
        Line2D([], [], ls=":", color=purple, lw=2.1, label=r"S2   $R/30$"),
        Patch(facecolor=band, label="Allowed"),
    ],
    bbox_to_anchor=(0.018, 0.891),
    loc="upper left",
    ncol=5,
    columnspacing=2.5,
    handletextpad=0.6,
    fontsize=11.5,
)
ax = panels[1, 1]
ax.set_title("S2 error over the full record", loc="left", color=ink, fontsize=15)
ax.axhspan(-15, 15, color=band, zorder=0)
ax.axhline(0, color=muted, lw=0.8)
ax.axhline(15, color=muted, lw=0.9)
ax.text(4.55, 15.7, "+15%", ha="right", color=muted, size=9)
tags = ["h0.125us25", "h0.1us25", "softFine", "steel", "finer"]
for j, (u, color) in enumerate(((4, blue), (6, orange))):
    for k, tag in enumerate(tags):
        v = [100 * float(o["dataFullRel"]) for o in runs if int(o["U"]) == u and o["tag"] == tag]
        assert len(v) == 4
        if v:
            x = k + (-0.12 if j == 0 else 0.12)
            ax.plot([x, x], [min(v), max(v)], lw=1.6, color=color)
            ax.scatter(
                [x] * len(v),
                v,
                marker="o" if not j else "s",
                color=color,
                s=19,
                zorder=4,
                label=f"{u} m/s" if k == 0 else None,
            )
ax.legend(loc="upper right", bbox_to_anchor=(1, 0.76), fontsize=10)
ax.set_xlim(-0.48, 4.52)
ax.set_xticks(range(len(tags)), [".125", ".100", ".050", ".040", "1/30"])
ax.set_ylim(-7, 19)
ax.set_yticks([-5, 0, 5, 10, 15])
ax.set_ylabel("Mean error (%)")
ax.set_xlabel(r"Water pitch $h/R$")
fig.text(
    0.033,
    0.025,
    "S2 curves forbid net tension (off). Ranges cover all four film laws. Step is 25 µs down to .05 R, then .010 and .005 in scaled time.",
    size=10.4,
    color=muted,
)
fig.savefig("out/z4-force.svg", metadata={"Date": None, "Title": "Force on the rigid cap"})
svg = Path("out/z4-force.svg")
svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
fig.savefig("z4-preview.png", dpi=100, facecolor="white", transparent=False)
