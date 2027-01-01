# Distributed under the Boost Software License, Version 1.0.
"""Force, topological limits and the disjoint energy comparisons."""

from pathlib import Path
import csv
import numpy as np
from matplotlib import pyplot as plt
from plot_style import apply_style
from Reduce import read_run

apply_style()
plt.rcParams.update(
    {"svg.hashsalt": "z7", "font.size": 11, "axes.spines.right": False, "axes.spines.top": False}
)
ink, grey, grid = "#142e44", "#425970", "#adc1ce"
blue, red, cyan, gold = plt.get_cmap("turbo")([0.135, 0.865, 0.305, 0.65])
fig, panels = plt.subplots(3, 2, figsize=(13.6, 11.8))
fig.subplots_adjust(left=0.086, right=0.962, bottom=0.092, top=0.843, wspace=0.265, hspace=0.635)
fig.text(
    0.035,
    0.945,
    "The rear sheet separates during oblique entry",
    weight="bold",
    fontsize=23,
    color=ink,
)
fig.text(
    0.035,
    0.904,
    "Both vertical checks pass. The oblique tests lose their rear boundary before the target depth of 0.4 R.",
    fontsize=13,
    color=grey,
)


def panel(i, title, x, y):
    ax = panels.flat[i]
    ax.set_title(title, loc="left", weight="bold", color=ink, fontsize=13, pad=10)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=grid, alpha=0.45, lw=0.7)
    ax.tick_params(colors=grey, labelsize=10)
    ax.set_xlabel(x, color=grey, fontsize=10.5)
    ax.set_ylabel(y, color=grey, fontsize=10.5)
    return ax


def data(phase, name):
    return read_run(Path("runs", phase, name))


ax = panel(
    0,
    "Vertical entry follows the reference loads",
    "Time × incident speed / radius",
    "Mean lift coefficient",
)
for k, ref, c in [("Z2", 0.9381, blue), ("Z4", 0.9204, red)]:
    a = data("vertical", k + "-0.05-0.58")
    ax.plot(a["t"], 2 * a["L"] / a["t"] / np.pi, lw=2.3, color=c, label=k + "   h = 0.05")
    ax.plot(0.2, ref, ls="none", marker="o", mfc="white", mec=c, mew=1.6, ms=6)
ax.set(xlim=(0, 0.209), ylim=(0.25, 1.02))
ax.text(0.193, 0.61, "Circles mark the\nreference endpoints", ha="right", color=grey, fontsize=10)
ax.legend(loc="lower right", fontsize=10)
ax = panel(1, "E1 lift is close to the lower limit", "Depth / radius", "Mean force (N)")
for run, c, ls, label in [("base", ink, "-", "Lift"), ("base", blue, "-", "Brake")]:
    a = data("opened", run)
    k = "L" if label == "Lift" else "B"
    ax.plot(a["t"], 1.225 * a[k] / a["t"], color=c, lw=2.4, ls=ls, label=label)
    ax.plot(0.03, 1.225 * a[k][-1] / 0.03, "o", color=c, ms=5)
ax.axhline(1.176, color=red, lw=1.4, ls="--")
ax.text(0.0055, 1.208, "Lift floor at 10.5 μs", color=red, fontsize=10)
ax.set(xlim=(0.0045, 0.0307), ylim=(-0.02, 1.36), xticks=np.arange(1, 7) * 0.005)
ax.legend(loc="center right", fontsize=10)
ax = panel(
    2,
    "A dry patch starts inside the rear contact",
    "Wall angle from the pole (rad)",
    "Pressure / normal dynamic scale",
)
for name, c, ls in [("base", blue, "-"), ("fine", ink, "--")]:
    path = sorted(Path("runs/match", name).glob("surface*.npz"))[-1]
    a = np.load(path)
    x = a["theta"][-1, 1::2]
    p = a["p"][-1]
    ax.plot(x, p, color=c, ls=ls, lw=1.9, label="h = " + ("0.06" if name == "base" else "0.05"))
    ax.scatter(x[p < 0], p[p < 0], color=red, s=21, zorder=4)
ax.axhline(0, color=grey, lw=0.8)
ax.set(xlim=(0.14, 0.303), ylim=(-0.09, 1.64))
ax.text(0.143, 0.97, "Depth 0.0296 R", color=grey, fontsize=10)
ax.annotate(
    "Tension",
    xy=(0.218, -0.01),
    xytext=(0.195, 0.47),
    arrowprops=dict(arrowstyle="->", color=red),
    fontsize=10,
    color=red,
)
ax.legend(loc="upper left", fontsize=9.5)
ax = panel(
    3,
    "Both faces of the rear sheet move off the wall",
    "Angle relative to cut (mrad)",
    "Distance from sphere (0.001 R)",
)
a = np.load("runs/lip/base/surface-003910.npz")
adepth = float(a["t"])


def axes(f):
    r, z = f[:, :2].T
    return (np.arctan2(r, 1 - adepth - z) - a["theta"][-1, -1]) * 1000, (
        np.hypot(r, 1 - adepth - z) - 1
    ) * 1000


x, g = axes(a["wall"][-1])
xx, gg = axes(a["f"][-1])
ax.plot(x, g, lw=2, color=blue, label="Inner face")
ax.plot(xx, gg, lw=2, color=ink, label="Outer face")
ax.plot([0, 0], [g[-1], gg[0]], color=red, lw=2.8, label="Cut")
ax.axhline(0, color=grey, lw=1)
ax.set(xlim=(-13, 9), ylim=(-0.4, 13.2))
ax.text(-12.4, 6.3, "Depth %.4f R\nDiagnostic" % adepth, fontsize=10, color=grey)
ax.legend(loc="upper left", fontsize=9.5)
ax = panel(
    4, "Early E1 export and S2 loss are comparable", "Depth / radius", "Energy since 0.005 R (μJ)"
)
records = list(csv.DictReader(open("out/z7-paired.csv")))
rows = [
    r
    for r in records
    if r["phase"] == "match"
    and r["run"] == "fine"
    and "02500-0.001" in r["source"]
    and float(r["end"]) <= 0.028
]
for k, c, label, m in [
    ("jet", blue, "Sharp sheet export", "o"),
    ("loss", red, "S2 projection + mixing", "s"),
]:
    ax.plot(
        [0.005] + [float(r["end"]) for r in rows],
        [0] + [1.0e6 * float(r[k]) for r in rows],
        marker=m,
        mfc="white",
        mew=1.4,
        ms=5,
        color=c,
        lw=1.9,
        label=label,
    )
ax.set(xlim=(0.0045, 0.029), ylim=(-2, 75), xticks=[0.005, 0.01, 0.015, 0.02, 0.025, 0.028])
ax.legend(loc="upper left", fontsize=9.5)
ax = panel(
    5, "Steel paths have only the saved S2 accounts", "Share of work through plane return (%)", ""
)
rows = [r for r in csv.DictReader(open("out/z7-energy.csv")) if r["window"] == "return"]
left = np.zeros(2)
for k, c, label in [
    ("mixing", blue, "Mixing"),
    ("projection", red, "Projection"),
    ("ports", cyan, "Ports"),
    ("energy", gold, "Stored"),
]:
    v = np.array([100 * float(r[k + "Share"]) for r in rows])
    ax.barh([1, 0], v, left=left, height=0.49, color=c, label=label)
    if k in ["mixing", "ports"]:
        for x, y, z in zip(left + v / 2, [1, 0], v):
            ax.text(
                x,
                y,
                f"{z:.1f}%",
                color="white" if k == "mixing" else ink,
                ha="center",
                va="center",
                weight="bold",
                fontsize=11,
            )
    left += v
ax.set(yticks=[0, 1], yticklabels=["W4", "W2"], xlim=(0, 100), ylim=(-0.58, 2.1))
ax.grid(False)
ax.legend(loc="upper left", fontsize=9.5, ncol=4, handlelength=1.1, columnspacing=1.1)
fig.text(
    0.035,
    0.024,
    "E1 pressure and energy use matched zero-gravity runs. The steel paths have zero validated sharp impulse coverage.",
    fontsize=11,
    color=grey,
)
fig.savefig("out/z7-force.svg", metadata={"Date": None}, transparent=True)
fig.savefig("z7-preview.png", dpi=88, facecolor="white", transparent=False)
