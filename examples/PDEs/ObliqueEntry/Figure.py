# Distributed under the Boost Software License, Version 1.0.
"""Force and interface on the common segment, with the full impulse for scale."""

from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from plot_style import apply_style
from Report import root, out, read, shots, R, crossing, s2

apply_style()
plt.rcParams.update(
    {"svg.hashsalt": "z6", "font.size": 11, "axes.spines.right": False, "axes.spines.top": False}
)
ink, grey = "#142e44", "#425970"
blue, red = plt.get_cmap("turbo")([0.135, 0.865])
fig, panels = plt.subplots(3, 2, figsize=(13.5, 11.4), height_ratios=[1, 1, 0.97])
fig.subplots_adjust(left=0.085, right=0.97, top=0.835, bottom=0.103, hspace=0.61, wspace=0.21)
fig.text(
    0.033,
    0.949,
    "The fitted surface fails before the main load",
    fontsize=23,
    weight="bold",
    color=ink,
)
fig.text(
    0.033,
    0.906,
    "The shaded interval marks the attempted comparison. No fitted path sample passes both momentum and work tests.",
    fontsize=13,
    color=grey,
)
handles = [
    Line2D([], [], color=blue, lw=3, label="Brake"),
    Line2D([], [], color=red, lw=3, label="Lift"),
    Line2D([], [], color=ink, lw=2.2, label="S2 water"),
    Line2D([], [], color=ink, lw=2.2, ls="--", label="Fitted graph • diagnostic"),
]
fig.legend(handles=handles, ncol=4, loc="center left", bbox_to_anchor=(0.025, 0.872), fontsize=12)
for col, (case, u) in enumerate(shots.items()):
    one, two, three = panels[:, col]
    for ax in panels[:, col]:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#a2b8c5", alpha=0.45, lw=0.7)
        ax.tick_params(colors=grey)
    a = read(root / ("paired" + case) / "s3" / "history.csv")
    stop = a["t"][-2]
    plane, _, ref = crossing(case)
    path = case + ".csv"
    b = read(path)
    one.set_title(
        case + "    Saved S3 impulse to plane return", color=ink, weight="bold", loc="left", pad=9
    )
    one.axvspan(0, stop, facecolor="#b3c5d1", alpha=0.65)
    one.axvline(b["t"][np.argmin(b["z"])], ls=":", color=grey)
    one.text(0.50, 0.90, "Deepest point", transform=one.transAxes, color=grey, fontsize=10)
    factor = 1e6 * R**3 * u
    for key, color in [("B", blue), ("L", red)]:
        one.plot(b["t"], s2(path)[key] * factor, color=color, lw=2.35)
    one.set(
        xlim=(0, plane),
        ylim=(0, ref["B"] * factor * 1.14),
        ylabel="Impulse (mN s)",
        xlabel=r"Scaled time $Ut/R$",
    )
    two.set_title(
        case + "    Early force on the imposed path", color=ink, weight="bold", loc="left", pad=9
    )
    source = root / "diagonal" / (case + "-s3") / "history.csv"
    s = read(source)
    t = np.arange(11) / 10
    for key, color in [("B", blue), ("L", red)]:
        for clock, impulse, ls in [(a["t"], a[key], "--"), (s["t"], s2(source)[key], "-")]:
            means = np.diff(np.interp(t, clock, impulse, left=0)) * 1000 * R**2 * u**2 / 0.1
            two.plot(
                t[1:] - 0.05,
                means,
                lw=2.2,
                color=color,
                ls=ls,
                marker="o" if ls == "-" else None,
                ms=4,
            )
    two.set(xlim=(0, 1), ylim=(0, None), xlabel=r"Scaled time $Ut/R$", ylabel="Mean force (N)")
    three.set_title(
        case + r"    Symmetry plane at $Ut/R=1$", color=ink, weight="bold", loc="left", pad=9
    )
    d = np.interp(1, a["t"], a["d"])
    x = np.linspace(-0.9, 0.9, 601)
    three.fill_between(
        x, 1 - d - np.sqrt(1 - x * x), 0.3, color="#d7dee5", alpha=0.75, label="Sphere"
    )
    three.axhline(0, color=grey, lw=0.8, ls=":")
    for folder, label in [
        (source.parent, "S2 half fill"),
        (root / ("paired" + case) / "s3", "Fitted top"),
    ]:
        g = read(folder / "surface.csv")
        sel = (g["y"] == 0) & (g["t"] == 1)
        if label == "Fitted top":
            three.plot(g["x"][sel], g["z"][sel], ls="--", lw=2, color=red, label=label)
        else:
            three.scatter(g["x"][sel], g["z"][sel], s=15, color=blue, label=label, zorder=3)
    three.set(
        xlim=(-0.87, 0.85),
        ylim=(-0.115, 0.115),
        ylabel=r"Height $z/R$",
        xlabel=r"Position from centre $(x-X)/R$",
    )
    three.legend(ncol=3, loc="upper left", fontsize=9.5, handlelength=1.6, columnspacing=1.2)
fig.text(
    0.032,
    0.026,
    r"Early means span 0.1 in scaled time. The bottom panels expand height and show the free surface and wet wall together.",
    fontsize=11.5,
    color=grey,
)
fig.savefig(out / "z6-force.svg", metadata={"Date": None})
fig.savefig(out / "z6-preview.png", dpi=89, facecolor="white", transparent=False)
