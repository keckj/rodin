# Distributed under the Boost Software License, Version 1.0.
"""Static Z3 plots. Coordinates are plotted directly from the scored tables."""

from pathlib import Path
import csv
from html import escape
from math import isfinite

ink, muted, grid, blue, orange, band = (
    "#172d43",
    "#425c72",
    "#dbe4ec",
    "#2356b6",
    "#c34113",
    "#dce6ed",
)
paper = "#ffffff"


def data(key):
    return list(csv.DictReader(open("out/z3-" + key + ".csv")))


class Plot:
    def __init__(self, title, subtitle, height):
        self.body = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="{height}" viewBox="0 0 1120 {height}" role="img"><title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
            '<rect width="100%" height="100%" fill="white"/>',
            '<g font-family="Manrope, DejaVu Sans, sans-serif">',
        ]
        self.text(42, 45, title, 27, True)
        self.text(42, 74, subtitle, 16, color=muted)

    def text(self, x, y, label, size=14, bold=False, anchor="start", color=ink):
        self.body.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}">{escape(str(label))}</text>'
        )

    def line(self, x, y, X, Y, color=grid, w=1):
        self.body.append(
            f'<path d="M{x:.2f} {y:.2f} L{X:.2f} {Y:.2f}" fill="none" stroke="{color}" stroke-width="{w}"/>'
        )

    def path(self, points, color, w=2, fill="none", dash=""):
        points = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        if points:
            self.body.append(
                f'<polyline points="{points}" stroke="{color}" stroke-width="{w}" stroke-linejoin="round" fill="{fill}" stroke-dasharray="{dash or "none"}"/>'
            )

    def dot(self, x, y, c=ink, open_mark=False):
        self.body.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.6" fill="{paper if open_mark else c}" stroke="{c}" stroke-width="1.5"/>'
        )

    def legend(self, labels):
        for i, (name, c) in enumerate(zip(labels, (ink, blue, orange, band))):
            x = 44 + i * 258
            if i == 0:
                self.dot(x + 14, 108)
            else:
                self.line(x, 108, x + 28, 108, c, 4 if i < 3 else 13)
            self.text(x + 38, 113, name, 15, True)

    def axes(self, left, top, w, h, xt, yt, xlo=0, ylo=0):
        def x(a):
            return left + w * (a - xlo) / (xt[-1] - xlo)

        def y(b):
            return top + h * (yt[-1] - b) / (yt[-1] - ylo)

        for t in xt:
            self.line(x(t), top, x(t), top + h)
            self.text(x(t), top + h + 21, f"{t:g}", 13, anchor="middle", color=muted)
        for t in yt:
            self.line(left, y(t), left + w, y(t))
            self.text(left - 10, y(t) + 5, f"{t:g}", 13, anchor="end", color=muted)
        return x, y

    def save(self, key):
        Path(f"out/z3-{key}.svg").write_text("\n".join(self.body + ["</g></svg>", ""]))


def force():
    p = Plot(
        "Water entry at five speeds",
        "Mean upward force coefficient L over intervals of 0.2 in τ = Ut/R. The shaded bars show the Z2 test allowance.",
        864,
    )
    p.legend(["Measured", "Attached", "Released", "Test allowance"])
    rows = data("table")
    for j in range(6):
        left = 80 + 537 * (j % 2)
        top = 172 + 217 * (j // 2)
        gravity = j == 5
        p.text(
            left,
            top - 16,
            "Gravity contribution to fifth 5" if gravity else f"{j + 2} m/s",
            17,
            True,
        )
        if gravity:
            x, y = p.axes(left, top, 448, 148, [2, 3, 4, 5, 6], [0, 0.03, 0.06, 0.09, 0.12], 2)
            for law, c in zip("RA", (orange, blue)):
                pts = [
                    (x(int(r["U"])), y(float(r["gravity"])))
                    for r in rows
                    if r["law"] == law and r["bin"] == "5"
                ]
                p.path(pts, c, 2.4, dash="6 4" if law == "R" else "")
                for X, Y in pts:
                    p.dot(X, Y, c, law == "R")
            p.text(left + 180, top + 44, "L(g) − L(0)", 14, color=muted)
            p.text(left + 380, top + 19, "U in m/s", 13, color=muted)
            continue
        x, y = p.axes(
            left, top, 448, 148, [0, 0.4, 0.8, 1.2, 1.6, 2], [0, 0.25, 0.5, 0.75, 1, 1.25]
        )
        for r in rows:
            if r["U"] != str(j + 2) or not r["bin"].isdigit() or r["law"] != "R":
                continue
            t = (int(r["bin"]) - 0.5) / 5
            if r["measured"]:
                m, b = float(r["measured"]), float(r["band"])
                p.line(x(t), y(m - b), x(t), y(min(1.25, m + b)), band, 26)
                p.dot(x(t), y(m))
        for law, c, offset in [("R", orange, 0.045), ("A", blue, -0.045)]:
            for r in rows:
                if r["U"] != str(j + 2) or not r["bin"].isdigit() or r["law"] != law:
                    continue
                t = (int(r["bin"]) - 0.5) / 5 + offset
                v = float(r["computed"])
                p.line(x(t - 0.027), y(v), x(t + 0.027), y(v), c, 3.8)
                if r["missing"]:
                    p.dot(x(t), y(v), c, True)
        p.text(left + 426, top + 20, "τ", 16, True, color=muted)
    p.text(
        42,
        817,
        "Symbols are offset within each interval. Open bars lack a full control set. The attached grid folds before τ = 1.2.",
        14,
    )
    p.text(
        42,
        842,
        "The gravity panel subtracts a free-entry calculation with gravity off in both body and liquid. No forced releases are shown.",
        14,
    )
    p.save("force")


def surface():
    p = Plot(
        "What the camera sees at 4 m/s",
        "Apparent edge and calculated surfaces in pixels. Above the pool, one radius spans 81.27 px. Below it spans 90.51 px.",
        831,
    )
    p.legend(["Film", "Attached", "Released", "Optical sweep"])
    profiles = data("profile")
    rise = data("rise")
    for j, n in enumerate([230, 250, 273]):
        left = 75 + j * 357
        row = next(r for r in rise if int(r["frame"]) == n)
        p.text(left, 164, f"Frame {n}   ·   τ = {float(row['t']):.3f}", 17, True)
        x, y = p.axes(left, 184, 287, 253, [0, 10, 20, 30], [16, 21, 26, 31, 36, 41, 46], 0, 16)
        pts = [r for r in profiles if int(r["frame"]) == n]
        p.text(left, 481, "Radius beyond wall (px)", 14, color=muted)
        p.text(left + 281, 203, "Height (px)", 13, anchor="end", color=muted)
        # Plot only the connected flank below the spray rim.
        pts = [r for r in pts if int(r["h"]) <= min(46, float(row["low"]) - 15)]
        for k, c in [("A", blue), ("R", orange)]:
            curve = [(x(float(r[k])), y(int(r["h"]))) for r in pts if isfinite(float(r[k]))]
            p.path(curve, c, 3)
        for r in pts[::2]:
            Y = y(int(r["h"]))
            p.line(x(max(0, float(r["low"]))), Y, x(min(30, float(r["high"]))), Y, band, 5)
            p.dot(x(float(r["excess"])), Y)
    p.text(76, 538, "Visible spray and retained height (px)", 17, True)
    x, y = p.axes(76, 560, 436, 158, [0.2, 0.4, 0.6, 0.8, 1], [0, 30, 60, 90, 120], 0.2)
    for k, c in [("ARise", blue), ("RRise", orange)]:
        p.path([(x(float(r["t"])), y(float(r[k]))) for r in rise if r["seen"] == "12"], c, 3)
    for r in rise:
        if r["seen"] != "12":
            continue
        X = x(float(r["t"]))
        p.line(X, y(float(r["low"])), X, y(float(r["high"])), band, 7)
        p.dot(X, y(float(r["rise"])))
    p.text(293, 765, "τ", 16, True)
    p.text(631, 538, "Underwater excess at frame 273 (px)", 17, True)
    x, y = p.axes(631, 560, 438, 158, [60, 65, 70, 75, 80], [-1, 0, 1, 2, 3], 60, -1)
    gap = [r for r in data("gap") if r["n"] == "273" and float(r["theta"]) <= 80]
    for k, c in [("Apx", blue), ("Rpx", orange)]:
        p.path([(x(float(r["theta"])), y(float(r[k]))) for r in gap], c, 3)
    for r in gap:
        p.dot(x(float(r["theta"])), y(float(r["observed"])))
    p.text(850, 765, "Angle from pole (degrees)", 14, anchor="middle", color=muted)
    p.text(
        42,
        799,
        "Top panels show horizontal excess at each height. The released profile includes the air gap. Curves stop where both snapshots still cover the row.",
        14,
    )
    p.text(
        42,
        820,
        "Spray can extend beyond the cut. In the lower right, 75° and 80° lie near the refracting strip. Bars show sensitivity to edge detection.",
        13,
        color=muted,
    )
    p.save("surface")


if __name__ == "__main__":
    force()
    surface()
