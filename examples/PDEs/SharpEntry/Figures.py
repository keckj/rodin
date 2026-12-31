# Distributed under the Boost Software License, Version 1.0.
"""Static meridian sections and interval averages of the two rigid records."""

import csv
import pickle
from pathlib import Path
import numpy as np
from Flow import Entry, State, curve  # noqa: F401 - checkpoint class names
from Reduce import output

ink = "#172d44"
blue = "#224da5"
orange = "#b83c10"
grid = "#d1dce4"


def start(title, subtitle):
    return [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="510" viewBox="0 0 1060 510">',
        f"<title>{title}</title><desc>{subtitle}</desc>",
        '<rect width="1060" height="510" fill="white"/>',
        '<g font-family="Manrope,DejaVu Sans,sans-serif">',
        label(30, 37, title, 24, weight=700),
        label(30, 66, subtitle, 16),
    ]


def label(x, y, t, size=15, color=ink, anchor="start", weight=400):
    return (
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{weight}" '
        f'fill="{color}" font-size="{size}">{t}</text>'
    )


def path(p, color, width=2, fill="none", dash=""):
    if len(p) == 2 and p[0][1] == p[1][1] and not dash:
        x, y = p[0]
        return f'<rect x="{x}" y="{y - width / 2}" width="{p[1][0] - x}" height="{width}" fill="{color}"/>'
    coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in p)
    return (
        f'<path d="M {coords}" fill="{fill}" stroke="{color}" stroke-width="{width}" '
        f'stroke-linejoin="round" {dash}/>'
    )


def save(name):
    (output / name).write_text("\n".join(page + ["</g></svg>"]))


page = start(
    "Force over the first radius of free entry",
    "Hemisphere with cylindrical continuation   ·   Mean upward force divided by ½ρπR²U²   ·   Initial speed U",
)
pairs = list(csv.DictReader((output / "z2-law.csv").open()))
for j, speed in enumerate("64"):
    x0 = 78 + 505 * j

    def pos(t, z):
        return x0 + 423 * t, 429 - 253 * z

    page.append(label(x0, 116, speed + " m/s", 20, weight=700))
    for k in range(6):
        x, y = pos(k / 5, k / 5)
        page.append(path([(x0, y), (x0 + 423, y)], grid, 1))
        page.append(label(x0 - 10, y + 5, f"{k / 5:g}", 14, anchor="end"))
        page.append(label(x, 451, f"{k / 5:g}", 14, anchor="middle"))
    page.append(label(x0 + 211, 487, "Time in Ut/R", 16, anchor="middle"))
    data = [
        r
        for r in pairs
        if r["motion"] == speed + "1" and r["shape"] == "cylinder" and r["quantity"].startswith("L")
    ]
    for series, name, x, color in [
        ("measurement", "Measured", 340, ink),
        ("released", "Released", 232, orange),
        ("attached", "Attached", 122, blue),
    ]:
        page.append(label(x0 + x, 116, name, 15, color, weight=700))
        for i, r in enumerate(data):
            y = float(r[series])
            if series == "measurement":
                x1, y1 = pos((i + 0.5) / 5, y)
                page.append(
                    path(
                        [(x1 - 6, y1), (x1, y1 - 6), (x1 + 6, y1), (x1, y1 + 6), (x1 - 6, y1)],
                        ink,
                        1,
                        ink,
                    )
                )
            else:
                startX = i / 5 + (0.012 if series == "attached" else 0.103)
                page.append(path([pos(startX, y), pos(startX + 0.085, y)], color, 6))
save("z2-force.svg")

page = start(
    "Where the water leaves the nose",
    "Free 6 m/s at Ut/R = 1   ·   Meridian on the right of the axis   ·   Common scale in radii",
)
for j, (stage, law, name) in enumerate(
    [("radiusA", "cylinder", "Attached"), ("retryA", "released", "Released")]
):
    with (Path("runs", stage, f"{stage}-61-0.025-{law}", "state-end")).open("rb") as stream:
        flow = pickle.load(stream)
    f = flow.state.f[:, :2]
    k = np.nonzero(f[:, 0] > 2.72)[0][0]
    f = np.vstack((f[:k], [2.72, np.interp(2.72, f[k - 1 : k + 1, 0], f[k - 1 : k + 1, 1])]))
    wet = curve(np.linspace(0, np.pi / 2, 120), flow.state.d, True)
    dry = flow.state.inner
    body = np.vstack((wet, [1, 0.965], [0, 0.965], wet[0]))
    x0, y0 = 55 + 515 * j, 285

    def screen(coords):
        return [(x0 + 162 * r, y0 - 162 * z) for r, z in coords]

    page.append(label(x0, 111, name, 20, blue if j == 0 else orange, weight=700))
    flow.compute(flow.state)
    endpoint = flow.wall[-1, :2] if dry is None else dry[-1, :2]
    liquid = np.vstack(
        (
            flow.wall[:, :2],
            *([dry[:, :2]] if dry is not None else []),
            f,
            [2.72, -1.08],
            [0, -1.08],
            wet[0],
        )
    )
    page.append(path(screen(liquid), "none", 0, "#c7e7f2"))
    page.append(path(screen(body), ink, 1.6, "#e1e6eb"))
    page.append(path(screen([[0, 0], [2.72, 0]]), "#66778c", 1, dash='stroke-dasharray="5 5"'))
    page.append(path(screen(f), blue, 2.4))
    if dry is not None:
        page.append(path(screen(dry[:, :2]), blue, 2.4))
    page.append(path(screen(flow.wall[:, :2]), ink, 3))
    page.append(path(screen([endpoint, f[0]]), orange, 5))
    x, y = screen([endpoint])[0]
    page.append(path([(x + 5, y - 3), (x + 31, y - 25), (x + 64, y - 25)], orange, 1.5))
    page.append(label(x + 70, y - 20, "Spray cut", 15, orange))
    page.append(
        label(
            x0 + 220,
            488,
            "Water turns around the shoulder" if not j else "A gap opens above the contact line",
            15,
            ink,
            anchor="middle",
        )
    )
save("z2-surface.svg")
