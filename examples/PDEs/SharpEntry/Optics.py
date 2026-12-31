# Distributed under the Boost Software License, Version 1.0.
"""Independent photometry on decoded Movie 2 frames. Pixel centres start at zero."""

from pathlib import Path
import numpy as np
from Records import save

levels = (0.35, 0.5, 0.65)
frames = sorted(
    set(range(0, 281, 5))
    | {273}
    | set(range(148, 176))
    | set(range(320, 721, 40))
    | {int(f.stem[1:]) for f in Path("film").glob("g*.pgm")}
)
images = {}
for i in frames:
    for label in "vgf":
        p = Path("film") / f"{label}{i}.pgm"
        if p.exists():
            buf = p.read_bytes()
            assert buf[:16] == b"P5\n504 1280\n255\n"
            images[i] = np.frombuffer(buf[16:], dtype=np.uint8).reshape(1280, 504)
            break


def edge(x, thresh):
    # First outward crossing of the dark body, with linear subpixel position.
    hits = np.where(x > thresh)[0]
    if not len(hits) or hits[0] == 0:
        return np.nan
    i = hits[0]
    return i - 1 + (float(thresh) - x[i - 1]) / (int(x[i]) - int(x[i - 1]))


def sides(n, y, f=0.5):
    m = images[n]

    def at(j):
        a = m[j]
        b = np.r_[a[5:40], a[-40:-5]].mean()
        return np.array([202 - edge(a[202::-1], b * f), 282 + edge(a[282:], b * f)])

    j = int(y)
    return (j + 1 - y) * at(j) + (y - j) * at(j + 1)


def radii(n, y, f):
    left, r = sides(n, y, f)
    return (r - left) / 2


def pole(n, f=0.5):
    m = images[n]
    # Search up from the base, or from the unobstructed strip before impact.
    c = m[:, 240:245].mean(axis=1)
    if n <= 135:
        return 420 + edge(c[420:633], f * c[590 + int(n * 0.25) : 630].max())
    k = np.where(c[660:] <= f * c[-60])[0]
    if not len(k):
        return np.nan
    i = 660 + k[-1]
    return i + (f * c[-60] - c[i]) / (c[i + 1] - c[i])


def top(n, f=0.5):
    c = images[n][:, 240:245].mean(axis=1)
    i = np.where(c < 60)[0][0]
    return i + 8 - edge(c[i + 8 :: -1], f * images[n][i, 20:60].mean())


def trend(ns, fn):
    return np.polyfit(ns, [fn(n) for n in ns], 1)


def width(n, ys, f):
    return np.median([radii(n, y, f) for y in ys])


def calibrate(f):
    m = images[0]
    strip = m[625:666, 15:480].mean(axis=1)
    a = np.maximum(0, np.linspace(strip[0], strip[-1], len(strip)) - strip)
    y0 = a @ np.arange(625, 666) / a.sum()
    dry = range(5, 136, 5)
    air = np.median([width(n, range(300, 450, 4), f) for n in dry])
    wet = np.median(
        [width(n, range(685, int(pole(n, f) - 108), 3), f) for n in range(440, 721, 40)]
    )
    early = trend(dry, lambda n: pole(n, f))
    fall = np.polyfit(np.array(list(dry)) - 160, [pole(n, f) for n in dry], 2)
    sub = trend(range(195, 281, 5), lambda n: pole(n, f))
    late = range(320, 601, 40)
    v = trend(late, lambda n: pole(n, f))[0]
    u = trend(late, lambda n: top(n, f))[0]
    return dict(
        level=f,
        air=air,
        wet=wet,
        line=y0,
        dryRate=early[0],
        dryOrigin=(y0 - early[1]) / early[0],
        quadOrigin=160 + min(np.roots(fall - [0, 0, y0]), key=abs).real,
        quadRate=fall[1],
        wetRate=sub[0],
        wetOrigin=(y0 - sub[1]) / sub[0],
        lateWet=v,
        lateAir=u,
        ratio=v / u,
        byWidth=wet / air,
        bySpeed=air * v / u,
    )


def audit():
    calibration = [calibrate(f) for f in levels]
    save("calibration", calibration)
    out = []
    for c in calibration:
        print({k: round(v, 5) for k, v in c.items()})
        f = c["level"]
        for n in frames:
            if n < 195:
                continue
            for method, r in [("width", c["wet"]), ("speed", c["bySpeed"]), ("lead", 90.45)]:
                nose = pole(n, f)
                for angle in range(50, 111, 5):
                    a = np.radians(angle)
                    y = nose - r * (1 - np.cos(min(a, np.pi / 2)) + max(0, a - np.pi / 2))
                    if y < 646:
                        continue
                    excess = radii(n, y, f) - r * np.sin(min(a, np.pi / 2))
                    out.append(
                        dict(
                            n=n,
                            threshold=f,
                            scale=method,
                            angle=angle,
                            radius=r,
                            depth=(nose - c["line"]) / r,
                            y=y,
                            pixels=excess,
                            delta=excess / r,
                        )
                    )
    save("outline", out)
    for method in ["lead", "width", "speed"]:
        for f in levels:
            rows = [r for r in out if r["threshold"] == f and r["scale"] == method]
            print(method, f)
            for low, high in [(646, 658), (658, 672), (672, 1200)]:
                e = [r["pixels"] for r in rows if low <= r["y"] < high and r["n"] >= 210]
                print(low, len(e), np.round(np.nanpercentile(e, [0, 5, 50, 95, 100]), 3))
            print(
                "70",
                [
                    (r["n"], round(r["pixels"], 3))
                    for r in rows
                    if r["angle"] == 70 and r["n"] in (260, 265, 266, 270, 272, 275, 320)
                ],
            )
    for n in range(150, 176):
        a = images[n][635:659, 242]
        print(
            n,
            "dark",
            np.where(a < 40)[0][-1] + 635,
            "strip",
            np.where(a < 40)[0].size,
            "top",
            round(top(n), 2),
        )


if __name__ == "__main__":
    audit()


def reference():
    # Repeat the lead's single-column pole and edge search, with a fixed wet radius.
    vals = []
    for n in range(320, 721, 40):
        m = images[n]
        r = 90.45
        y = np.where(m[:, 243] <= 0.5 * m[-60, 240:247].mean())[0][-1]
        a, b = map(float, m[y : y + 2, 243])
        tip = y + (0.5 * m[-60, 240:247].mean() - a) / (b - a)
        for ang in [50, 60, 70, 75, 80, 85, 90, 100, 110]:
            t = np.radians(ang)
            z = tip - r * (1 - np.cos(min(t, np.pi / 2)) + max(0, t - np.pi / 2))
            if z >= 672:
                vals.append((radii(n, z, 0.5) - r * np.sin(min(t, np.pi / 2))) / r)
    print("deep fixed", len(vals), min(vals), max(vals), sum(abs(v) > 0.002 for v in vals))
    late = np.frombuffer(Path("film/c1200.pgm").read_bytes()[16:], dtype=np.uint8).reshape(
        1280, 504
    )
    print("cavity at 1200", np.median(late[700:830, [130, 160, 242, 320, 350]], axis=0))
    c = calibrate(0.5)
    print(
        "speed from dry frames 85 to 135", (pole(135) - pole(85)) / 50 * 20000 * 0.02223 / c["air"]
    )
    for n in [260, 266, 270, 272]:
        m = images[n]
        print(n, pole(n), (pole(n) - c["line"]) / c["wet"])


if __name__ == "__main__":
    reference()
