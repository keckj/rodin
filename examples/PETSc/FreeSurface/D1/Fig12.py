# Distributed under the Boost Software License, Version 1.0.
"""Extract Fig. 12b square centres from the public 18th manuscript page."""
import csv
import sys
import pymupdf

paper = pymupdf.open(sys.argv[1])
draw = paper[17].get_drawings()
x = [item[1].x for item in draw[7]["items"][:-1]]
y = [item[1].y for item in draw[8]["items"][:-1]]
assert len(x) == 7 and len(y) == 5
with open(sys.argv[2], "w") as stream:
    writer = csv.writer(stream)
    writer.writerow(["height_m", "t_from_peak_ms", "width_over_D"])
    for height, key in zip((.53, 1.53, 2.26), (10, 12, 14)):
        samples = []
        for shape, quad in draw[key]["items"]:
            assert shape == "qu"
            rect = quad.rect
            time = 120 * ((rect.x0+rect.x1)/2 - min(x)) / (max(x)-min(x))
            width = 1 + .8 * (y[3] - (rect.y0+rect.y1)/2) / (max(y)-min(y))
            tick = 2 * round(time / 2)
            assert abs(time - tick) < .15
            samples.append((tick, width))
        samples.sort()
        print("omitted ticks", sorted(set(range(0,samples[-1][0]+2,2))-set(t for t,w in samples)))
        assert len(set(t for t,w in samples)) == len(samples)
        writer.writerows((height, t, round(w, 6)) for t, w in samples)
        print(height, len(samples), samples[0], min(samples[:20], key=lambda p:p[1]))
