# Distributed under the Boost Software License, Version 1.0.
"""Plot only the quantities used to judge the two independent tests."""
from html import escape
from Audit import records, archive

navy = "#162e43"
blue = "#007772"
muted = "#526777"
light = "#dbe3e7"


class Chart:
    def __init__(self, height, title):
        self.items = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="{height}" '
            f'viewBox="0 0 1040 {height}" font-family="Helvetica, Arial, sans-serif">',
            f'<title>{escape(title)}</title>', '<rect width="100%" height="100%" fill="white"/>']
        self.text(38, 42, title, size=26, bold=True)

    def text(self, x, y, label, size=16, color=navy, align="start", bold=False):
        weight = "bold" if bold else "normal"
        self.items.append(f'<text x="{x}" y="{y}" text-anchor="{align}" fill="{color}" '
                          f'font-size="{size}" font-weight="{weight}">{escape(str(label))}</text>')

    def square(self, x, y, d, color=navy):
        self.items.append(f'<rect x="{x-d/2}" y="{y-d/2}" width="{d}" height="{d}" fill="{color}"/>')

    def path(self, points, color, width=1):
        p = " ".join(f"{x:.2f},{y:.2f}" for x,y in points)
        self.items.append(f'<polyline points="{p}" fill="none" stroke="{color}" '
                          f'stroke-width="{width}" stroke-linejoin="round"/>')

    def write(self, name):
        (archive / name).write_text("\n".join(self.items+["</svg>"]) + "\n")


def silicone():
    data = records("d1-width.csv")
    figure = Chart(411, "Silicone width after maximum spread")
    figure.text(38,73,"Width / initial diameter", color=muted)
    figure.square(418,68,9)
    figure.text(433,73,"Hurd et al., Fig. 12b")
    figure.path([(658,68),(690,68)],blue,3)
    figure.text(701,73,"Rodin, N = 8, 10 µs, 400 G/R", color=blue)
    for j,height in enumerate((.53,1.53,2.26)):
        x0 = 74+323*j
        x = lambda t: x0 + t*5.35
        y = lambda w: 347-(w-.7)*218
        figure.text(x0,109,f"{height:.2f} m drop",bold=True)
        for w in (.8,1,1.2,1.4,1.6):
            figure.path([(x(0),y(w)),(x(50),y(w))], light if w!=1 else "#9aacb7")
            if j==0:
                figure.text(x(0)-12,y(w)+5,f"{w:.1f}",14,muted,"end")
        for t in range(0,51,10):
            figure.text(x(t),360,t,14,muted,"middle")
        points = [r for r in data if float(r["height_m"])==height]
        figure.path([(x(float(r["ms_from_peak"])),y(float(r["computed_N8_width_D"])))
                     for r in points],blue,3)
        for r in points:
            figure.square(x(float(r["ms_from_peak"])),y(float(r["measured_width_D"])),6)
    figure.text(520,396,"Time since maximum spread (ms). Both series use the readable marker times.",
                15,muted,"middle")
    figure.write("d1-dry.svg")


def braking():
    runs = {r["run"]:r for r in records("d1-table.csv")}
    groups = [[runs.get(f"W{i}-m{f}-t{t}-s0-f0-b3-l240-layers",{})
               for f in (0,1) for t in (0,1)] for i in range(1,5)]
    if not all(r.get("complete_frame")=="True" for group in groups for r in group):
        return
    figure = Chart(405,"Horizontal braking impulse on the steel sphere")
    figure.text(38,73,"Impulse (mN s)",color=muted)
    figure.square(311,68,11)
    figure.text(327,73,"Inferred from Lyu et al., Table 1")
    figure.path([(645,68),(674,68)],blue,9)
    figure.text(685,73,"Rodin, fine mesh and smaller step",color=blue)
    x = lambda v: 114+v*32.5
    for v in range(0,26,5):
        figure.path([(x(v),108),(x(v),337)],light)
        figure.text(x(v),101,v,14,muted,"middle")
    for j,group in enumerate(groups):
        y = 134 + 58*j
        figure.text(38,y+6,f"W{j+1}",18,bold=True)
        series = [1.e3*float(r["brake_Ns"]) for r in group]
        inferred = 1.e3*float(group[-1]["inferred_brake_Ns"])
        figure.square(x(inferred),y-10,11)
        figure.text(x(inferred)+14,y-5,f"{inferred:.2f}",14)
        figure.path([(x(0),y+11),(x(series[-1]),y+11)],blue,10)
        figure.text(x(max(series))+14,y+16,f"{series[-1]:.2f}",14,blue,bold=True)
        ends = [x(min(series)),x(max(series))]
        figure.path([(p,y+11) for p in ends],navy,2)
        for p in ends:
            figure.path([(p,y+4),(p,y+18)],navy,1.5)
    figure.text(38,378,"Whiskers span the four grid and step combinations. The simulations start without spin and use slip.",
                16,muted)
    figure.write("d1-braking.svg")


if __name__ == "__main__":
    if (archive/"d1-width.csv").is_file():
        silicone()
    braking()
