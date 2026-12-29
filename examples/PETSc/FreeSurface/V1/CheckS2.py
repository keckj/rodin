# Distributed under the Boost Software License, Version 1.0.
"""Reintegrate the archived S2 rigid histories, including an independent V1 pressure balance."""
from pathlib import Path
import math
import hashlib
import shutil
import tempfile
from Reduce import data, save

source = Path("/hoyt/keckj/splash-soft/s2")
manifest = {path: digest for digest, path in
            (line.split(None, 1) for line in (source / "MANIFEST.sha256").read_text().splitlines())}


def read(batch, pattern):
    directory, = (source / "runs" / batch).glob(pattern)
    with tempfile.TemporaryDirectory(dir=".") as name:
        for key in ("trace.csv", "input"):
            target = Path(name) / key
            shutil.copyfile(directory / key, target)
            rel = str((directory / key).relative_to(source))
            assert hashlib.sha256(target.read_bytes()).hexdigest() == manifest[rel]
        rows = [{k: float(v) for k, v in row.items()} for row in data(Path(name) / "trace.csv")]
        spec = (Path(name) / "input").read_text().split()
        assert all(math.isfinite(v) for r in rows for v in r.values())
        return spec, rows


def pressure(a):
    loss = a["wallP"] - a["fluidP"]
    rhs = a["graph"] - a["norm"] + sum(a[k] for k in
            ("bodyNorm", "gap", "slack", "carrier", "frame", "geometry"))
    assert abs(loss - a["lossP"]) < 1e-11
    assert abs(a["wallF"] - a["fluidF"] - a["filmNorm"]) < 1e-11
    assert abs(loss - rhs) < 1e-11
    return loss


def prescribed():
    kicks = []
    for batch in ("A1", "A2"):
        for stage in ("pressure", "both"):
            _, rows = read(batch, "translate-bound-" + stage + "-*")
            a = rows[0]
            loss = pressure(a)
            assert abs(a["wallP"] - (.6 * a["drag"] + .8 * a["lift"])) < 1e-11 or stage == "both"
            assert abs(a["fluidP"] - a["norm"]) < 1e-11
            assert loss < 0 and a["carrier"] == a["geometry"] == 0
            kicks.append((a["wallP"], a["fluidP"], loss))
        _, rows = read(batch, "oscillate-bound-pressure-*")
        print(batch, "oscillation pressure loss", math.fsum(map(pressure, rows)))
    assert all(item == kicks[0] for item in kicks)
    print("first translation wall, water and loss", kicks[0])


def shot(batch, case, u, angle):
    spec, rows = read(batch, case + "-*")
    assert tuple(map(float, spec[6:13])) == (.0035, u, angle, .001397, .04, .08, 4)
    assert float(spec[14]) == .01
    mass, radius = .001397, .0035
    scale = 1000 * radius**3
    c = scale / mass
    dt = .01 * radius / u
    gravity = 9.81 * dt / u
    x, z = math.cos(math.radians(angle)), -math.sin(math.radians(angle))
    height = 1.
    projection = worst = previous = 0.
    pressure_gains = 0
    history = None
    if batch == "L35":
        history = data(Path("runs/walls") / (case + "_.04_.01_2_35_0_4.csv"))
        assert len(history) == len(rows)
    for i, a in enumerate(rows):
        assert abs(a["t"] - (i+1)*.01) < 1e-9
        loss = pressure(a)
        pressure_gains += loss < -1e-9
        if history:
            v = history[i]
            worst = max(worst, *(abs(float(v[k]) - a[k]) for k in
                                  ("z", "vx", "vz", "drag", "lift", "projection", "mixing")))
            independent = (float(v["projection"]) - previous - float(v["filmDissipation"])
                           + .5 * gravity * float(v["lift"]))
            previous = float(v["projection"])
            worst = max(worst, abs(independent - loss))
            # Reconstruct the pressure-only body change before the film reaction.
            bx = float(v["pressureB"])
            bz = float(v["filmLift"]) - float(v["lift"])
            work = bx*x + bz*(z-gravity) - .5*c*(bx*bx+bz*bz)
            worst = max(worst, abs(work - a["wallP"]))
        else:
            assert min(loss, a["lossF"], a["mixStep"]) >= -1e-9
            assert a["graph"] >= 2*a["norm"] - 1e-11
            assert a["carrier"] == a["frame"] == a["geometry"] == 0
        projection += loss + a["wallF"] - a["fluidF"] - .5*gravity*a["lift"]
        dx, dz = -c*a["drag"], c*a["lift"] - gravity
        end = height + .01*(z + dz)
        worst = max(worst, abs(x+dx-a["vx"]), abs(z+dz-a["vz"]), abs(end-a["z"]),
                    abs(projection - a["projection"]))
        if i == len(rows)-1:
            assert height < 1 <= end and z + dz > 0
            fraction = (1-height)/(end-height)
            vx, vz = u*(x + fraction*dx), u*(z + fraction*dz)
        else:
            assert -.25 < end < 1
        height, x, z = end, x+dx, z+dz
    assert worst < 1e-8, (case, batch, worst)
    assert abs(vx - u*(rows[-2]["vx"] + fraction*(rows[-1]["vx"]-rows[-2]["vx"]))) < 1e-8
    item = dict(batch=batch, case=case, steps=len(rows), vx_m_s=vx, vz_m_s=vz,
                speed_m_s=math.hypot(vx,vz), angle_deg=math.degrees(math.atan2(vz,vx)),
                exit_ms=1000*(len(rows)-1+fraction)*dt, pressure_gains=pressure_gains,
                worst_scaled_error=worst)
    for k in ("wallP", "fluidP", "graph", "norm", "bodyNorm", "gap", "slack", "carrier",
              "frame", "geometry", "lossP", "lossF", "mixStep"):
        item[k+"_J"] = scale*u*u*math.fsum(a[k] for a in rows)
    item["whole_projection_J"] = scale*u*u*projection
    item["split_projection_J"] = item["lossP_J"] + item["lossF_J"]
    print(batch, case, vx, vz, item["speed_m_s"], item["exit_ms"], pressure_gains,
          item["lossP_J"], item["lossF_J"], worst)
    return item


if __name__ == "__main__":
    prescribed()
    save("v1-s2.csv", [shot(batch, *case) for batch in ("L35", "Woff", "Wvent")
                       for case in (("W2", 58.41, 2.60), ("W4", 56.69, 4.53))])
    for batch in ("Foff", "Fvent", "Fon", "Fbound"):
        _, four = read(batch, "drop4-*-0.05000-0.0025000-8")
        _, six = read(batch, "drop6-*-0.05000-0.0025000-8")
        assert len(four) == len(six) == 400
        late = 4/math.pi * math.fsum(a["lift"] for a in four[200:])
        last = 10/math.pi * math.fsum(a["lift"] for a in six[320:])
        print(batch, "late 4, final fifth 6", late, last)
