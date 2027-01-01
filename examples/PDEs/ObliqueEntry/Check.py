# Distributed under the Boost Software License, Version 1.0.
"""Independent reductions for path identity, estimates and solver sensitivity."""

from Report import root, read, write, s2, shots, at, crossing, R, mass, tables
import numpy as np


def surfaces():
    for case in shots:
        for name, folder in [
            ("S2", root / "diagonal" / (case + "-s3")),
            ("graph", root / ("paired" + case) / "s3"),
        ]:
            a = read(folder / "surface.csv")
            for time in np.unique(a["t"]):
                section = a[(a["t"] == time) & (abs(a["x"]) <= 1.5) & (a["y"] <= 1.25)]
                for r in section[section["y"] == 0]:
                    yield dict(
                        case=case,
                        solver=name,
                        tau=time,
                        x=r["x"],
                        y=r["y"],
                        z=r["z"],
                        sample="centre",
                    )
                for tag, indices, choose in [
                    ("rise", section["x"] >= 0, np.argmax),
                    ("wake", section["x"] < 0, np.argmin),
                ]:
                    if name == "graph" and tag == "wake":
                        indices &= section["p"] == 0
                    points = section[indices]
                    if len(points):
                        r = points[choose(points["z"])]
                        yield dict(
                            case=case,
                            solver=name,
                            tau=time,
                            x=r["x"],
                            y=r["y"],
                            z=r["z"],
                            sample=tag,
                        )


def audit():
    for case, u in shots.items():
        saved = case + ".csv"
        a = read(saved)
        imp = s2(saved)
        t, v, ref = crossing(case)
        inc = np.radians(2.6 if case == "W2" else 4.53)
        dv = 1000 * R**3 * u / mass
        vx = u * np.cos(inc) - dv * imp["B"]
        vz = -u * np.sin(inc) + dv * imp["L"] - 9.81 * a["t"] * R / u
        assert np.allclose(v, [at(t, a, vx), at(t, a, vz)], atol=1.0e-9, rtol=0.0)
        print(case, "velocity", max(abs(vx - u * a["vx"])), max(abs(vz - u * a["vz"])))
        replay = root / "diagonal" / (case + "-s3") / "history.csv"
        b = read(replay)
        print(
            case,
            "max delta B,L vs saved",
            *[max(abs(imp[key][: len(b)] - s2(replay)[key])) for key in ["B", "L"]],
        )
        print(
            case,
            "g vs zero at unit time",
            *[
                at(1, read(p), read(p)["B"])
                for p in (
                    root / case / "base" / "history.csv",
                    root / ("paired" + case) / "base" / "history.csv",
                )
            ],
        )
        for p in [
            root / ("paired" + case) / "s3",
            root / ("paired" + case) / "base",
            root / "towCheck" / (case + "-plain-base"),
        ]:
            f = read(p / "history.csv")
            file = p / "args"
            t, x, z = np.loadtxt(file.read_text().split()[0].split("/")[-1]).T
            assert np.max(abs(f["x"] - np.interp(f["t"], t, x))) < 1e-10
            assert np.max(abs(f["d"] + np.interp(f["t"], t, z))) < 1e-10
            delta = np.diff(f["t"], prepend=0.0)
            for key, rate in [("B", "fx"), ("L", "fz")]:
                assert max(abs(f[key] - np.cumsum(delta * f[rate]))) < 1e-9
            work = f["fx"] * np.diff(f["x"], prepend=0.0) + f["fz"] * np.diff(f["d"], prepend=-z[0])
            assert max(abs(np.cumsum(work) - f["work"])) < 1e-9
        # Compare with the last common clock before the slope guard, without extrapolating.
        f = read(root / ("paired" + case) / "s3" / "history.csv")
        assert f["slope"][-1] >= 6
        for r in [f[-2], f[np.argmin(abs(f["t"] - 1))]]:
            diff = np.array(
                [at(r["t"], b, s2(replay)["B"]) - r["B"], r["L"] - at(r["t"], b, s2(replay)["L"])]
            )
            print(
                case,
                r["t"],
                "change",
                np.linalg.norm(v + dv * diff) - np.linalg.norm(v),
                "speed uncertainty scale",
                dv * np.hypot(r["dx"], r["dz"]),
            )
            j = at(r["t"], a, imp["B"]) / ref["B"]
            shareL = at(r["t"], a, imp["L"]) / ref["L"]
            print(case, "shares", j, shareL)


def sensitivity():
    for tow in (False, True):
        data = {(r["case"], r["setting"], r["tau"]): r for r in tables(tow)}
        for case in shots:
            for t in [0.8, 1.0]:

                def get(name):
                    return data[case, name, t]

                base = get("plain-base" if tow else "base")
                if tow:
                    tests = dict(
                        pitch=("plain-fine", "plain-extra"),
                        step=("plain-base", "plain-step"),
                        width=("plain-base", "plain-wide"),
                        grid=("plain-base", "fixed-base"),
                        damping=("plain-base", "smooth-base"),
                    )
                else:
                    tests = dict(
                        pitch=("match", "s3"),
                        step=("base", "time"),
                        width=("base", "wide"),
                        grid=("base", "linear"),
                        damping=("base", "damping"),
                    )
                for measure in ["angle", "norm"]:
                    row = dict(case=case, problem="tow" if tow else "path", tau=t, measure=measure)
                    key = base if tow else get("s3")

                    def value(r, prefix):
                        return (
                            r[prefix + "theta"]
                            if measure == "angle"
                            else np.hypot(r[prefix + "B"], r[prefix + "L"])
                            / np.hypot(key["B"], key["L"])
                            * 100
                        )

                    row["difference"] = value(key, "") - value(key, "S2")
                    for test, (a, b) in tests.items():
                        row[test] = sum(
                            abs(value(get(a), s) - value(get(b), s)) for s in ["", "S2"]
                        )
                    row["balance"] = (
                        key["angularScale"] if measure == "angle" else 100 * key["relP"]
                    )
                    row["sum"] = row["balance"] + sum(row[k] for k in tests)
                    yield row


if __name__ == "__main__":
    audit()
    write("surface", surfaces())
    write("changes", sensitivity())
