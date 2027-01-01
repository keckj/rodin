# Distributed under the Boost Software License, Version 1.0.
"""Separate the constant-speed impulse from the preceding acceleration."""

from Report import root, read, write, shots, compare, angle
import numpy as np


def coast():
    for case in shots:
        for tag in ["plain-base", "plain-step", "plain-fine", "plain-wide", "fixed-base"]:
            sharp = root / "coast" / (case + "-" + tag)
            replay = root / "coast" / (case + "-S2-" + tag.split("-")[1])
            f = read(sharp / "history.csv")
            assert np.allclose(f["d"], f["d"][0])
            rows = list(compare(case, tag, sharp, replay, True))
            start = next(r for r in rows if r["tau"] == 1)
            g = f[f["t"] >= 1]
            assert np.allclose(
                np.diff(g["x"]) / np.diff(g["t"]), g[0]["x"] * 2, rtol=0, atol=1.0e-9
            )
            for row in rows:
                t = row["tau"]
                if t > 1:

                    def change(name):
                        return row[name] - start[name]

                    for s in ["", "S2"]:
                        b = change(s + "B")
                        lift = change(s + "L")
                        factor = row["unit_N"] / (t - 1)
                        row[s + "coastBrake_N"] = b * factor
                        row[s + "coastLift_N"] = lift * factor
                        row[s + "coastAngle"] = angle(b, lift)
                    r = g[np.argmin(abs(g["t"] - t))]
                    work = r["absWork"] - g[0]["absWork"]
                    p = np.hypot(change("dx"), change("dz"))
                    impulse = np.hypot(change("B"), change("L"))
                    row["coastP"] = p / impulse if impulse else ""
                    row["coastE"] = change("de") / work if work else ""
                    row["coastPass"] = int(
                        start["balancePass"]
                        and row["balancePass"]
                        and work > 0
                        and impulse > 0
                        and p <= 0.10 * impulse
                        and abs(change("de")) <= 0.15 * work
                    )
                yield row


if __name__ == "__main__":
    rows = list(coast())
    write("coast", rows)
    for r in rows:
        if r["tau"] in [1, 1.5, 2]:
            print(
                r["case"],
                r["setting"],
                r["tau"],
                r["balancePass"],
                *[
                    round(r[key], 5) if key in r and r[key] != "" else "-"
                    for key in [
                        "theta",
                        "S2theta",
                        "relP",
                        "relE",
                        "coastBrake_N",
                        "coastLift_N",
                        "S2coastBrake_N",
                        "S2coastLift_N",
                        "coastAngle",
                        "S2coastAngle",
                        "coastP",
                        "coastE",
                        "coastPass",
                    ]
                ],
            )
