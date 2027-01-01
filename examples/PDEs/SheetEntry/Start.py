# Distributed under the Boost Software License, Version 1.0.
"""Test the expanding-disk initial data against each saved entry tangent."""

import numpy as np
from Sheet import Sheet, options
from Reduce import history, write


def check(case):
    a = history(case + ".csv")
    time, x, z = np.loadtxt(case + ".dat").T
    V = -np.diff(z) / np.diff(time)
    U = np.diff(x) / np.diff(time)
    np.testing.assert_allclose(z[1:], a["z"] - 1, atol=1.0e-11, rtol=0.0)
    np.testing.assert_allclose(U, a["vx"], atol=2.0e-11, rtol=0.0)
    np.testing.assert_allclose(V, -a["vz"], atol=2.0e-11, rtol=0.0)
    tau = a["t"]
    # Rising through the water plane.
    end = np.flatnonzero((z[1:] >= 0) & (V < 0))[0]
    ret = np.interp(0, z[end : end + 2], time[end : end + 2])
    B = np.cumsum(a["drag"])
    full = np.interp(ret, tau, B)
    # First descending crossing on the piecewise linear trajectory.
    n = np.argmin(z)
    ratio = U[0] / V[0]
    for depth in [0.005, 0.0025, 0.001, 0.0005, 0.00025, 0.000125]:
        t = np.interp(depth, -z[: n + 1], time[: n + 1])
        i = np.searchsorted(tau, t)
        k = U[i] / V[i]
        lam = k * np.sqrt(3 * depth) / 1.5
        s = min(1.0, 0.5 / lam)
        for h, m in [(0.06, 4), (0.05, 6)]:
            # One field at the local tangent. No time march or integrated force.
            args = options().parse_args(
                [
                    "E1",
                    "--zero",
                    "--start",
                    str(depth),
                    "--pitch",
                    str(h),
                    "--speed",
                    str(k),
                    "--sectors",
                    str(m),
                ]
            )
            solver = Sheet(args)
            frame = solver.evaluate(solver.f, depth)
            info = frame["diag"]
            row = dict(
                case=case,
                h=h,
                sectors=m,
                depth=depth,
                tau=t,
                ratio=k,
                tensionDepth=0.375 / ratio**2,
                inversionDepth=0.75 / ratio**2,
                rearFactor=1 - lam,
                diskMinNumerator=(1 - lam * s) ** 2 - lam**2 * (1 - s * s),
                rearQ=frame["q"][-1],
                s3BrakeFraction=np.interp(t, time, np.r_[0.0, B]) / full,
                **{
                    key: info[key]
                    for key in [
                        "pmin",
                        "pInside",
                        "band",
                        "patch",
                        "angleRear",
                        "minGap",
                        "area",
                        "residual",
                    ]
                },
            )
            yield row


if __name__ == "__main__":
    rows = []
    for case in ["W2", "W4"]:
        rows.extend(check(case))
    write("start", rows)
    for r in rows[::2]:
        print(
            r["case"],
            *(
                round(r[k], 8)
                for k in [
                    "depth",
                    "tau",
                    "tensionDepth",
                    "inversionDepth",
                    "rearFactor",
                    "rearQ",
                    "pInside",
                    "band",
                    "s3BrakeFraction",
                ]
            ),
        )
