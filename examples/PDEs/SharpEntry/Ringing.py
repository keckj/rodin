# Distributed under the Boost Software License, Version 1.0.
"""Assess how much axial oscillation can move a trailing-body average."""

from pathlib import Path
import numpy as np
from CapRecords import Record, save

rows = []
contrast = []
for u in range(2, 7):
    rigid = Record(Path(f"V{u}_rigid_R2223.csv"))
    solid = rigid.g * rigid.scale * rigid.m
    for alpha in ("012", "024"):
        s = Record(Path(f"V{u}_k21600_alpha{alpha}_R2223.csv"))
        m = s.typical
        y = s.g * s.scale * m
        t = s.sec
        reduced = 0.534 * (m - 0.534) / m
        theory = np.sqrt(21600000 / reduced) / (2 * np.pi)
        # Least-squares projection onto a slowly varying trend plus a single harmonic.
        # Fit on the whole aligned mean with cubic B-splines for the background.
        from scipy.interpolate import BSpline

        grid = np.linspace(0, t[-1], 1 + max(2, round(t[-1] * theory / 3)))
        bg = BSpline.design_matrix(t, np.r_[[0] * 3, grid, [t[-1]] * 3], 3).toarray()

        def fit(f):
            angle = 2 * np.pi * f * t
            A = np.column_stack((bg, np.cos(angle), np.sin(angle)))
            coef = np.linalg.lstsq(A, y, rcond=None)[0]
            return np.linalg.norm(y - A @ coef), np.linalg.norm(coef[-2:]), A[:, -2:] @ coef[-2:]

        freq = min(range(1200, 3801, 5), key=lambda f: fit(f)[0])
        loss, amp, osc = fit(freq)

        def derivative(x, f, span):
            # One-sided where the finite record ends. Derivative wrt phase.
            a = 2 * np.pi * f * (t - x * s.r / u)
            mask = abs(a) < 2 * np.pi * span
            z = a[mask]
            A = np.column_stack((np.ones_like(z), z, z * z, np.sin(z), np.cos(z)))
            c = np.linalg.lstsq(A, y[mask], rcond=None)[0]
            return c[1] + c[3]

        def correct(a, b, f, span):
            return s.mean(a, b, y) + (derivative(b, f, span) - derivative(a, f, span)) / (
                2 * np.pi * f * (b - a) * s.r / u
            )

        def sensitivity(r, values, a, b):
            vals = []
            for q in np.linspace(1 / 1.025, 1 / 0.975, 101):
                for shift in (-r.sample, 0, r.sample):
                    v = r.mean(a * q + shift, b * q + shift, values)
                    if v is not None:
                        vals.append(v * q * q)
            return min(vals), max(vals), len(vals)

        print(u, alpha, round(theory), freq, round(amp, 3), round(loss / np.sqrt(len(y)), 3))
        for i in [*range(1, int(s.x[-1] * 5) + 1), "early", "late", "common"]:
            a, b = (
                (0, 0.4)
                if i == "early"
                else (0.6, 1)
                if i == "late"
                else (0.6, min(1, s.x[-1]))
                if i == "common"
                else ((i - 1) / 5, i / 5)
            )
            if b > s.x[-1] or b > rigid.x[-1]:
                continue
            v = s.mean(a, b, y)
            ref = rigid.mean(a, b, solid)
            lo, hi, n = sensitivity(s, y, a, b)
            left, right, nr = sensitivity(rigid, solid, a, b)
            cor = [correct(a, b, f, width) for f in (freq, theory) for width in (0.75, 1, 1.5)]
            shape = v / s.mean(0, 0.4, y)
            base = ref / rigid.mean(0, 0.4, solid)

            # Centered period average at all samples with full support.
            def centered(r, values):
                delta = 0.5 * u / (s.r * freq)
                if a < delta or b + delta > r.x[-1]:
                    return None
                # Piecewise-quadratic in window offset. Integrate exactly on each piece.
                q = np.unique(np.clip(np.r_[-delta, delta, r.x - a, r.x - b], -delta, delta))
                z, d = (q[1:] + q[:-1]) / 2, np.diff(q)
                return sum(
                    h * r.mean(a + w, b + w, values)
                    for w, h in zip(np.r_[z - d / np.sqrt(12), z + d / np.sqrt(12)], np.tile(d, 2))
                ) / (4 * delta)

            filtered, control = centered(s, y), centered(rigid, solid)
            item = dict(
                U=u,
                alpha=alpha,
                bin=i,
                left=a,
                right=b,
                mass=m,
                nominalHz=theory,
                fitHz=freq,
                amplitude=amp,
                rms=loss / np.sqrt(len(y)),
                cycles=(b - a) * s.r / u * freq,
                stiff=v,
                rigid=ref,
                difference=v - ref,
                sdUpper=s.mean(a, b, s.sd) * s.scale * m,
                rigidSDUpper=rigid.mean(a, b, rigid.sd) * rigid.scale * rigid.m,
                matchMass=ref * m / v,
                ratio=shape,
                rigidRatio=base,
                rescaled=shape * rigid.mean(0, 0.4, solid) - ref,
                corrected=cor[1],
                corrMin=min(cor),
                corrMax=max(cor),
                deRing=s.mean(a, b, y - osc),
                smoothed=filtered,
                smoothRigid=control,
                smoothedDiff=None if filtered is None else filtered - control,
                leastDiff=lo - right,
                greatestDiff=hi - left,
                leastAt592=lo * 0.592 / m - right,
                nStiff=n,
                nRigid=nr,
            )
            rows.append(item)
            if i in (4, 5, "early", "late") or (i == "common" and b < 1):
                print(
                    i,
                    *[
                        round(item[k], 4) if item[k] is not None else "-"
                        for k in (
                            "stiff",
                            "rigid",
                            "difference",
                            "sdUpper",
                            "rigidSDUpper",
                            "rescaled",
                            "corrected",
                            "corrMin",
                            "corrMax",
                            "smoothedDiff",
                            "leastAt592",
                        )
                    ],
                )
save("ringing", rows)

# Compare surfaces at common stiffness and support, and normalize each by its own early area.
for u in range(2, 7):
    printed = Record(Path(f"V{u}_k21600_alpha012_R2223.csv"))
    metal = Record(Path(f"V{u}_k21600_alpha024_R2223.csv"))
    rigid = Record(Path(f"V{u}_rigid_R2223.csv"))
    end = min(1.0, metal.x[-1])
    out = dict(U=u, end=end)
    for label, r in [("print", printed), ("metal", metal), ("solid", rigid)]:
        y = r.g * r.typical * r.scale
        v = r.mean(0.6, end, y)
        out[label] = v
        out[label + "Ratio"] = v / r.mean(0, 0.4, y)
        out[label + "SD"] = r.mean(0.6, end, r.sd) * r.typical * r.scale
        if not r.rigid:
            descriptor = "012" if r.printed else "024"
            j = next(
                o for o in rows if o["U"] == u and o["alpha"] == descriptor and o["bin"] == "common"
            )
            f = j["fitHz"]
            out[label + "Cycles"] = (end - 0.6) * r.r / u * f

            def slope(x):
                a = (r.x - x) * r.r / u * f * 2 * np.pi
                mask = abs(a) < 2 * np.pi
                z = a[mask]
                c = np.linalg.lstsq(
                    np.column_stack((np.ones_like(z), z, z * z, np.sin(z), np.cos(z))),
                    y[mask],
                    rcond=None,
                )[0]
                return c[1] + c[3]

            out[label + "Corrected"] = v + (slope(end) - slope(0.6)) / (
                out[label + "Cycles"] * 2 * np.pi
            )
    # Check all jointly supported shifts and speeds without extrapolating before zero.
    for r, key in [(printed, "print"), (rigid, "solid")]:
        values = []
        for q in np.linspace(1 / 1.025, 1 / 0.975, 101):
            for shift in (-r.sample, 0, r.sample):
                a = r.mean(0.6 * q + shift, q + shift)
                b = r.mean(shift, 0.4 * q + shift)
                if a is not None and b is not None:
                    values.append(a / b)
        out[key + "FullMin"] = min(values)
        out[key + "FullMax"] = max(values)
    out["minRatioGap"] = out["printFullMin"] - out["solidFullMax"]
    contrast.append(out)
    print(u, *[round(x, 4) for x in out.values()])
save("paired", contrast)
