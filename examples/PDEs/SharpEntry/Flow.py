# Distributed under the Boost Software License, Version 1.0.
"""Mixed Eulerian-Lagrangian entry. All coordinates and potentials are in the lab."""

from dataclasses import dataclass
import argparse
import os
import pickle
import csv
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from Meridian import polygon, line, N, D

pi = np.pi
M = 0.578 / (1000 * 0.02223**3)


def arc(x):
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(x[:, :2], axis=0), axis=1))]


def grid(length, first, growth, cap):
    # Geometric progression until cap. Avoid vanishing terminal elements.
    k = max(0, int(np.ceil(np.log(cap / first) / np.log1p(growth))))
    s = np.expm1(np.arange(k + 1) * np.log1p(growth)) * (first / growth)
    if s[-1] < length:
        s = np.r_[s, s[-1] + cap * np.arange(1, 2 + int((length - s[-1]) / cap))]
    n = max(1, np.searchsorted((s[1:] + s[:-1]) / 2, length))
    return s[: n + 1] * (length / s[n])


def bisect(x):
    return np.interp(np.arange(2 * len(x) - 1) / 2, np.arange(len(x)), x)


def curve(theta, d, cylinder):
    return (
        np.stack((np.sin(theta), 1 - d - np.cos(theta)), axis=-1)
        if not cylinder
        else np.stack(
            (
                np.sin(np.minimum(theta, pi / 2)),
                1 - d - np.cos(np.minimum(theta, pi / 2)) + np.maximum(0.0, theta - pi / 2),
            ),
            axis=-1,
        )
    )


def project(x, d, cylinder):
    r, z = x[..., 0], x[..., 1] + d - 1
    theta, gap = np.arctan2(r, -z), np.hypot(r, z) - 1
    if cylinder:
        return np.where(z > 0, pi / 2 + z, theta), np.where(z > 0, r - 1, gap)
    return theta, gap


@dataclass
class State:
    d: float
    v: float
    f: np.ndarray
    inner: np.ndarray = None

    def advance(self, rate, dt):
        return State(
            self.d + dt * rate.d,
            self.v + dt * rate.v,
            self.f + dt * rate.f,
            None if self.inner is None else self.inner + dt * rate.inner,
        )


class Entry:
    mass = M
    radius = 0.02223

    def __init__(self, a):
        self.a = a
        self.G = 9.81 * self.radius / a.speed**2
        self.cyl = a.cylinder
        self.h = a.pitch
        self.width = a.width
        self.growth = 0.105 * np.sqrt(self.h / 0.04)
        self.t = d = a.start
        self.j0 = 4 * (3 * d) ** 1.5 / 3
        v = 1 + self.G * d - self.j0 / self.mass if a.free else 1.0
        self.state = State(d, v, self.turnover(d))
        self.out = np.zeros(3)
        self.impulse = self.work = self.tank = 0.0
        self.step = 0

    def turnover(self, d):
        a = np.sqrt(3 * d)
        C = 1.5 / a
        k = a / (2 * pi**2 * C**2)
        mu = np.geomspace(np.tan(np.deg2rad(8.0) / 2), np.sqrt(self.width / k), 2000)
        xi = k * mu**2
        R = a + xi
        t = a / R
        z = R**2 * ((3 - 2 * t**2) * np.arcsin(t) - 3 * t * np.sqrt(1 - t * t)) / (3 * pi)
        blend = np.exp(-xi / a)
        # Match the leading outer square root and the local wall direction.
        X, Y = xi - k * (1 + 2 * np.log(mu)), k * (pi + 4 * mu)
        h = np.sqrt(1 - a * a)
        R += blend * (h * X + a * Y - xi)
        z += blend * (1 - d - h - d / 2 + a * X - h * Y + 4 * k * mu - a * xi)
        phi = 2 * k * C * np.log1p(a / xi)
        f = np.column_stack((R, z, phi))
        s = arc(f)
        end = np.interp(self.width, R[mu > 2], s[mu > 2])
        out = CubicSpline(s, f)(self.spacing(end, d, Y[0]))
        out[-1, 0] = self.width
        return out

    def spacing(self, length, d, gap):
        first = self.h * min(1.0, 12 * d**1.5, 10 * gap)
        if first < 1.0e-7:
            raise ValueError(f"gap {gap}")
        return grid(length, first, self.growth, self.width * self.h * 2)

    def depart(self):
        # Expose an arc with a negative pressure mean, including the end panel.
        p = self.profile[:, 2]
        x = self.state
        j = len(p) - 1
        if x.inner is None:
            if len(p) < 5 or np.max(p[-4:-1]) >= 0:
                return False
            j -= 3
        elif p[j] >= 0:
            return False
        while j > 1 and p[j - 1] < 0:
            j -= 1
        if x.inner is None:
            gap = project(x.f[0], x.d, self.cyl)[1]
            if self.profile[-2, 1] - self.profile[j, 0] < self.a.patch * gap:
                return False
        new = self.wall[2 * j :: 2]
        if x.inner is None:
            x.inner = new
            self.onset = self.t
        else:
            x.inner = np.vstack((new[:-1], x.inner))
        return True

    def contact(self, x, side):
        d = x.d
        # The material endpoint travels with wall slip until tension recurs.
        # A forced late release may expose part of the cylindrical side.
        theta, gap = project(x.inner, d, side)
        keep = np.flatnonzero(gap[1:] <= 0)
        if len(keep):
            x.inner = x.inner[keep[-1] + 1 :]
        angle = project(x.inner[0], d, side)[0]
        x.inner[0, :2] = curve(angle, d, side)
        if len(x.inner) < 2:
            raise ArithmeticError("lost detached face")

    def freejet(self, x, rate):
        d = x.d
        side = self.cyl and getattr(self.a, "forced", False)
        self.contact(x, side)
        # Trim both sides at a nearly normal section of the outgoing sheet.
        a, b = x.inner, x.f
        ta, tb = a[-1, :2] - a[-2, :2], b[0, :2] - b[1, :2]
        t = ta / np.linalg.norm(ta) + tb / np.linalg.norm(tb)
        t /= np.linalg.norm(t)
        sep = a[-1, :2] - b[0, :2]
        gap = np.linalg.norm(sep)
        sa, sb = arc(a), arc(b)
        ua, ub = CubicSpline(sa, a), CubicSpline(sb, b)
        length = self.dt * self.a.jet * max(0.0, self.exitSpeed)
        skew = np.clip(sep @ t, -length, length)
        la, lb = min(length + skew / 2, sa[-1] / 3), length - skew / 2
        start, end = ua(sa[-1] - la), ub(lb)
        r = (a[-1, 0] + b[0, 0] + start[0] + end[0]) * 0.25
        delta = np.stack((a[-1, :2] - start[:2], b[0, :2] - end[:2])).mean(axis=0)
        span = 0.5 * (sep + start[:2] - end[:2])
        m = 2 * pi * r * (delta[0] * span[1] - delta[1] * span[0])
        u = 0.5 * (rate.inner[-1, :2] + rate.f[0, :2])
        self.out += [m, m * u[1], m * (0.5 * u @ u + self.G * 0.5 * (start[1] + end[1]))]
        h = min(self.h * 0.3, max(0.005, self.h * gap * 9))
        x.inner = ua(np.linspace(0, sa[-1] - la, max(4, 1 + round((sa[-1] - la) / h))))
        x.f = ub(lb + grid(sb[-1] - lb, h, self.growth, self.width * self.h * 2))
        for y in [x.inner, x.f]:
            y[3:-3] += (self.a.filter / 64) * np.diff(y, n=6, axis=0)
        if getattr(self.a, "guard", False):
            bearing, depth = project(x.inner, d, side)
            x.inner[depth < 0, :2] = curve(bearing[depth < 0], d, side)
        x.f[-1, 0] = self.width

    def velocity(self, f, s, w, flux):
        # Integrate the Dirichlet reaction against piecewise linear hats.
        def lump(r):
            half = r[s.ids[1::2]] / 2
            return r[s.ids[::2]] + np.r_[0.0, half] + np.r_[half, 0.0]

        un = lump(flux) / lump(s.load(1.0, w.size))
        deriv = CubicSpline(arc(f), f)(arc(f), 1)
        tr, tz, ut = (deriv / np.linalg.norm(deriv[:, :2], axis=1)[:, None]).T
        return ut * tr - un * tz, ut * tz + un * tr

    def mesh(self, state):
        d, f = state.d, state.f
        size = np.linalg.norm(f[0, :2] - f[1, :2])
        theta, gap = project(f[0], d, self.cyl)
        if state.inner is not None:
            theta = project(state.inner[0], d, self.cyl and getattr(self.a, "forced", False))[0]
            gap = np.linalg.norm(state.inner[-1, :2] - f[0, :2])
            size = min(size, self.h * 0.36)
        dist = grid(theta, size, self.growth, self.h)
        angles = theta - bisect(dist)[::-1]
        wall = curve(angles, d, self.cyl)
        s = arc(f)
        fs = CubicSpline(s, f)(bisect(s))
        cut = line(wall[-1], f[0, :2], max(1, round(gap / size)))
        w = self.width
        n = int(np.ceil(1 / (2 * self.h)))
        depth = getattr(self.a, "tankDepth", w)
        side = line(fs[-1, :2], (w, -depth), int(np.ceil(n * (depth / w))))
        floor = line((w, -depth), (0.0, -depth), n)
        heights = bisect(grid(depth - d, min(self.h, theta / 6), self.growth, 2 * w * self.h))
        axis = np.column_stack((np.zeros_like(heights), -d - heights))[::-1]
        if state.inner is not None:
            a = state.inner
            tab = CubicSpline(arc(a), a)(bisect(arc(a)))
            if getattr(self.a, "guard", False):
                cyl = self.cyl and getattr(self.a, "forced", False)
                bearing, depth = project(tab, d, cyl)
                tab[depth < 0, :2] = curve(bearing[depth < 0], d, cyl)
            cut = line(a[-1, :2], f[0, :2], max(1, round(gap / size)))
            water, traces = polygon(wall, tab[:, :2], cut, fs[:, :2], side, floor, axis)
            self.inner = traces.pop(1)
            self.tab = tab
        else:
            water, traces = polygon(wall, cut, fs[:, :2], side, floor, axis)
        return water, traces, fs, theta, gap, angles

    def endpoint(self, a, V, q, da):
        pass

    def compute(self, state):
        d, V, f = state.d, state.v, state.f
        G = self.G
        w, (b, c, s, side, bottom, axis), fs, angle, gap, theta = self.mesh(state)
        load = b.load(b.tr, w.size)
        free = state.inner is not None
        w.constrain(np.r_[self.inner.ids, s.ids] if free else s.ids)
        rel = fs[:, 2] + V * fs[:, 1]
        qexit = (3 * rel[0] - 4 * rel[1] + rel[2]) / np.linalg.norm(fs[2, :2] - fs[0, :2])
        if free:
            a = state.inner
            rel = self.tab[:, 2] + V * self.tab[:, 1]
            qa = (3 * rel[-1] - 4 * rel[-2] + rel[-3]) / np.linalg.norm(
                self.tab[-1, :2] - self.tab[-3, :2]
            )
            along = np.hypot(c.r - a[-1, 0], c.z - a[-1, 1]) / gap
            self.exitSpeed = (qa + qexit) / 2
            qexit = qa + (qexit - qa) * along
        inlet = c.load(qexit - V * c.tr, w.size)
        U = w.solve(np.r_[self.tab[:, 2], fs[:, 2]] if free else fs[:, 2], -V * load + inlet)
        flux = w.K @ U + V * load - inlet
        self.wall = np.column_stack((w.x[b.ids], U[b.ids]))
        w.constrain(
            np.r_[self.inner.ids[:-1], c.ids[:-1], s.ids] if free else np.r_[c.ids[:-1], s.ids]
        )
        ur, uz = self.velocity(f, s, w, flux)
        # Contact velocity from the trace, with the exact body normal condition.
        qwall = b.slope(U) + V * b.tz
        q = (U[b.ids[-3:]] @ np.array([1.0, -4.0, 3.0])) / (theta[-1] - theta[-3])
        alpha = min(angle, pi / 2) if self.cyl else angle
        q += V * np.sin(alpha)
        ur[-1] = 0.0
        speed2 = ur**2 + uz**2
        df = np.column_stack((ur, uz, speed2 / 2 - G * f[:, 1]))
        # Eulerian derivative. Surface divergence on wall integrated by parts.
        rhs = b.load(V * b.tr * qwall / b.ds, w.size, D)
        bc = CubicSpline(arc(f), -0.5 * speed2 - G * f[:, 1])(bisect(arc(f)))
        da = None
        if free:
            ar, az = self.velocity(a, self.inner, w, flux)
            ar[0], az[0] = q * np.cos(alpha), q * np.sin(alpha) - V
            da = np.column_stack((ar, az, 0.5 * (ar * ar + az * az) - G * a[:, 1]))
            innerBC = CubicSpline(arc(a), -0.5 * (ar * ar + az * az) - G * a[:, 1])(bisect(arc(a)))
            self.slip = qwall.mean(axis=1)
            self.panelCenters = (theta[2::2] + theta[:-1:2]) / 2
            self.endpoint(a, V, q, da)
            cutBC = np.linspace(innerBC[-1], bc[0], len(c.ids))
            psi = w.solve(np.r_[innerBC[:-1], cutBC[:-1], bc], rhs)
        else:
            psi = w.solve(np.r_[np.full(len(c.ids) - 1, bc[0]), bc], rhs)
        chi = w.solve(0.0, -load)
        wall2 = b.slope(U) ** 2 + (V * b.tr) ** 2
        p = -psi[b.i] @ N - 0.5 * wall2 - G * b.z
        f0 = np.sum(p * b.tr * b.area)
        added = -chi @ load
        acc = (self.mass * G - f0) / (self.mass + added) if self.a.free else 0.0
        p -= acc * (chi[b.i] @ N)
        force = np.sum(p * b.area * b.tr)
        self.lastPanel = np.sum(p[-1] * b.area[-1] * b.tr[-1]) * 2 / pi
        self.profile = np.column_stack(
            (theta[:-1:2], theta[2::2], p.mean(axis=1), qwall.mean(axis=1))
        )
        floor = np.sum(
            bottom.area * (-(psi + acc * chi)[bottom.i] @ N - 0.5 * bottom.slope(U) ** 2)
        )
        # Omit the stationary reference column from volume and potential energy.
        volume, pe = [
            sum(
                np.sum(j.z**k * j.tr * j.area)
                for j in ((b, self.inner, c, s) if free else (b, c, s))
            )
            for k in (1, 2)
        ]
        energy = 0.5 * (U @ (w.K @ U) + G * pe)
        momentum = w.x[:, 1] @ (w.K @ U)
        lengths = np.diff(arc(f))
        dt = min(self.a.cap, self.a.cfl * np.min(lengths / (1 + np.sqrt(speed2[:-1]))))
        # Relative transport through the moving normal section before trimming.
        T = np.array([np.cos(alpha), np.sin(alpha)])
        n = np.array([T[1], -T[0]])
        linear = self.cyl and angle > pi / 2
        h = (c.r - w.x[b.ids[-1], 0]) * n[0] + (c.z - w.x[b.ids[-1], 1]) * n[1]
        tip = np.array([ur[0], uz[0] + V])
        speed = (T @ tip) * (1 if linear else (1 + h) / (1 + gap))
        if free:
            dt = min(dt, self.a.cfl * np.min(np.diff(arc(a)) / (1 + np.hypot(ar[:-1], az[:-1]))))
            wr = ar[-1] + (ur[0] - ar[-1]) * along
            wz = az[-1] + (uz[0] - az[-1]) * along
            speed = -c.tz * wr + c.tr * (wz + V)
        dm = c.area * (qexit - speed)
        normal = h * (n @ tip) / gap
        uzcut = qexit * T[1] + normal * n[1] - V
        ke = 0.5 * ((qexit * T[0] + normal * n[0]) ** 2 + uzcut**2)
        if free:
            ke, uzcut = 0.5 * (wr**2 + wz**2), wz
        self.sweep = np.array([dm.sum(), (dm * uzcut).sum(), (dm * (ke + G * c.z)).sum()])
        # Signed force carried by each ring and by the part in tension.
        angleQ = theta[:-1:2, None] + (theta[2::2] - theta[:-1:2])[:, None] * (N[1] / 2 + N[2])
        ring = np.floor(angleQ * 36 / pi).astype(int)
        dl = p * b.area * b.tr * 2 / pi
        self.rings = np.bincount(ring.ravel(), dl.ravel(), minlength=36)[:36]
        thick = 0.0
        if angle > np.deg2rad(75):
            ts, hs = project(f, d, self.cyl)
            a75 = np.deg2rad(75.0)
            crossing = np.where((ts[:-1] >= a75) & (ts[1:] < a75))[0]
            if len(crossing):
                k = crossing[0]
                thick = hs[k] + (a75 - ts[k]) * (hs[k + 1] - hs[k]) / (ts[k + 1] - ts[k])
        diag = dict(
            L=force * 2 / pi,
            force=force,
            bottom=floor - G * volume,
            volume=volume,
            P=momentum,
            E=energy,
            added=added,
            angle=angle * 180 / pi,
            gap=gap,
            pmin=np.min(p) * self.a.speed**2,
            pole=p[0, 0],
            tip=p[-2].mean(),
            vmax=np.sqrt(speed2.max()),
            q=q,
            dt=dt,
            residual=w.residual,
            tension=dl[p < 0].sum(),
            past45=dl[angleQ > pi / 4].sum(),
            thick75=thick,
            dofs=w.size,
            inner=len(a) if free else 0,
            count=len(f),
            pitch=lengths[0],
        )
        return State(V, acc, df, da), diag

    def redistribute(self, rate):
        x = self.state
        f = x.f
        s = arc(f)
        theta, gaps = project(f, x.d, self.cyl)
        # Locate first radial maximum of the tongue in wall angle coordinates
        # looking back from the advancing end, then its first minimum.
        j = next(
            (
                i
                for i in range(1, len(f) - 1)
                if theta[i + 1] >= theta[i] and theta[i - 1] > theta[i]
            ),
            0,
        )
        spline = CubicSpline(s, f)
        trim = 0.0
        if j:
            u = s[j - 1 : j + 2] - s[j]
            a, b, _ = np.polyfit(u, theta[j - 1 : j + 2], 2)
            root = s[j] - b / (2 * a)
            trim = max(0.0, root - self.a.cut * project(spline(root), x.d, self.cyl)[1])
        if x.d > self.a.transition:
            trim = min(trim, self.a.drain * self.qexit * self.dt)
        if trim:
            # Thin-shell quadrature of the discarded segment.
            ends = np.r_[s[s < trim], trim]
            pts = (ends[1:] + ends[:-1]) / 2
            mid, depth = project(spline(pts), x.d, self.cyl)
            r = curve(mid, x.d, self.cyl)[:, 0]
            volume = r * depth * (1 + depth + depth**2 / 3)
            if self.cyl:
                volume = np.where(mid > pi / 2, depth * (1 + depth / 2), volume)
            m = -np.diff(project(spline(ends), x.d, self.cyl)[0]) * 2 * pi * volume
            u = CubicSpline(s, rate.f[:, :2])(pts)
            self.out += [
                m.sum(),
                m @ u[:, 1],
                m @ (0.5 * (u**2).sum(axis=1) + self.G * spline(pts)[:, 1]),
            ]
        new = self.spacing(s[-1] - trim, x.d, project(spline(trim), x.d, self.cyl)[1])
        x.f = spline(trim + new)
        # Symmetric sixth difference damps unresolved alternating modes.
        x.f[3:-3] += (self.a.filter / 64) * np.diff(x.f, n=6, axis=0)
        x.f[-1, 0] = self.width

    def run(self):
        writer = None
        checkpoint = os.getenv("SNAP")
        nextsnap = self.t
        while True:
            if checkpoint and self.t >= nextsnap:
                with open(checkpoint + f"-{self.t:.5f}", "wb") as stream:
                    pickle.dump(self, stream)
                nextsnap += 0.025
            x = self.state
            a, begin = self.compute(x)
            if self.a.release and self.depart():
                a, begin = self.compute(x)
            val = np.array([begin["volume"], begin["P"], begin["E"]])
            if not self.step:
                self.initial = val.copy()
            defect = val - self.initial + self.out + [0.0, self.impulse - self.tank, -self.work]
            data = dict(
                step=self.step,
                t=self.t,
                d=x.d,
                v=x.v,
                J=self.j0 + self.impulse,
                work=self.work,
                tank=self.tank,
                massOut=self.out[0],
                pOut=self.out[1],
                eOut=self.out[2],
                dm=defect[0],
                dp=defect[1],
                de=defect[2],
                **begin,
            )
            data.update({f"ring{i}": r for i, r in enumerate(self.rings)})
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=data)
                writer.writeheader()
            writer.writerow(data)
            if self.a.debug and self.step % 25 == 0:
                print("profile", self.t, self.profile[-15:], file=sys.stderr)
            if self.t >= self.a.end - 1.0e-12:
                if checkpoint:
                    with open(checkpoint + "-end", "wb") as stream:
                        pickle.dump(self, stream)
                break
            if self.step >= self.a.limit or begin["dt"] < 1.0e-10:
                raise ArithmeticError("time step")
            dt = min(begin["dt"], self.a.end - self.t)
            mid = x.advance(a, dt / 2)
            rate, diag = self.compute(mid)
            self.state = x.advance(rate, dt)
            self.t += dt
            self.impulse += dt * diag["force"]
            self.work += dt * diag["force"] * mid.v
            self.tank += dt * diag["bottom"]
            self.dt, self.qexit = dt, diag["q"]
            self.out += dt * self.sweep
            if self.state.inner is not None:
                self.freejet(self.state, rate)
            else:
                self.redistribute(rate)
            self.step += 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for arg, default in dict(
        speed=6.0,
        start=0.002,
        width=6.0,
        pitch=0.04,
        cut=0.85,
        cap=0.002,
        end=1.0,
        cfl=0.58,
        filter=0.55,
        transition=0.25,
        drain=0.2,
        jet=0.30,
        patch=2.0,
    ).items():
        parser.add_argument("--" + arg, default=default, type=float)
    parser.add_argument("--limit", type=int, default=100000)
    for arg in ("free", "cylinder", "release", "debug", "guard"):
        parser.add_argument("--" + arg, action="store_true")
    args = parser.parse_args()
    if os.getenv("RESUME"):
        with open(os.environ["RESUME"], "rb") as stream:
            run = pickle.load(stream)
        run.a = args
        run.cyl = args.cylinder
    else:
        run = Entry(args)
    run.run()
