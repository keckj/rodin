# Distributed under the Boost Software License, Version 1.0.
"""Advect the free boundary of a fitted three-dimensional water mesh."""

import argparse
import csv
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline, CubicHermiteSpline
from Flow import Entry, arc, grid, bisect, curve, project
from Meridian import N, D, line
from Volume import Volume
from Pocket import Pocket
from Moving import Moving

pi = np.pi
root = os.environ["Q1"]


def tangent(a):
    return np.stack((np.cos(a), np.sin(a)), axis=-1)


def normal(a):
    return np.stack((np.sin(a), -np.cos(a)), axis=-1)


def dot(a, b):
    return (a * b).sum(axis=-1)


class Sheet(Entry):
    def __init__(self, a):
        self.a = a
        self.h = a.pitch
        self.width = a.width
        self.growth = 0.105 * np.sqrt(a.pitch / 0.04)
        self.alpha = np.linspace(0, pi, a.sectors + 1)
        self.cos = np.cos(self.alpha)
        self.sin = np.sin(self.alpha)
        self.sin[[0, -1]] = 0.0
        self.m = len(self.alpha)
        self.oblique = a.case not in ("Z2", "Z4")
        self.G = (
            9.81
            * dict(Z2=0.02223, Z4=0.02964, E1=0.0035).get(a.case, 0)
            / (100 if self.oblique else 36)
        )
        if a.zero:
            self.G = 0.0
        if a.case == "Z4":
            t, d, v = np.loadtxt(root + "/cap.csv", skiprows=1, delimiter=",", usecols=(1, 2, 3)).T
            self.path = CubicHermiteSpline(t, d, v)
        self.t = a.start
        d, U, V, _, _ = self.motion(self.t)
        self.j0 = 4 / 3 * (3 * d) ** 1.5 * np.array([0.8 * U * d, 1.0])
        self.impulse = np.zeros(2)
        self.work = self.abswork = 0.0
        self.tank = np.zeros(2)
        self.out = np.zeros((3, 4))
        self.sectors = np.zeros((3, 2))
        self.f = np.tile(self.turnover(d), (self.m, 1, 1))
        self.f[:, :, 2] *= V + U * self.cos[:, None] * np.sqrt(3 * d) / 1.5
        self.step = 0
        self.pocket = Pocket(self.m, a.patch, a.margin, a.smooth) if a.patch else None
        self.collar = 0
        self.retries = 0
        self.lost = 0
        if a.moving:
            self.pocket = Moving(self.m, a.moving, a.smooth)
            self.pocket.upwind = a.upwind
            self.pocket.open = a.lip
            x = self.pocket.theta
            self.pocket.theta = x + a.grade * x * (1 - x)
        if self.pocket:
            self.pocket.linear = a.linear

    def motion(self, t):
        if self.a.case == "Z4":
            return float(self.path(t)), 0.0, float(self.path(t, 1)), 0.0, float(self.path(t, 2))
        return t, self.a.speed if self.oblique else 0.0, 1.0, 0.0, 0.0

    @staticmethod
    def adjoint(azload, vol):
        # Adjoint of the centered angular derivative in the trapezoidal norm.
        load = np.zeros_like(azload)
        edge = vol.weights[1:-1, None] * azload[1:-1] / (2 * vol.step)
        load[2:] += edge / vol.weights[2:, None]
        load[:-2] -= edge / vol.weights[:-2, None]
        return load

    def derivative(self, v):
        # Reflect the scalar data at y=0.
        out = np.zeros_like(v)
        out[1:-1] = (v[2:] - v[:-2]) * (self.a.sectors / (2 * pi))
        return out

    def mesh(self, f, d):
        h, w = self.h, self.width
        angle, gap = project(f[:, 0], d, False)
        if self.a.lip and np.min(gap - self.pocket.value[:, -1, 0]) <= 0:
            raise ValueError(f"sheet closes at outlet {gap - self.pocket.value[:, -1, 0]}")
        size = np.linalg.norm(f[:, 0, :2] - f[:, 1, :2], axis=1)
        if np.min(gap) <= 0 or angle.min() <= 0 or angle.max() >= pi / 2:
            raise ValueError(f"wet cap {angle} gap {gap}")
        dist = grid(angle.mean(), size.mean(), self.growth, h)
        q = bisect(dist)[::-1] / dist[-1]
        theta = angle[:, None] * (1 - q)
        if self.a.moving:
            theta = self.pocket.collar(angle, gap)
            self.collar = theta.shape[1] - 1
        elif self.pocket:
            fixed = self.pocket.collar(angle, gap)
            self.collar = len(fixed) - 1
            rest = angle - fixed[-1]
            dist = grid(rest.mean(), size.mean(), self.growth, self.pocket.h)
            q = bisect(dist)[::-1] / dist[-1]
            theta = np.column_stack(
                (np.tile(fixed[:-1], (self.m, 1)), angle[:, None] - rest[:, None] * q)
            )
        if self.a.align:
            # Extend the local gap scaling along each face over a few gaps.
            arcToTip = angle[:, None] - theta
            scale = (gap / gap.mean() - 1)[:, None]
            change = scale * arcToTip * np.exp(-arcToTip / (4 * gap.mean()))
            if self.pocket:
                change[:, : self.collar + 1] = 0.0
            change[:, 0] = 0.0
            theta -= change
        cut = max(1, round(gap.mean() / size.mean()))
        n = int(np.ceil(1 / (2 * h)))
        floor = line((w, -w), (0.0, -w), n)
        heights = bisect(grid(w - d, min(h, angle.mean() / 6), self.growth, 2 * w * h))
        axis = np.column_stack((np.zeros_like(heights), -d - heights))[::-1]
        sections, table = [], []
        for j in range(self.m if self.oblique else 1):
            wall = curve(theta[j], d, False)
            if self.pocket:
                idx = np.flatnonzero(self.pocket.active[j])
                wall[idx] += normal(theta[j, idx]) * self.pocket.value[j, idx, 0, None]
            s = arc(f[j])
            fs = CubicSpline(s, f[j])(bisect(s))
            if np.min(project(fs, d, False)[1]) < -1e-8:
                raise ValueError(f"intrusion {j}")
            table.append(fs)
            sections.append(
                [
                    wall,
                    line(wall[-1], fs[0, :2], cut),
                    fs[:, :2],
                    line(fs[-1, :2], (w, -w), n),
                    floor,
                    axis,
                ]
            )
        if not self.oblique:
            sections *= self.m
            table *= self.m
        try:
            vol = Volume(sections, self.a.map, self.a.full or self.pocket is not None)
        except ValueError as err:
            if not self.a.retry or "folded" not in str(err):
                raise
            self.retries += 1
            vol = self.rebuild(sections)
        return vol, np.array(table), angle, gap, theta

    def rebuild(self, sections):
        # Keep all interface vertices. First change connectivity and extension.
        # As a last resort straighten the curved elements on the outer free face.
        for chord in [False, True]:
            if chord:
                for sec in sections:
                    top = sec[2]
                    top[1::2] = (top[:-1:2] + top[2::2]) / 2
            for method in ["rear", "1", "harmonic", "front", "2", "0"]:
                try:
                    return Volume(sections, method, True)
                except ValueError as err:
                    if "folded" not in str(err):
                        raise
        raise ValueError("all extension and chord choices fold")

    def evaluate(self, f, t):
        d, U, V, ax, az = self.motion(t)
        vol, fs, angle, gap, theta = self.mesh(f, d)
        m, n = self.m, vol.n
        weights = vol.weights
        nr = m if self.oblique or self.a.full else 1

        # The same element map and data at every angle need just one boundary quadrature.
        def replicate(a):
            return np.array(a if nr == m else a * m)

        thetaA = self.derivative(theta)
        fsA = self.derivative(fs)
        wr = U * self.cos
        wa = -U * self.sin
        aq = self.derivative(angle)
        tipT, tipN = tangent(angle), normal(angle)
        length = np.linalg.norm(fs[:, 2, :2] - fs[:, 0, :2], axis=1)
        end = (3 * fs[:, 0, 2] - 4 * fs[:, 1, 2] + fs[:, 2, 2]) / length
        W = np.stack((wr, -V * np.ones(m)), axis=-1)
        q = end - dot(W, tipT)
        # Extrapolate meridional longitudinal speed and azimuthal trace to the outlet.
        tipUa = (fsA[:, 0, 2] - dot(fsA[:, 0, :2], W + q[:, None] * tipT)) / fs[:, 0, 0]
        load = []
        for j, (b, c, s, side, bottom, axis) in enumerate(vol.parts[:nr]):
            wn = -wr[j] * b.tz - V * b.tr
            through = q[j] + dot(W[j], tipT[j]) - aq[j] / np.sin(angle[j]) * tipUa[j]
            load.append(b.load(wn, n) + c.load(through, n))
        load = replicate(load)
        extra = self.pocket.boundary(b) if self.pocket else None
        phi = vol.solve(s.ids, fs[:, :, 2], load, extra)
        flux = vol.apply(phi) - load

        # Use the weak normal reaction, including the angular slope of the surface.
        def lump(r):
            half = r[s.ids[1::2]] / 2
            return r[s.ids[::2]] + np.r_[0.0, half] + np.r_[half, 0.0]

        if self.a.correct:
            for j, (b, c, s, side, bottom, axis) in enumerate(vol.parts):
                Q = lump(flux[j])[0] / lump(s.load(1.0, n))[0]
                surface = f[j]
                ar = arc(surface)
                deriv = CubicSpline(ar, surface)(0.0, 1)
                tr, tz, us = deriv / np.linalg.norm(deriv[:2])
                dr, dz, dp = fsA[j, 0] / surface[0, 0]
                beta = -tz * dr + tr * dz
                ua = (dp - us * (tr * dr + tz * dz) - Q * beta) / (1 + beta**2)
                un = Q + beta * ua
                ur, uz = us * tr - un * tz, us * tz + un * tr
                projected = dot(tipT[j], np.array([ur, uz]) - W[j])
                dq = self.a.correct * (projected - q[j])
                da = self.a.correct * (ua - tipUa[j])
                load[j] += c.load(dq - aq[j] / np.sin(angle[j]) * da, n)
                q[j] += dq
                tipUa[j] += da
            phi = vol.solve(s.ids, fs[:, :, 2], load, extra)
            flux = vol.apply(phi) - load

        vel, rate, bc = [], [], []
        dt = self.a.cap
        for j, (b, c, s, side, bottom, axis) in enumerate(vol.parts[:nr]):
            surface = f[j]
            Q = lump(flux[j]) / lump(s.load(1.0, n))
            ar = arc(surface)
            deriv = CubicSpline(ar, surface)(ar, 1)
            tr, tz, us = (deriv / np.linalg.norm(deriv[:, :2], axis=1)[:, None]).T
            dr, dz, dp = (fsA[j, ::2] / surface[:, 0, None]).T
            beta = -tz * dr + tr * dz
            ua = (dp - us * (tr * dr + tz * dz) - Q * beta) / (1 + beta**2)
            un = Q + beta * ua
            ur, uz = us * tr - un * tz, us * tz + un * tr
            ur[-1] = 0.0
            speed2 = ur**2 + uz**2 + ua**2
            vel.append(np.column_stack((ur, uz, ua)))
            # The meridian translates with the pole. Subtract angular chart motion.
            rel = ua - wa[j]
            df = np.column_stack(
                (
                    ur - wr[j] - dr * rel,
                    uz - dz * rel,
                    speed2 / 2 - self.G * surface[:, 1] - dp * rel,
                )
            )
            df[-1, 0] = 0.0
            df[-1, 1:] -= (ur[-1] - wr[j] - dr[-1] * rel[-1]) * np.array([tz[-1], us[-1]]) / tr[-1]
            rate.append(df)
            bc.append(CubicSpline(ar, -speed2 / 2 - self.G * surface[:, 1])(bisect(ar)))
            dt = min(
                dt, self.a.cfl * np.min(np.diff(ar) / (1 + np.linalg.norm(df[:-1, :2], axis=1)))
            )
        vel, rate, bc = map(replicate, (vel, rate, bc))
        # Wall divergence in meridian and azimuth, integrated by parts.
        phiA = self.derivative(phi[:, b.ids])
        wallRhs, angular, wall2 = [], [], []
        for j, (b, c, s, side, bottom, axis) in enumerate(vol.parts[:nr]):
            wn = -wr[j] * b.tz - V * b.tr
            ut = b.slope(phi[j])
            qt = ut - wr[j] * b.tr + V * b.tz
            ids = np.arange(len(b.ids) - 2)[:, None][::2] + np.arange(3)
            slope = (thetaA[j, ids] @ N) / b.r
            ua = (phiA[j, ids] @ N) / b.r - slope * ut
            qa = ua - wa[j]
            wall2.append(ut**2 + ua**2 + wn**2)
            normalAcc = -ax * self.cos[j] * b.tz - az * b.tr
            wallRhs.append(b.load(normalAcc, n) - b.load(wn * (qt - slope * qa) / b.ds, n, D))
            angular.append(b.load(wn * qa / b.r, n))
        rhs, azload = replicate(wallRhs), replicate(angular)
        # Transpose of centered differentiation for even test functions.
        rhs -= self.adjoint(azload, vol)
        fixed = np.r_[c.ids[:-1], s.ids]
        vals = np.column_stack((np.repeat(bc[:, :1], len(c.ids) - 1, axis=1), bc))
        gas = self.pocket.velocity(self, vol, theta, phi, flux, W, wa) if self.pocket else None
        psi = vol.solve(fixed, vals, rhs, gas)
        sideA = self.derivative(phi[:, side.ids])
        floorA = self.derivative(phi[:, bottom.ids])
        loadZones, geometry, tank, escape, move, pressure = [], [], [], [], [], []
        wall2 = replicate(wall2)
        nr = m
        for j, (b, c, s, side, bottom, axis) in enumerate(vol.parts[:nr]):
            p = -(psi[j, b.i] @ N) - 0.5 * wall2[j] - self.G * b.z
            wet = b.area.sum()
            if self.pocket:
                dry = np.flatnonzero(self.pocket.active[j, 1::2])
                p[dry] = 0.0
                wet -= b.area[dry].sum()
            pressure.append(p.mean(axis=1))
            brake, lift = b.tz * self.cos[j], b.tr
            force = p * b.area
            sector = np.abs(brake) >= np.maximum(b.tz * self.sin[j], lift)
            zone = np.where(sector, np.where(brake > 0, 0, 2), 1)
            loadZones.append(
                np.stack(
                    [
                        np.bincount(zone.ravel(), (force * v).ravel(), minlength=3)
                        for v in [brake, lift]
                    ],
                    axis=1,
                )
            )
            anomaly, head = [sum(np.sum(y.z**k * y.tr * y.area) for y in (b, c, s)) for k in (1, 2)]
            geometry.append([anomaly, head, wet, (np.minimum(p, 0) * b.area).sum()])

            # Subtract the undisturbed column, including hydrostatic pressure at the sides.
            def angularSpeed(part, derivative):
                return (
                    derivative[j, np.arange(len(part.ids) - 2)[::2, None] + np.arange(3)]
                    @ N
                    / part.r
                )

            vs = side.slope(phi[j])
            vas = angularSpeed(side, sideA)
            T = 0.5 * (vs**2 + vas**2)
            lateral = (
                np.sum(side.area * (-psi[j, side.i] @ N - T))
                - pi * self.G * self.width * f[j, -1, 1] ** 2
            )
            floor = np.sum(
                bottom.area
                * (
                    -psi[j, bottom.i] @ N
                    - 0.5 * (bottom.slope(phi[j]) ** 2 + angularSpeed(bottom, floorA) ** 2)
                )
            )
            tank.append([-self.cos[j] * lateral, floor - self.G * anomaly])
            vside = -wr[j] * side.area
            move.append(
                [
                    -wr[j] * 2 * pi * self.width * f[j, -1, 1],
                    np.sum(vside * (-self.sin[j] * vas)),
                    np.sum(vside * (-vs)),
                    np.sum(vside * T) - wr[j] * pi * self.width * self.G * f[j, -1, 1] ** 2,
                ]
            )
            # Relative transport before the cut retreats back towards the root.
            y = np.hypot(c.r, c.z + d - 1) - 1
            rel = rate[j, 0, :2] - np.array([0.0, -V])
            speed = (1 + y) / (1 + gap[j]) * dot(tipT[j], rel)
            dm = c.area * (q[j] - speed - aq[j] / np.sin(angle[j]) * (tipUa[j] - wa[j]))
            transverse = y / gap[j] * dot(tipN[j], vel[j, 0, :2] - W[j])
            if self.a.lip and self.pocket.active[j, -1]:
                low = self.pocket.value[j, -1, 0]
                ratio = (y - low) / (gap[j] - low)
                transverse = (
                    ratio * dot(tipN[j], vel[j, 0, :2] - W[j])
                    + (1 - ratio) * self.pocket.normalSpeed[j]
                )
            cutVel = W[j] + q[j] * tipT[j] + transverse[..., None] * tipN[j]
            ux = cutVel[..., 0] * self.cos[j] - tipUa[j] * self.sin[j]
            ke = (dot(cutVel, cutVel) + tipUa[j] ** 2) / 2
            escape.append(
                [
                    dm.sum(),
                    (dm * ux).sum(),
                    (dm * cutVel[..., 1]).sum(),
                    (dm * (ke + self.G * c.z)).sum(),
                ]
            )
        force = np.tensordot(weights, replicate(loadZones), axes=1)
        volume, head, area, tension = weights @ replicate(geometry)
        Kphi = flux + load
        Pz = weights @ dot(vol.x[:, :, 1], Kphi)
        Px = weights @ (self.cos * dot(vol.x[:, :, 0], Kphi))
        energy = 0.5 * (weights @ dot(phi, Kphi) + self.G * head)
        p = replicate(pressure)
        # Record terminal tension away from the single atmospheric end panel.
        patch = np.zeros(m)
        for j in range(m):
            k = p.shape[1] - 2
            while k > 0 and p[j, k] < 0:
                k -= 1
            if p.shape[1] - 2 - k >= 3:
                patch[j] = (theta[j, -3] - theta[j, 2 * k + 2]) / gap[j]
        # Identify interior tensile bands even when positive pressure remains at the root.
        band = np.zeros(m)
        for j in np.flatnonzero(p[:, :-1].min(axis=1) < 0):
            cuts = np.flatnonzero(np.diff(np.r_[False, p[j, :-1] < 0, False])).reshape(-1, 2)
            for lo, hi in cuts:
                if hi - lo >= 3:
                    band[j] = max(band[j], (theta[j, 2 * hi] - theta[j, 2 * lo]) / gap[j])
        sector, panel = np.unravel_index(p[:, :-1].argmin(), p[:, :-1].shape)
        if (
            self.a.save
            and self.t == t
            and (
                self.step % 100 == 0
                or t >= self.a.end - 1e-12
                or (self.a.release and band.max() >= 2.0)
                or (self.a.moving and (self.step % 10 == 0 or p[-1, -3:].max() < 0))
            )
        ):
            np.savez_compressed(
                "surface-%06d.npz" % self.step,
                t=t,
                theta=theta,
                p=p,
                f=f,
                vel=vel,
                gap=gap,
                q=q,
                wall=vol.x[:, b.ids],
                active=self.pocket.active if self.pocket else [],
            )
        stats = dict(
            openNodes=self.pocket.active.sum() if self.pocket else 0,
            thickness=self.pocket.value[:, :, 0].max() if self.pocket else 0.0,
            intrusion=self.pocket.worst if self.pocket else 0.0,
            recontacts=self.pocket.collisions if self.pocket else 0,
            volume=volume,
            Px=Px,
            Pz=Pz,
            E=energy,
            area=area,
            tension=tension,
            pitch=length.min(),
            minGap=gap.min(),
            lipGap=gap[-1] - self.pocket.value[-1, -1, 0] if self.a.lip else gap[-1],
            lipLift=self.pocket.value[-1, -1, 0] if self.a.lip else 0.0,
            maxGap=gap.max(),
            angleFront=angle[0],
            angleRear=angle[-1],
            rim=f[0, :, 1].max(),
            wake=f[-1, :, 1].min(),
            pmin=p.min(),
            rearRim=p[-1, -1],
            rearStrip=p[-1, -3:].max(),
            dryEnd=int(self.pocket.active[-1, -2]) if self.a.moving else 0,
            patch=patch.max(),
            band=band.max(),
            tensileSector=band.argmax(),
            pInside=p[sector, panel],
            pAzimuth=self.alpha[sector],
            pTheta=theta[sector, 2 * panel + 1],
            qmin=q.min(),
            qRear=q[-1],
            qMeasured=dot(tipT[-1], vel[-1, 0, :2] - W[-1]),
            qFront=q[0],
            outerRear=gap[-1],
            intoTurn=-dot(tipT[-1], CubicSpline(arc(f[-1]), f[-1])(0.0, 1)[:2]),
            chordInto=-dot(tipT[-1], f[-1, 1, :2] - f[-1, 0, :2]) / length[-1],
            retries=self.retries,
            qmax=q.max(),
            dt=dt,
            residual=vol.residual,
            dofs=vol.n * m - (m - 1) * len(vol.axis),
            ratio=vol.ratio,
        )
        return dict(
            pressure=p,
            trace=phi[:, b.ids],
            collar=self.collar,
            df=rate,
            vel=vel,
            force=force,
            tank=weights @ replicate(tank),
            sweep=weights @ replicate(escape),
            moving=weights @ replicate(move),
            weights=weights,
            diag=stats,
            V=np.array([U, V]),
            q=q,
        )

    def trim(self, mid, dt):
        d = self.motion(self.t)[0]
        nr = self.m if self.oblique else 1
        curves, offsets, lengths, gaps = [], [], [], []
        for j in range(nr):
            f = self.f[j]
            s = arc(f)
            theta = project(f, d, False)[0]
            candidates = np.flatnonzero((theta[2:] >= theta[1:-1]) & (theta[:-2] > theta[1:-1])) + 1
            shape = CubicSpline(s, f)
            offset = 0.0
            if len(candidates):
                i = candidates[0]
                r = slice(i - 1, i + 2)
                a, b, _ = np.polyfit(s[r] - s[i], theta[r], 2)
                root = s[i] - b / (2 * a)
                offset = max(0.0, root - self.a.cut * project(shape(root), d, False)[1])
            if d > 0.25:
                offset = min(offset, max(0.0, 0.20 * mid["q"][j] * dt))
            if offset > 0:
                ends = np.r_[s[s < offset], offset]
                pts = (ends[1:] + ends[:-1]) / 2
                th, depth = project(shape(pts), d, False)
                area = np.sin(th) * depth * (1 + depth + depth**2 / 3)
                if self.a.lip:
                    low = self.pocket.value[j, -1, 0]
                    area -= np.sin(th) * low * (1 + low + low**2 / 3)
                    if np.any(area <= 0):
                        raise ValueError("sheet faces meet at trim")
                mass = -np.diff(project(shape(ends), d, False)[0]) * 2 * pi * area
                v = CubicSpline(s, mid["vel"][j])(pts)
                ux = (
                    v[:, 0] * self.cos[j] - v[:, 2] * self.sin[j]
                    if self.oblique
                    else np.zeros(len(pts))
                )
                self.out[0] += (mid["weights"][j] if self.oblique else 1.0) * np.array(
                    [
                        mass.sum(),
                        mass @ ux,
                        mass @ v[:, 1],
                        mass @ (0.5 * dot(v, v) + self.G * shape(pts)[:, 1]),
                    ]
                )
            curves.append(shape)
            offsets.append(offset)
            lengths.append(s[-1] - offset)
            gaps.append(project(shape(offset), d, False)[1])
        new = self.spacing(np.mean(lengths), d, min(gaps))
        res = []
        if self.a.align:
            new = self.spacing(np.mean(lengths), d, np.mean(gaps))
        for j in range(nr):
            local = new
            if self.a.align:
                local = new * (
                    1 + (gaps[j] / np.mean(gaps) - 1) * np.exp(-new / (4 * np.mean(gaps)))
                )
            y = curves[j](offsets[j] + local * (lengths[j] / local[-1]))
            y[3:-3] += (self.a.filter / 64) * np.diff(y, n=6, axis=0)
            y[-1, 0] = self.width
            res.append(y)
        self.f = np.array(res if self.oblique else res * self.m)

    def run(self):
        writer = None
        previous = None
        stageRes = 0.0
        stagePatch = 0.0
        if self.a.resume:
            with np.load(self.a.resume) as saved:
                for key in saved.files:
                    v = saved[key]
                    if v.ndim == 0:
                        v = v.item()
                    if key == "pocketValue":
                        self.pocket.value = v
                    elif key == "pocketActive":
                        self.pocket.active = v
                    elif key == "initial":
                        initial = v
                    else:
                        setattr(self, key, v)
        while True:
            d, U, V, ax, az = self.motion(self.t)
            if self.a.save:
                state = {
                    k: getattr(self, k)
                    for k in (
                        "step",
                        "t",
                        "f",
                        "out",
                        "impulse",
                        "work",
                        "abswork",
                        "sectors",
                        "tank",
                    )
                }
                if self.pocket:
                    state.update(pocketValue=self.pocket.value, pocketActive=self.pocket.active)
                if self.step:
                    state["initial"] = initial
                np.savez("state.npz", **state)
            first = self.evaluate(self.f, self.t)
            if self.pocket and self.pocket.expose(first):
                first = self.evaluate(self.f, self.t)
            a = first["diag"]
            if self.a.retry:
                fluxRear = 0.0
                if previous is not None:
                    lastTime, lastAngle, lastSpeed, lastRadius = previous
                    velocity = (a["angleRear"] - lastAngle) / (self.t - lastTime)
                    fluxRear = 0.5 * (a["qRear"] + lastSpeed) - velocity * (
                        1 + 0.25 * (a["lipLift"] + a["outerRear"] + lastRadius)
                    )
                previous = self.t, a["angleRear"], a["qRear"], a["lipLift"] + a["outerRear"]
                a["outward"] = fluxRear
                self.lost = self.lost + 1 if fluxRear < 0 else 0
            state = np.array([a[k] for k in ["volume", "Px", "Pz", "E"]])
            if self.step == 0:
                initial = state
            defect = (
                state
                - initial
                + self.out.sum(axis=0)
                + np.array(
                    [
                        0.0,
                        -self.impulse[0] - self.tank[0],
                        self.impulse[1] - self.tank[1],
                        -self.work,
                    ]
                )
            )
            data = dict(
                step=self.step,
                t=self.t,
                d=d,
                U=U,
                V=V,
                B=self.j0[0] + self.impulse[0],
                L=self.j0[1] + self.impulse[1],
                FB=first["force"][:, 0].sum(),
                FL=first["force"][:, 1].sum(),
                work=self.work,
                absWork=self.abswork,
                tankX=self.tank[0],
                tankZ=self.tank[1],
                stageRes=stageRes,
                stagePatch=stagePatch,
                **a,
            )
            data.update(zip(["dm", "dx", "dz", "de"], defect))
            for channel, row in zip(["trim", "sweep", "side"], self.out):
                data.update(zip([channel + k for k in ["M", "X", "Z", "E"]], row))
            for name, pair in zip(["front", "belly", "rear"], self.sectors):
                data.update(zip([name + "B", name + "L"], pair))
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=data, lineterminator="\n")
                writer.writeheader()
            writer.writerow(data)
            if self.step % 50 == 0:
                sys.stdout.flush()
            if np.any(np.abs(defect) > [0.005, 0.02, 0.02, 0.02]):
                raise ArithmeticError("absolute balance")
            if self.a.retry and self.lost >= 5:
                raise ArithmeticError("persistent rear inflow through the cut")
            if self.a.retry and a["intoTurn"] < 0 and a["chordInto"] < 0:
                raise ArithmeticError("rear outlet has no overturned branch")
            if self.a.release and (a["band"] >= 2 or a["qmin"] <= 0):
                raise ArithmeticError("attached topology lost")
            if self.t >= self.a.end - 1e-12 or self.step >= self.a.limit:
                break
            dt = min(a["dt"], self.a.end - self.t)
            if self.t < 0.03 - 1.0e-12 and self.a.end > 0.03:
                dt = min(dt, 0.03 - self.t)
            if dt < 1.0e-10:
                raise ArithmeticError("time step")
            if self.pocket:
                old = self.pocket.value.copy()
                if self.a.moving:
                    angle0 = project(self.f[:, 0], d, False)[0]
                    predicted = self.f[:, 0] + dt / 2 * first["df"][:, 0]
                    angle1 = project(predicted, self.motion(self.t + dt / 2)[0], False)[0]
                    self.pocket.advance(old, dt / 2, False, angle1 - angle0)
                else:
                    self.pocket.step(old, dt / 2, False)
            mid = self.evaluate(self.f + dt / 2 * first["df"], self.t + dt / 2)
            stageRes = mid["diag"]["residual"]
            stagePatch = mid["diag"]["patch"]
            if self.pocket:
                if not self.a.moving:
                    self.pocket.step(old, dt, True)
            self.f += dt * mid["df"]
            self.t += dt
            self.sectors += dt * mid["force"]
            inc = dt * mid["force"].sum(axis=0)
            self.impulse += inc
            self.work += inc @ mid["V"]
            self.abswork += abs(inc @ mid["V"])
            self.tank += dt * mid["tank"]
            self.out[1] += dt * mid["sweep"]
            self.out[2] += dt * mid["moving"]
            self.trim(mid, dt)
            if self.a.moving:
                angle1 = project(self.f[:, 0], self.motion(self.t)[0], False)[0]
                self.pocket.advance(old, dt, True, angle1 - angle0)
            self.step += 1


def options():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=["Z2", "Z4", "E1"])
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--resume")
    parser.add_argument("--correct", type=float, default=0.0)
    parser.add_argument("--retry", action="store_true")
    parser.add_argument("--lip", choices=["reaction", "extend"])
    parser.add_argument("--grade", type=float, default=0.0)
    parser.add_argument("--upwind", type=float, default=0.0)
    parser.add_argument("--moving", type=int, default=0)
    parser.add_argument("--smooth", type=float, default=0.0)
    parser.add_argument("--align", action="store_true")
    parser.add_argument("--linear", action="store_true")
    parser.add_argument("--patch", type=float, default=0.0)
    parser.add_argument("--margin", type=float, default=4.0)
    parser.add_argument("--zero", action="store_true")
    parser.add_argument("--release", action="store_true")
    parser.add_argument("--map", default="harmonic")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--limit", type=int, default=30000)
    parser.add_argument("--sectors", type=int, default=4)
    for k, v in dict(
        start=0.005,
        end=0.2,
        pitch=0.05,
        width=6.0,
        cut=0.85,
        cap=0.002,
        cfl=0.58,
        filter=0.55,
        speed=3.0,
    ).items():
        parser.add_argument("--" + k, type=float, default=v)
    return parser


if __name__ == "__main__":
    Sheet(options().parse_args()).run()
