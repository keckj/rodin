# Distributed under the Boost Software License, Version 1.0.
"""Mixed Eulerian-Lagrangian entry. All coordinates and potentials are in the lab."""
from dataclasses import dataclass
import argparse
import csv
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from Meridian import polygon, line, N, D

pi = np.pi
M = .578/(1000*.02223**3)


def arc(x):
    return np.r_[0., np.cumsum(np.linalg.norm(np.diff(x[:, :2], axis=0), axis=1))]


def grid(length, first, growth, cap):
    # Geometric progression until cap. Avoid vanishing terminal elements.
    k = max(0, int(np.ceil(np.log(cap/first)/np.log1p(growth))))
    s = np.expm1(np.arange(k+1)*np.log1p(growth))*(first/growth)
    if s[-1] < length:
        s = np.r_[s, s[-1]+cap*np.arange(1, 2+int((length-s[-1])/cap))]
    n = max(1, np.searchsorted((s[1:]+s[:-1])/2, length))
    return s[:n+1]*(length/s[n])


def bisect(x):
    return np.interp(np.arange(2*len(x)-1)/2, np.arange(len(x)), x)


def curve(theta, d, cylinder):
    return np.stack((np.sin(theta), 1-d-np.cos(theta)), axis=-1) if not cylinder else np.stack(
        (np.sin(np.minimum(theta, pi/2)), 1-d-np.cos(np.minimum(theta, pi/2))
         + np.maximum(0., theta-pi/2)), axis=-1)


def project(x, d, cylinder):
    r, z = x[..., 0], x[..., 1]+d-1
    theta, gap = np.arctan2(r, -z), np.hypot(r, z)-1
    if cylinder:
        return np.where(z > 0, pi/2+z, theta), np.where(z > 0, r-1, gap)
    return theta, gap


@dataclass
class State:
    d: float
    v: float
    f: np.ndarray

    def advance(self, rate, dt):
        return State(self.d+dt*rate.d, self.v+dt*rate.v, self.f+dt*rate.f)


class Entry:
    def __init__(self, a):
        self.a = a
        self.G = 9.81*.02223/a.speed**2
        self.cyl = a.cylinder
        self.h = a.pitch
        self.width = a.width
        self.growth = .105*np.sqrt(self.h/.04)
        self.t = d = a.start
        self.j0 = 4*(3*d)**1.5/3
        v = 1+self.G*d-self.j0/M if a.free else 1.
        self.state = State(d, v, self.turnover(d))
        self.out = np.zeros(3)
        self.impulse = self.work = self.tank = 0.
        self.step = 0

    def turnover(self, d):
        a = np.sqrt(3*d)
        C = 1.5/a
        k = a/(2*pi**2*C**2)
        mu = np.geomspace(np.tan(np.deg2rad(8.)/2),
                          np.sqrt(self.width/k), 2000)
        xi = k*mu**2
        R = a+xi
        t = a/R
        z = R**2*((3-2*t**2)*np.arcsin(t)-3*t*np.sqrt(1-t*t))/(3*pi)
        blend = np.exp(-xi/a)
        # Match the leading outer square root and the local wall direction.
        X, Y = xi-k*(1+2*np.log(mu)), k*(pi+4*mu)
        h = np.sqrt(1-a*a)
        R += blend*(h*X+a*Y-xi)
        z += blend*(1-d-h-d/2 + a*X - h*Y + 4*k*mu-a*xi)
        phi = 2*k*C*np.log1p(a/xi)
        f = np.column_stack((R,z,phi))
        s = arc(f)
        end = np.interp(self.width, R[mu>2], s[mu>2])
        out = CubicSpline(s, f)(self.spacing(end, d, Y[0]))
        out[-1,0] = self.width
        return out

    def spacing(self, length, d, gap):
        first = self.h*min(1., 12*d**1.5, 10*gap)
        if first < 1.e-7:
            raise ValueError(f'gap {gap}')
        return grid(length, first, self.growth, self.width*self.h*2)

    def mesh(self, state):
        d, v, f = state.d, state.v, state.f
        size = np.linalg.norm(f[0,:2]-f[1,:2])
        theta, gap = project(f[0], d, self.cyl)
        dist = grid(theta, size, self.growth, self.h)
        angles = theta-bisect(dist)[::-1]
        wall = curve(angles, d, self.cyl)
        s = arc(f)
        fs = CubicSpline(s, f)(bisect(s))
        cut = line(wall[-1], f[0, :2], max(1, round(gap/size)))
        w = self.width
        n = int(np.ceil(1/(2*self.h)))
        side = line(fs[-1, :2], (w, -w), n)
        floor = line((w, -w), (0., -w), n)
        heights = bisect(grid(w-d, min(self.h, theta/6), self.growth, 2*w*self.h))
        axis = np.column_stack((np.zeros_like(heights), -d-heights))[::-1]
        water, traces = polygon(wall, cut, fs[:, :2], side, floor, axis)
        if self.a.debug and self.step % 10 == 0:
            print(self.step,theta,gap, np.round((f[:8]-f[0])/gap,4),file=sys.stderr)
        return water, traces, fs, theta, gap, angles

    def compute(self, state):
        d, V, f = state.d, state.v, state.f
        G = self.G
        w, (b, c, s, side, bottom, axis), fs, angle, gap, theta = self.mesh(state)
        load = b.load(b.tr, w.size)
        w.constrain(s.ids)
        rel = fs[:,2]+V*fs[:,1]
        qexit = (3*rel[0]-4*rel[1]+rel[2])/np.linalg.norm(fs[2,:2]-fs[0,:2])
        inlet = c.load(qexit-V*c.tr,w.size)
        U = w.solve(fs[:,2], -V*load+inlet)
        flux = w.K@U+V*load-inlet
        w.constrain(np.r_[c.ids[:-1], s.ids])
        # Integrate the Dirichlet reaction against piecewise linear hats.
        def lump(r):
            half = r[s.ids[1::2]]/2
            return r[s.ids[::2]]+np.r_[0.,half]+np.r_[half,0.]
        un = lump(flux)/lump(s.load(1., w.size))
        deriv = CubicSpline(arc(f), f)(arc(f), 1)
        tr, tz, ut = (deriv/np.linalg.norm(deriv[:, :2], axis=1)[:,None]).T
        ur, uz = ut*tr-un*tz, ut*tz+un*tr
        # Contact velocity from the trace, with the exact body normal condition.
        qwall = b.slope(U)+V*b.tz
        q = (U[b.ids[-3:]]@np.array([1.,-4.,3.]))/(theta[-1]-theta[-3])
        alpha = min(angle, pi/2) if self.cyl else angle
        q += V*np.sin(alpha)
        ur[-1] = 0.
        speed2 = ur**2+uz**2
        df = np.column_stack((ur, uz, speed2/2-G*f[:,1]))
        # Eulerian derivative. Surface divergence on wall integrated by parts.
        rhs = b.load(V*b.tr*qwall/b.ds, w.size, D)
        bc = CubicSpline(arc(f), -.5*speed2-G*f[:,1])(bisect(arc(f)))
        psi = w.solve(np.r_[np.full(len(c.ids)-1, bc[0]), bc], rhs)
        chi = w.solve(0., -load)
        wall2 = b.slope(U)**2+(V*b.tr)**2
        p = -psi[b.i]@N-.5*wall2-G*b.z
        f0 = np.sum(p*b.tr*b.area)
        added = -chi@load
        acc = (M*G-f0)/(M+added) if self.a.free else 0.
        p -= acc*(chi[b.i]@N)
        force = np.sum(p*b.area*b.tr)
        floor = np.sum(bottom.area*(-(psi+acc*chi)[bottom.i]@N-.5*bottom.slope(U)**2))
        # Omit the stationary reference column from volume and potential energy.
        volume, pe = [sum(np.sum(j.z**k*j.tr*j.area) for j in (b,c,s)) for k in (1,2)]
        energy = .5*(U@(w.K@U)+G*pe)
        momentum = w.x[:,1]@(w.K@U)
        lengths = np.diff(arc(f))
        dt = min(self.a.cap, self.a.cfl*np.min(lengths/(1+np.sqrt(speed2[:-1]))))
        diag = dict(L=force*2/pi, force=force, bottom=floor-G*volume, volume=volume,
                    P=momentum, E=energy, added=added, angle=angle*180/pi, gap=gap,
                    pmin=np.min(p)*self.a.speed**2, pole=p[0,0], tip=p[-2].mean(),
                    vmax=np.sqrt(speed2.max()), q=q, dt=dt, residual=w.residual,
                    dofs=w.size, count=len(f), pitch=lengths[0])
        return State(V, acc, df), diag

    def redistribute(self, rate):
        x = self.state
        f = x.f
        s = arc(f)
        theta, gaps = project(f, x.d, self.cyl)
        # Locate first radial maximum of the tongue in wall angle coordinates
        # looking back from the advancing end, then its first minimum.
        j = next((i for i in range(1,len(f)-1) if theta[i+1] >= theta[i] and
                  theta[i-1] > theta[i]), 0)
        spline = CubicSpline(s, f)
        trim = 0.
        if j:
            u = s[j-1:j+2]-s[j]
            a, b, _ = np.polyfit(u, theta[j-1:j+2], 2)
            root = s[j]-b/(2*a)
            trim = max(0., root-self.a.cut*project(spline(root), x.d, self.cyl)[1])
        if trim:
            # Thin-shell quadrature of the discarded segment.
            ends = np.r_[s[s < trim], trim]
            pts = (ends[1:]+ends[:-1])/2
            mid, depth = project(spline(pts), x.d, self.cyl)
            r = curve(mid, x.d, self.cyl)[:,0]
            m = -np.diff(project(spline(ends),x.d,self.cyl)[0])*2*pi*r*depth*(1+depth)
            u = CubicSpline(s,rate.f[:,:2])(pts)
            self.out += [m.sum(), m@u[:,1], m@(.5*(u**2).sum(axis=1)+self.G*spline(pts)[:,1])]
        new = self.spacing(s[-1]-trim, x.d, project(spline(trim), x.d, self.cyl)[1])
        x.f = spline(trim+new)
        # Symmetric sixth difference damps unresolved alternating modes.
        x.f[3:-3] += (self.a.filter/64)*np.diff(x.f, n=6, axis=0)
        x.f[-1,0] = self.width

    def run(self):
        while True:
            x = self.state
            a, begin = self.compute(x)
            val = np.array([begin['volume'], begin['P'], begin['E']])
            if not self.step:
                initial = val.copy()
            defect = val-initial+self.out+[0.,self.impulse-self.tank,-self.work]
            data = dict(step=self.step, t=self.t, d=x.d, v=x.v, J=self.j0+self.impulse,
                        work=self.work, tank=self.tank, massOut=self.out[0], pOut=self.out[1],
                        eOut=self.out[2], dm=defect[0], dp=defect[1], de=defect[2], **begin)
            if not self.step:
                writer = csv.DictWriter(sys.stdout, fieldnames=data)
                writer.writeheader()
            writer.writerow(data)
            if self.t >= self.a.end-1.e-12:
                break
            if self.step >= self.a.limit or begin['dt'] < 1.e-10:
                raise ArithmeticError('time step')
            dt = min(begin['dt'], self.a.end-self.t)
            mid = x.advance(a, dt/2)
            rate, diag = self.compute(mid)
            self.state = x.advance(rate, dt)
            self.t += dt
            self.impulse += dt*diag['force']
            self.work += dt*diag['force']*mid.v
            self.tank += dt*diag['bottom']
            self.redistribute(rate)
            self.step += 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for arg, default in dict(speed=6., start=.002, width=6., pitch=.04, cut=.85, cap=.002,
                             end=1., cfl=.58, filter=.55).items():
        parser.add_argument('--'+arg, default=default, type=float)
    parser.add_argument('--limit', type=int, default=100000)
    for arg in ('free', 'cylinder', 'release', 'debug'):
        parser.add_argument('--'+arg, action='store_true')
    Entry(parser.parse_args()).run()
