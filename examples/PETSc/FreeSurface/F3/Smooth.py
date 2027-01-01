# Distributed under the Boost Software License, Version 1.0.
"""Transverse shear transported along z. P0 errors are relative to analytic averages."""
from math import comb
import numpy as np
from scipy.spatial import cKDTree
from Fraction import UnitMesh,dot,norm,volume,geometric
from Cut import lattice,merge

def seams(h,dims):
    keys = np.arange(len(h.f))
    corners = h.x[h.f]
    h.periods = np.zeros(3)
    for j in range(dims):
        width = h.x[:,j].max()
        h.periods[j] = width
        a = np.flatnonzero(h.bound & (corners[:,:,j]==0).all(axis=1))
        b = np.flatnonzero(h.bound & (corners[:,:,j]==width).all(axis=1))
        delta = np.eye(3)[j]*width
        d,match = cKDTree(h.center[b]).query(h.center[a]+delta)
        assert norm(d)<1.e-12 and len(np.unique(match))==len(a)==len(b)
        assert norm(corners[a]+delta-corners[b[match]])<1.e-12
        keys[b[match]] = a
    ids,inv = np.unique(keys,return_inverse=True)
    h.ids = inv.ravel()[h.ids]
    h.f,h.center = h.f[ids],h.center[ids]
    h.left = np.full(len(ids),len(h.ids))
    h.right = np.full(len(ids),-1)
    np.minimum.at(h.left,h.ids,np.arange(len(h.ids)))
    np.maximum.at(h.right,h.ids,np.arange(len(h.ids)))
    h.bound = h.left==h.right
    h.face = h.avg.reshape(-1,3)[h.left]
    assert norm((h.face+h.avg.reshape(-1,3)[h.right])[~h.bound])<1.e-12

def profile(z,wall,uniform):
    if uniform:
        return np.full_like(z,.125)
    if wall:
        return np.where(abs(z-.25)<.4,.2*np.cos(np.pi*(z-.25)/.8)**4,0.)
    return .2*np.sin(2*np.pi*z)

def exact(x,t,shift,wall,uniform):
    z = x[t,2]-shift
    a,b = z.min(axis=1),z.max(axis=1)
    k = (z>a[:,None]).sum(axis=1)
    # The sum of the upper barycentric coordinates is Beta(k,4-k).
    # Split the integral at the ends of the compact support.
    mid = [a,b]
    if wall:
        mid[1:1] = [np.clip(v,a,b) for v in (-.15,.65)]
    nodes,w = np.polynomial.legendre.leggauss(12)
    factor = np.array([3*comb(2,j) for j in range(3)])[k-1]
    result = np.zeros((len(t),3))
    result[:,2] = 1.
    for left,right in zip(mid,mid[1:]):
        z = (left+right)[:,None]/2+(right-left)[:,None]*nodes/2
        q = (z-a[:,None])/(b-a)[:,None]
        shape = q**(k[:,None]-1)*(1-q)**(3-k[:,None])
        result[:,1] += factor*(right-left)/(2*(b-a))*((shape*profile(z,wall,uniform))@w)
    return result

def simulate(case,method,n,k,gap,end,kind,carrier):
    wall = kind=="wall"
    uniform = carrier=="uniform"
    moving = kind=="moving"
    dx,dt = 1/n,1/(k*n)
    planes = np.arange(n+1)*dx
    x,t = lattice(dx,planes)
    u = exact(x,t,0.,wall,uniform)
    m = volume(x,t)
    initial = .5*m@dot(u,u)
    factor = 1/(2*dx)**2
    P0 = m@u
    shift = 1.25 if moving else 1.
    history = []
    outP = np.zeros(3)
    outM = outE = adv = capacity = remap = 0.
    for i in range(round(end/dt)):
        merge_stats = dict(merge_loss=0.,merge_error=0.,merge_mass=0.,merge_momentum=0.)
        if wall and planes[1]-planes[0]<=dx/2+1.e-14:
            x,t,m,u,merge_stats = merge(x,t,planes,m,u,dx)
            planes = np.delete(planes,1)
        if wall or i==0:
            y = x.copy()
            if wall:
                y[y[:,2]==planes[0],2] = (i+1)*dt
            h = UnitMesh(x,t,y,dt)
            seams(h,2 if wall else 3)
            if moving:
                h.w[:] = [.5,0.,-.25]
                h.sweep = dt*dot(h.avg,h.w[0])
            port = h.bound & (h.center[:,2]==1.)
            assert not wall or port.any()
        if carrier!="computed":
            # Continuous P1 transverse velocity, divergence free in every tetrahedron.
            z = x[:,2]+.5*dt*h.w[:,2]-(i*shift+.5)*dt
            values = profile(z,wall,uniform)[t]
            h.carrier = np.zeros_like(h.avg)
            h.carrier[:,:,2] = 1.
            h.carrier[:,:,1] = (values.sum(axis=1)[:,None]-values)/3
            assert norm(dot(h.avg,h.carrier).sum(axis=1))<1.e-13
        m,u,s = geometric(h,m,u,port,None,method)
        if wall:
            x = y
            planes[0] = (i+1)*dt
        outP += h.out_P
        outE += h.out_E
        outM += s["export"]
        adv += s["donor_loss"]
        capacity += s["mixing"]-s["donor_loss"]
        remap += merge_stats["merge_loss"]
        t1 = (i+1)*dt
        delta = u-exact(x,t,t1*shift,wall,uniform)
        e = np.sqrt(dot(delta,delta))
        kinetic = .5*m@dot(u,u)
        row = dict(time=t1,impulse=0.,cumulative=0.,rms=np.sqrt(m@e**2/m.sum()),l1=m@e/m.sum(),
                   linf=e.max(),gcl=h.gcl,adv=adv*factor,capacity=capacity*factor,remap=remap*factor,
                   ke=kinetic*factor,initial=initial*factor,outE=outE*factor,
                   mass_error=abs((m.sum()+outM)*factor-1),momentum=norm(m@u+outP-P0)*factor,
                   ledger=abs(initial-kinetic-outE-adv-capacity-remap)*factor,**s,**merge_stats)
        history.append(row)
    print("errors",kind,carrier,row["rms"],row["l1"],row["linf"],"loss",adv*factor,capacity*factor,remap*factor)
    return history
