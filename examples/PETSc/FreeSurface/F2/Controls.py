# Distributed under the Boost Software License, Version 1.0.
"""Repeat F1 pressure, piston, sliver and divider with F2 projection and transfer."""
import numpy as np
from Fraction import UnitMesh,dot,norm,kick,support,geometric,grid,volume

def simulate(case,method,n,k,gap,end,thin="0"):
    axis = np.linspace(0,1,n+1)
    z = axis.copy()
    if int(thin):
        z[-2] = 1.-10.**(-int(thin))
    removed = 0.
    if method=="merge" and z[-1]-z[-2]<.5/n:
        # Merge a stationary initial sliver before pressure assembly. Water
        # is at rest with uniform unit density on both sides of the plane.
        original,cells = grid([axis,axis,z])
        removed = z[-1]-z[-2]
        z = np.delete(z,-2)
        assert abs(volume(original,cells).sum()-1)<1.e-13
    gate = case=="gate"
    exact = case=="harmonic"
    x,t = grid([np.linspace(-1,1,2*n+1) if gate else axis,axis,z])
    m = volume(x,t)
    u = np.zeros((len(t),3))
    if gate:
        left = x[t,0].mean(axis=1)<0
        seam = np.flatnonzero(x[:,0]==0)
        separated = t.copy()
        label = np.arange(len(x))
        label[seam] = len(x)+np.arange(len(seam))
        separated[~left] = label[t[~left]]
        split = np.vstack([x,x[seam]])
        u[:,0] = np.where(left,1.,-.25)
    dt = .01 if gate else 1/k
    def at(j):
        y = x.copy()
        y[:,2] += (1-x[:,2])*.1*(j*dt)**2
        return y
    initial = m.sum()
    exported = total = leak = 0.
    history = []
    for i in range(k):
        closed = gate and i%2==0
        if gate:
            h = UnitMesh(split,separated,dt=dt) if closed else UnitMesh(x,t,dt=dt)
            divider = (h.x[h.f,0]==0).all(axis=1)
            assert (h.bound[divider]==closed).all()
        elif exact:
            h = UnitMesh(x,t)
            h.w[:,2] = (x[:,2]==0)*(1+.5*np.cos(np.pi*x[:,0]))
            h.sweep = dot(h.avg,h.w[h.f].mean(axis=1)[h.ids].reshape(-1,4,3))
        else:
            h = UnitMesh(at(i),t,at(i+1),dt)
        port = h.bound & (h.center[:,2]==1.)
        wall = h.bound & ~port
        active,rec = support(h,m,wall,"ls")
        post,p,r = kick(h,m,u,wall,port,active)
        r.pop("rate")
        base = wall & (h.x[h.f,2]==h.x[:,2].min()).all(axis=1)
        reaction = -p[base]@h.face[base,2]
        total += reaction
        if exact:
            a,b,z = h.center[base].T
            target = 1+.5*np.cos(np.pi*a)*np.tanh(np.pi)/np.pi
            a,b,z = x[t].mean(axis=1).T
            ref = np.column_stack([.5*np.sin(np.pi*a)*np.sinh(np.pi*(1-z))/np.cosh(np.pi),np.zeros_like(z),
                         1+.5*np.cos(np.pi*a)*np.cosh(np.pi*(1-z))/np.cosh(np.pi)])
            return [dict(time=1.,impulse=reaction,cumulative=total,volume=0.,over=0.,
                     force_error=abs(total-1),work_error=abs(r["wall"]-1-.125*np.tanh(np.pi)/np.pi),
                     velocity_rms=np.sqrt(m@dot(post-ref,post-ref)),wall_rms=np.sqrt(np.mean((p[base]-target)**2)),**r)]
        if gate and i==0:
            alt = u.copy()
            alt[~left] *= 2.
            v,q,_ = kick(h,m,alt,wall,port,active)
            j = left[h.left//4]
            leak = max(norm((v-post)[left]),norm((q-p)[j]))
        new,v,s = geometric(h,m,post,port,rec,"aperture" if method=="implicit" else "prism")
        exported += s["export"]
        flux = norm(h.flux[divider]) if gate else 0.
        row = dict(time=(i+1)/k,impulse=reaction,cumulative=total,
                   initial=initial,mass_error=abs(new.sum()+exported-initial),minV=h.v.min(),removed=removed,
                   closed_flux=flux if closed else 0.,reopen=0. if closed else flux,leak=leak,
                   speed_error=0. if gate else norm(v-[0,0,.2*(i+.5)*dt]),
                   impulse_error=0. if gate else abs(total-.2*(1-.1/3)),**r,**s)
        history.append(row)
        m,u = new,v
    return history
