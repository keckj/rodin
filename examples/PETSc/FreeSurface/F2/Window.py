# Distributed under the Boost Software License, Version 1.0.
"""A horizontal moving window on the exact normal impact. Retain laboratory momentum."""
import numpy as np
from scipy.spatial import cKDTree
from Fraction import UnitMesh,grid,norm,dot,support,kick,geometric,portion

def periodic(h,side):
    # Match boundary triangles by translation, preserving local area orientation.
    seam = np.arange(len(h.f))
    corners = h.x[h.f]
    for j in (0,1):
        ids = np.flatnonzero(h.bound & (corners[:,:,j]==0).all(axis=1))
        other = np.flatnonzero(h.bound & (corners[:,:,j]==side).all(axis=1))
        vec = np.eye(3)[j]*side
        dist,order = cKDTree(h.center[other]).query(h.center[ids]+vec)
        assert norm(dist)<1.e-12 and len(np.unique(order))==len(ids)==len(other)
        assert norm(corners[ids]+vec-corners[other[order]])<1.e-12
        seam[other[order]] = ids
    take,indices = np.unique(seam,return_inverse=True)
    h.ids = indices.ravel()[h.ids]
    h.f = h.f[take]
    h.center = h.center[take]
    h.left = np.full(len(take),len(h.ids))
    h.right = np.full(len(take),-1)
    np.minimum.at(h.left,h.ids,np.arange(len(h.ids)))
    np.maximum.at(h.right,h.ids,np.arange(len(h.ids)))
    h.bound = h.left==h.right
    h.face = h.avg.reshape(-1,3)[h.left]
    assert norm((h.face+h.avg.reshape(-1,3)[h.right])[~h.bound])<1.e-12
    assert (np.bincount(h.ids)<=2).all()
    # Use the same periodically repeated stencil in each copy of a cell.
    centre = h.x[h.t].mean(axis=1)
    copies = np.array([[a,b,0] for a in range(-1,2) for b in range(-1,2)])*side
    tiled = (centre[None,:,:]+copies[:,None,:]).reshape(-1,3)
    radius,near = cKDTree(tiled).query(centre,k=32)
    d = tiled[near]-centre[:,None,:]
    # Compact weights vanish at the stencil boundary, including distance ties.
    weights = (1-(radius/radius[:,-1:])**2)**2
    adj = d.transpose(0,2,1)*weights[:,None,:]
    h.fit = np.linalg.solve(adj@d,adj)
    h.near = near%len(h.t)
    node = h.x.copy()
    node[:,:2] %= side
    h.labels = np.unique(node,axis=0,return_inverse=True)[1].ravel()

def simulate(case,method,n,k,gap,end,beta="0",orientation="axial",test="touch",gravity="0",width="2",sub="1"):
    dt = 1/(n*k)
    g = float(gravity)
    speed = 1-.5*g*gap
    side = int(width)/n
    axis = np.arange(int(width)+1)/n
    x,t = grid([axis,axis,np.arange(5*n//4+1)/n])
    h = UnitMesh(x,t,dt=dt)
    periodic(h,side)
    h.w[:,0] = -float(beta)
    h.sweep = h.dt*h.avg[:,:,0]*h.w[0,0]
    assert norm(h.sweep.sum(axis=1))<1.e-12
    wall = h.bound & (h.center[:,2]==0)
    port = h.bound & ~wall
    assert (h.center[port,2]>1).all()
    factor = 1/side**2
    m = h.v*portion(x[t,2]-gap)
    u = np.zeros_like(h.avg[:,0])
    u[m>0,2] = -speed
    assert abs(m.sum()*factor-1)<1.e-12
    total = exported = energy_in = energy_out = 0.
    history = []
    with open("progress","w") as log:
        for i in range(round(end/dt)):
            before = .5*m@dot(u,u)
            gravity_work = -g*dt*m@(u[:,2]-.5*g*dt)
            u[m>0,2] -= g*dt
            active,rec = support(h,m,wall,orientation)
            if test=="full":
                active[wall] = m[h.left[wall]//4]>=(1-1.e-12)*h.v[h.left[wall]//4]
            if method=="slip":
                active = wall
            post,p,r = kick(h,m,u,wall,port,active)
            rate = r.pop("rate")
            reaction = -p[wall]@h.face[wall,2]*factor
            if method in ("slip","plane","both"):
                if method=="both":
                    rate = (h.dt*dot(h.avg,post[:,None,:])-h.sweep).ravel()
                new,v,s = h.transport(m,post,rate,port,True)
            elif int(sub)>1:
                # Preserve the pressure clock and divide only the sweeps.
                from copy import copy
                part = copy(h)
                part.dt = dt/int(sub)
                part.sweep = h.sweep/int(sub)
                new,v = m,post
                for j in range(int(sub)):
                    if j:
                        _,rec = support(part,new,wall,orientation)
                    new,v,stats = geometric(part,new,v,port,rec,method)
                    if not j:
                        s = stats
                    else:
                        for key,value in stats.items():
                            if key in ("mixing","export","donor_loss","limited"):
                                s[key] += value
                            else:
                                s[key] = max(s[key],value)
            else:
                new,v,s = geometric(h,m,post,port,rec,method)
            total += reaction
            exported += s["export"]
            energy_in += gravity_work+r["wall"]
            energy_out += s["mixing"]+r["projection"]
            energy = .5*new@dot(v,v)
            # These column tests have a dry free end. Record any export.
            balance = new@v*factor-np.array([0.,0.,total-speed-g*dt*(i+1)])
            row = dict(time=(i+1)*dt,impulse=reaction,cumulative=total,initial=1.,
                       mass_error=abs((new.sum()+exported)*factor-1),total_momentum=norm(balance),
                       total_energy=abs((energy+energy_out-energy_in)*factor-.5*speed**2),
                       gravity_work=gravity_work,gravity_error=abs(before+gravity_work-.5*m@dot(u,u)),
                       tail_mass=factor*new[x[t,2].mean(axis=1)>1].sum(),
                       wall_min=float(np.min(m[h.left[wall]//4]/h.v[h.left[wall]//4])),
                       wet=active.sum(),loaded=(p[wall]>0).sum(),**r,**s)
            history.append(row)
            m,u = new,v
            print(i+1,total,row["wall_min"],row["loaded"],s["over"],r["kkt"],file=log,flush=True)
    return history
