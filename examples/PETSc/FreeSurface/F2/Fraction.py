# Distributed under the Boost Software License, Version 1.0.
"""F1 volume fraction with rigid approach paths."""
import csv
import numpy as np
from scipy import sparse as sp
from Water import Mesh,grid,volume,norm,dot,obstacle

def portion(level):
    """Fraction on the positive side of a linear cut in a tetrahedron."""
    a,b,c,d = np.sort(level).T
    result = (a>=0).astype(float)
    one = (c<0)&(d>0)
    result[one] = np.prod([d[one]/(d[one]-x[one]) for x in (a,b,c)],axis=0)
    three = (a<0)&(b>=0)
    result[three] = 1-np.prod([a[three]/(a[three]-x[three]) for x in (b,c,d)],axis=0)
    two = (b<0)&(c>=0)&(d>0)
    ca,cb,da,db = [u[two]/(u[two]-v[two]) for u in (c,d) for v in (a,b)]
    result[two] = ca*cb+ca*(1-cb)*db+(1-ca)*da*db
    return result

def column(case,n,gap,width,phase,tilt):
    side = 1 if width>0 else abs(width)/n
    axis = np.linspace(0,side,abs(width)+1)
    z = np.arange(5*n//4+1)/n
    if phase:
        z = np.r_[0.,z[:-1]+phase/n,z[-1]]
    x,t = grid([axis,axis,z])
    if tilt:
        inside = (x[:,2]>0)&(x[:,2]<1+gap)
        shift = ((np.rint(x[:,0]*n)+np.rint(x[:,1]*n))%2)*2-1
        x[inside,2] += tilt*shift[inside]/n
        assert volume(x,t).min()>0
    z = x[:,2]
    base = z.copy()
    if case=="piston":
        def at(time):
            y = x.copy()
            y[:,2] = z+time*(1-z/(1+gap))
            return y
    else:
        def at(time):
            return x
    return x,t,at,base,1./side**2

def simulate(case,method,n,k,gap,end,width="2",phase="0",tilt="0"):
    dt = 1/(k*n)
    count = round(end/dt)
    cap = case=="cap"
    if cap:
        x,t,at,labels,factor = sector(n,gap)
    else:
        x,t,at,labels,factor = column(case,n,gap,(-2 if width=="iso" else int(width)),float(phase),float(tilt))
    h = None
    if case!="column":
        path = paths(at,t,count,dt)
    m = volume(x,t)*portion(x[t,2]-(0 if cap else gap))
    u = np.zeros((len(t),3))
    if case=="column":
        u[m>0,2] = -1.
    initial = m.sum()
    history = []
    total = exported = 0.
    with open("progress","w") as log:
        for i in range(count):
            if case!="column":
                h = path(i)
            elif h is None:
                h = UnitMesh(at(i*dt),t,at((i+1)*dt),dt)
            if i==0:
                if float(tilt):
                    assert case=="column" and not float(phase)
                    h.layer = np.rint(h.x[h.t,2]*n).min(axis=1).astype(int)
                wall = h.bound & (labels[h.f]==0).all(axis=1)
                port = h.bound & (labels[h.f]==labels.max()).all(axis=1)
                if cap:
                    r = np.linalg.norm(x[:,:2],axis=1)
                    port |= h.bound & (np.abs(r[h.f]-.75)<1.e-12).all(axis=1)
                assert wall.any() and port.any() and not (wall & port).any()
                print("cells",len(t),"initial",initial*factor,"wall",wall.sum(),"port",port.sum(),flush=True)
            active = wall.copy()
            if method in ("plane","both","instant","swept","aperture","prism"):
                active,reconstruction = support(h,m,wall,case)
            if cap or method!="raw":
                post,p,r = kick(h,m,u,wall,port,active)
            else:
                post,p,f,rate,r = h.impulse("face",m,u,port|(wall&~active),slack=True)
            reaction = -p[wall]@h.face[wall,2]*factor
            if cap or method!="raw":
                rate = r.pop("rate")
            if method in ("flow","both"):
                rate = (h.dt*dot(h.avg,post[:,None,:])-h.sweep).ravel()
            if method in ("instant","swept","aperture","prism"):
                new,v,s = geometric(h,m,post,port,reconstruction,method)
            else:
                new,v,s = h.transport(m,post,rate,port,True)
            total += reaction
            if not cap:
                tail = h.x[h.t,2].mean(axis=1)>1+1.e-14
                r.update(tail_mass=factor*new[tail].sum(),tail_momentum=-factor*new[tail]@v[tail,2],
                         residual_momentum=-factor*new@v[:,2],last_fill=(new/h.new)[-1])
                if i+1 in (round(gap/dt),count):
                    np.savetxt(f"state-{i+1}.csv",np.column_stack([h.x[h.t,2].mean(axis=1),h.new,new,v]),
                               delimiter=",",header="z,V,m,vx,vy,vz")
            exported += s["export"]
            row = dict(time=(i+1)*dt,impulse=reaction,cumulative=total,initial=initial*factor,
                       mass_error=abs(new.sum()+exported-initial)*factor,
                       wall_min=float(np.min(m[h.left[wall]//4]/h.v[h.left[wall]//4])),
                       wet=active.sum(),loaded=(p[wall]>0).sum(),**r,**s)
            history.append(row)
            m,u = new,v
            print(i+1,total,row["wall_min"],row["loaded"],s["over"],r["kkt"],file=log,flush=True)
    return history

def sector(n,gap):
    """Reflect a wedge bounded by meridional planes. Merge the axial vertices."""
    m = int(.75*n)
    a = np.pi/(4*n)
    x,t = grid([np.arange(m+1)/n,[-a,a],np.linspace(0,1,n+1)])
    r,theta,s = x.T
    idx = np.arange(len(x))
    idx[(r==0)&(theta>0)] -= n+1
    t = idx[t]
    t = t[(np.diff(np.sort(t),axis=1)>0).all(axis=1)]
    idx,t = np.unique(t,return_inverse=True)
    t = t.reshape(-1,4)
    r,theta,s = x[idx].T
    top = -gap-(1-np.sqrt(1-r*r))
    def at(time):
        return np.column_stack([r*np.cos(theta),r*np.sin(theta),s+(1-s)*(top+time)])
    return at(0),t,at,s,4*n

from scipy.sparse.linalg import spsolve
import Water
def lcp(A,b):
    # Same scaled free-set equations as F1. Permit long activation fronts.
    if not len(b):
        return np.empty(0),0.,0
    if b.max()<=0:
        return np.zeros_like(b),0.,0
    d = 1/np.sqrt(A.diagonal())
    assert np.isfinite(d).all()
    D = sp.diags(d)
    H = (D@A@D).tocsc()
    g = d*b
    mask = np.ones(len(g),bool)
    visited = set()
    for iteration in range(1,2*len(g)+5):
        y = np.zeros_like(g)
        if mask.any():
            y[mask] = spsolve(H[:,mask][mask,:],g[mask])
        if not np.isfinite(y).all():
            raise ValueError("singular pressure support")
        res = g-H@y
        new = y+res > 0
        change = new!=mask
        if not change.any() or norm((y+res)[change])<1.e-16:
            break
        key = np.packbits(new).tobytes()
        if key in visited:
            if norm(np.minimum(y,-res))<1.e-13:
                break
            raise ValueError(f"active cycle {iteration} {norm(np.minimum(y,-res))}")
        visited.add(key)
        mask = new
    else:
        raise ValueError("free set iteration exhausted")
    p = np.maximum(0,d*y)
    return p,norm(np.minimum(p,A@p-b)),iteration

Water.obstacle = lcp

def kick(h,m,u,wall,port,active,body=None):
    # Reflecting sides carry only an unconstrained normal reaction.
    mirror = h.bound & ~wall & ~port
    cell = h.left[mirror]//4
    s = h.face[mirror]
    normal = s/np.linalg.norm(s,axis=1)[:,None]
    proj = np.broadcast_to(np.eye(3),(len(m),3,3)).copy()
    for j in range(len(cell)):
        i = cell[j]
        v = proj[i]@normal[j]
        if v@v>1.e-16:
            proj[i] -= np.outer(v,v)/(v@v)
    pre = np.einsum("ijk,ik->ij",proj,u)
    # S2 pressure resolution. All liquid remains in transport.
    wet = m>1.e-12*h.v
    free = ~h.bound | active
    free[h.ids.reshape(-1,4)[~wet].ravel()] = False
    ids = h.ids.reshape(-1,4)
    area = np.linalg.norm(h.avg,axis=2)
    budget = np.maximum(0,h.v-m)[:,None]*area/area.sum(axis=1)[:,None]
    mobility = proj*np.divide(1,m,out=np.zeros_like(m),where=wet)[:,None,None]
    block = h.avg@mobility@h.avg.transpose(0,2,1)
    mat = sp.coo_matrix((block.ravel(),(np.repeat(ids,4,axis=1).ravel(),np.tile(ids,(1,4)).ravel())),
                       shape=(len(h.f),len(h.f))).tocsc()
    rhs = np.bincount(h.ids,weights=(dot(h.avg,pre[:,None,:])-(h.sweep+budget)/h.dt).ravel())
    if body is not None:
        # A translating body adds one velocity unknown to the projection.
        skin,mass = body
        z = sp.csc_matrix((h.face[:,2]*skin)[:,None])
        mat += z@z.T/mass
    p = np.zeros(len(h.f))
    p[free],res,it = lcp(mat[:,free][free,:],rhs[free])
    load = (p[ids][:,:,None]*h.avg).sum(axis=1)
    post = pre-np.einsum("ijk,ik->ij",mobility,load)
    symmetry = m[:,None]*(post-u)+load
    work = -(p[ids]*h.sweep).sum()/h.dt
    change = .5*m@(dot(post,post)-dot(u,u))
    loss = .5*m@dot(post-u,post-u)+(p[ids]*budget).sum()/h.dt
    if body is not None:
        delta = (p[skin]@h.face[skin,2])/mass
        work -= .5*mass*delta**2
        loss += .5*mass*delta**2
    balance = (m[:,None]*(post-u)).sum(axis=0)+p[wall]@h.face[wall]-symmetry.sum(axis=0)
    defect = max(norm(balance),norm(symmetry[:,2]),abs(symmetry[:,2].sum()))
    rate = (h.dt*dot(h.avg,post[:,None,:])-h.sweep-budget).ravel()
    if body is not None:
        rate[h.left[skin]] -= h.dt*delta*h.face[skin,2]
    violation = np.maximum(0,np.bincount(h.ids,weights=rate)[~port]).max(initial=0)
    return post,p,dict(iterations=it,kkt=res,wall=work,projection=work-change,ledger=abs(work-change-loss),
                       momentum=defect,min_p=p.min(),max_p=p.max(),gcl=h.gcl,rate=rate,flux_excess=violation)

def support(h,m,wall,case):
    # Positive side n.x >= offset is wet. Resolve to the S2 fractional tolerance.
    c = m/h.v
    active = np.zeros(len(h.f),bool)
    active[wall] = c[h.left[wall]//4]>=1-1.e-12
    ix = np.flatnonzero((c>1.e-12)&(c<1-1.e-12))
    if not len(ix):
        return active,None
    centre = h.x[h.t].mean(axis=1)
    if case=="cap":
        from scipy.spatial import cKDTree
        rz = np.column_stack([np.linalg.norm(centre[:,:2],axis=1),centre[:,2]])
        # Linear regression over two radial and depth layers of tetrahedra.
        near = cKDTree(rz).query(rz[ix],k=24)[1]
        d = rz[near]-rz[ix,None,:]
        slope = np.linalg.solve(d.transpose(0,2,1)@d,d.transpose(0,2,1)@(c[near]-c[ix,None])[:,:,None])[:,:,0]
        slope[np.linalg.norm(slope,axis=1)<1.e-12] = [0,1]
        direction = np.column_stack([slope[:,0],np.zeros(len(ix)),slope[:,1]])
    elif case=="wls":
        direction = np.einsum("ijk,ik->ij",h.fit[ix],c[h.near[ix]]-c[ix,None])
        length = np.linalg.norm(direction,axis=1)
        direction[length<1.e-12] = [0,0,1]
        direction /= np.linalg.norm(direction,axis=1)[:,None]
    elif case=="ls":
        from scipy.spatial import cKDTree
        near = cKDTree(centre).query(centre[ix],k=24)[1]
        d = centre[near]-centre[ix,None,:]
        gram = d.transpose(0,2,1)@d
        rhs = d.transpose(0,2,1)@(c[near]-c[ix,None])[:,:,None]
        try:
            direction = np.linalg.solve(gram,rhs)[:,:,0]
        except np.linalg.LinAlgError:
            # The 24 nearest centres can be coplanar in a graded far field.
            bad = np.linalg.matrix_rank(gram)<3
            direction = np.empty((len(ix),3))
            direction[~bad] = np.linalg.solve(gram[~bad],rhs[~bad])[:,:,0]
            direction[bad] = (np.linalg.pinv(d[bad])@(c[near[bad]]-c[ix[bad],None])[:,:,None])[:,:,0]
            print("rank deficient stencils",bad.sum(),flush=True)
        length = np.linalg.norm(direction,axis=1)
        direction[length<1.e-12] = [0,0,1]
        direction /= np.linalg.norm(direction,axis=1)[:,None]
    elif case=="grad":
        # Lumped P0 to P1 projection and Rodin P1 gradients.
        nodes = h.labels[h.t] if hasattr(h,"labels") else h.t
        lump = np.bincount(nodes.ravel(),weights=np.repeat(h.v,4))
        projected = np.bincount(nodes.ravel(),weights=np.repeat(m,4))/lump
        direction = np.einsum("ni,nij->nj",projected[nodes[ix]],h.grad[ix])
        length = np.linalg.norm(direction,axis=1)
        direction[length<1.e-12] = [0,0,1]
        direction /= np.linalg.norm(direction,axis=1)[:,None]
    else:
        # Column symmetry fixes the normal line. Orient it toward higher fill.
        _,layer = np.unique(h.x[h.t,2].min(axis=1),return_inverse=True)
        layer = getattr(h,"layer",layer.ravel())
        avg = np.bincount(layer,weights=m)/np.bincount(layer,weights=h.v)
        slope = np.diff(np.r_[0.,avg,0.])
        sign = np.where((slope[:-1]+slope[1:])>=0,1.,-1.)
        sign[0] = 1.
        direction = np.column_stack([np.zeros((len(ix),2)),sign[layer[ix]]])
    # Bisect the volume of a clipped tetrahedron.
    level = dot(h.x[h.t[ix]],direction[:,None,:])
    lo = level.min(axis=1)
    hi = level.max(axis=1)
    for _ in range(48):
        cut = (lo+hi)/2
        more = portion(level-cut[:,None])>c[ix]
        lo = np.where(more,cut,lo)
        hi = np.where(more,hi,cut)
    eligible = np.flatnonzero(wall & ~active)
    owner = h.left[eligible]//4
    j = np.searchsorted(ix,owner)
    ok = c[owner]>1.e-12
    assert (ix[j[ok]]==owner[ok]).all()
    levels = dot(h.x[h.f[eligible[ok]]],direction[j[ok],None,:])
    active[eligible[ok]] = levels.max(axis=1)>hi[j[ok]]
    return active,(ix,direction,level-hi[:,None])

def triangle(level):
    a,b,c = np.sort(level,axis=-1).transpose(2,0,1)
    positive = (a>=0).astype(float)
    one = (b<0)&(c>0)
    positive[one] = c[one]**2/((c[one]-a[one])*(c[one]-b[one]))
    two = (a<0)&(b>=0)
    positive[two] = 1-a[two]**2/((a[two]-b[two])*(a[two]-c[two]))
    return positive

def geometric(h,m,u,port,rec,method,inlet=None):
    # Face fraction on the donor side. For the swept rule evaluate the
    # translated plane at the midpoint of the mesh trajectory.
    request = h.dt*dot(h.avg,u[:,None,:])-h.sweep
    wet = np.broadcast_to((m>=h.v*(1-1.e-12))[:,None],request.shape).astype(float)
    err = 0.
    if rec is not None:
        ix,direction,level = rec
        err = norm(portion(level)-m[ix]/h.v[ix])
        assert err<1.e-10
        if method=="swept":
            level = level+.5*h.dt*dot(h.w[h.t[ix]]-u[ix,None,:],direction[:,None,:])
        face = np.array([[j for j in range(4) if j!=i] for i in range(4)])
        if method=="prism":
            end = level+h.dt*dot(h.w[h.t[ix]]-u[ix,None,:],direction[:,None,:])
            # The translated plane cuts the triangular space-time prism.
            # Average area fraction from three equal-volume tetrahedra.
            stack = np.concatenate((level[:,face],end[:,face]),axis=2)
            cut = stack[:,: ,np.array([[0,1,2,5],[0,1,4,5],[0,3,4,5]])]
            wet[ix] = portion(cut.reshape(-1,4)).reshape(-1,4,3).mean(axis=2)
        else:
            wet[ix] = triangle(level[:,face])
    rate = (wet*request).ravel()
    if method=="aperture":
        new,v,s = h.transport(m,u,rate,port,True)
        s["fit"] = err
        return new,v,s

    # Limit outgoing requests to old donor mass and move that momentum.
    a,b = h.left,h.right
    q = np.maximum(0,rate[a])-np.maximum(0,rate[b])
    q[port] = np.maximum(0,rate[a[port]])
    src = np.where(q>=0,a,b)//4
    dst = np.where(q>=0,b,a)//4
    flux = np.abs(q)
    out = np.bincount(src,weights=flux,minlength=len(m))
    scale = np.minimum(1,np.divide(m,out,out=np.ones_like(m),where=out>0))
    flux *= scale[src]
    h.flux = np.sign(q)*flux
    remain = np.maximum(m-out,0.)
    inside = ~h.bound
    incoming = sp.coo_matrix((flux[inside],(dst[inside],src[inside])),shape=(len(m),len(m))).tocsr()
    mid = remain+incoming@np.ones_like(m)
    rhs = remain[:,None]*u+incoming@u
    if inlet is not None:
        # A translating window draws quiescent exterior water. It carries
        # mass but zero laboratory momentum and kinetic energy.
        mid += inlet
    vel = np.divide(rhs,mid[:,None],out=np.zeros_like(u),where=mid[:,None]>0)
    # The original implicit correction supplies the remaining upper bound.
    new,v,s = h.transport(mid,vel,np.zeros_like(rate),port,True)
    h.flux += h.transferred
    j = src[port]
    h.out_P = flux[port]@u[j]+h.transferred[port]@v[j]
    h.out_E = .5*(flux[port]@dot(u[j],u[j])+h.transferred[port]@dot(v[j],v[j]))
    loss = .5*(m@dot(u,u)-mid@dot(vel,vel)-flux[port]@dot(u[src[port]],u[src[port]]))
    d = vel[dst[inside]]-u[src[inside]]
    mix = .5*(remain@dot(vel-u,vel-u)+flux[inside]@dot(d,d))
    if inlet is not None:
        mix += .5*inlet@dot(vel,vel)
    s["mixing"] += loss
    s["mix_error"] += abs(loss-mix)
    s["volume"] += abs(m.sum()+(0. if inlet is None else inlet.sum())-mid.sum()-flux[port].sum())
    s["transport_P"] += norm(m@u-mid@vel-flux[port]@u[src[port]])
    s["export"] += flux[port].sum()
    s.update(fit=err,limited=(scale<1-1.e-10).sum(),donor_loss=loss)
    return new,v,s

# Use cell-volume units for the capacity solve so that the absolute
# feasibility test does not mask fractional overfill on small cells.
class UnitMesh(Mesh):
    def capacity(self,m,q,port):
        from types import SimpleNamespace
        scale = self.new.min()
        view = SimpleNamespace(bound=self.bound,left=self.left,right=self.right,new=self.new/scale)
        fixed,change = Mesh.capacity(view,m/scale,q/scale,port)
        return fixed*scale,change*scale

def paths(at,t,count,dt):
    # All prescribed paths vary in z alone. A determinant and each
    # area vector are therefore affine in time. Keep Rodin endpoint data.
    from copy import copy
    start,last = at(0),at(count*dt)
    first,final = UnitMesh(start,t),UnitMesh(last,t)
    w = (last-start)/(count*dt)
    speeds = w[first.f].mean(axis=1)[first.ids].reshape(-1,4,3)
    def step(i):
        h = copy(first)
        h.x = at(i*dt)
        h.dt = dt
        h.w = w
        h.v = first.v+i/count*(final.v-first.v)
        h.new = first.v+(i+1)/count*(final.v-first.v)
        h.avg = first.s+(i+.5)/count*(final.s-first.s)
        h.face = h.avg.reshape(-1,3)[h.left]
        h.sweep = dt*dot(h.avg,speeds)
        h.gcl = norm(h.new-h.v-h.sweep.sum(axis=1))
        assert h.gcl<1.e-12
        if i==count//2:
            check = Mesh(h.x,t,at((i+1)*dt),dt)
            assert max(norm(h.avg-check.avg),norm(h.new-check.new),norm(h.sweep-check.sweep))<1.e-12
        return h
    return step
