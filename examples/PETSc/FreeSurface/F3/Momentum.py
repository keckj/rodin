# Distributed under the Boost Software License, Version 1.0.
"""Use the F2 face prisms, with optional conservative affine momentum."""
import csv
import numpy as np
from scipy import sparse as sp
from Fraction import dot,norm,portion,geometric as original

rule = "donor"
writer = None

def record(row):
    global writer
    if writer is None:
        writer = csv.DictWriter(open("transfers.csv","w",buffering=1),list(row),lineterminator="\n")
        writer.writeheader()
    writer.writerow(row)

def geometric(h,m,u,port,rec,method,inlet=None):
    assert method=="prism"
    if rule=="donor" and not hasattr(h,"carrier"):
        return original(h,m,u,port,rec,method,inlet)
    carrier = getattr(h,"carrier",u[:,None,:])
    request = h.dt*dot(h.avg,carrier)-h.sweep
    wet = np.broadcast_to((m>=h.v*(1-1.e-12))[:,None],request.shape).astype(float)
    err = 0.
    if rec is not None:
        ix,direction,level = rec
        err = norm(portion(level)-m[ix]/h.v[ix])
        assert err<1.e-10
        face = np.array([[j for j in range(4) if j!=i] for i in range(4)])
        end = level+h.dt*dot(h.w[h.t[ix]]-u[ix,None,:],direction[:,None,:])
        stack = np.concatenate((level[:,face],end[:,face]),axis=2)
        cut = stack[:,: ,np.array([[0,1,2,5],[0,1,4,5],[0,3,4,5]])]
        wet[ix] = portion(cut.reshape(-1,4)).reshape(-1,4,3).mean(axis=2)
    rate = (wet*request).ravel()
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
    # Exact variance dissipated before any affine correction.
    d = vel[dst[inside]]-u[src[inside]]
    mix = .5*(remain@dot(vel-u,vel-u)+flux[inside]@dot(d,d))
    if inlet is not None:
        mix += .5*inlet@dot(vel,vel)
    info = {}
    recovered = 0.
    if rule!="donor":
        faces = np.where(q>=0,a,b)
        vel,recovered,info = correct(h,m,u,port,flux,src,dst,faces,remain,mid,vel,mix)
    new,v,s = h.transport(mid,vel,np.zeros_like(rate),port,True)
    h.flux += h.transferred
    j = src[port]
    h.out_P = flux[port]@u[j]+h.transferred[port]@v[j]
    h.out_E = .5*(flux[port]@dot(u[j],u[j])+h.transferred[port]@dot(v[j],v[j]))
    loss = .5*(m@dot(u,u)-mid@dot(vel,vel)-flux[port]@dot(u[j],u[j]))
    record(dict(variance=mix,recovered=recovered,explicit=loss,implicit=s["mixing"],
                faces=(flux>0).sum(),swept=flux.sum(),repair=abs(h.transferred).sum(),
                repair_faces=np.count_nonzero(h.transferred),**info))
    assert min(loss,s["mixing"])>=-1.e-11,(loss,s["mixing"])
    s["mixing"] += loss
    s["mix_error"] += abs(loss-mix+recovered)
    s["volume"] += abs(m.sum()+(0. if inlet is None else inlet.sum())-mid.sum()-flux[port].sum())
    s["transport_P"] += norm(m@u-mid@vel-flux[port]@u[j])
    s["export"] += flux[port].sum()
    s.update(fit=err,limited=(scale<1-1.e-10).sum(),donor_loss=loss)
    return new,v,s

def sum_edges(index,value,n):
    return np.column_stack([np.bincount(index,weights=w,minlength=n) for w in value.T])

def correct(h,m,u,port,flux,src,dst,faces,remain,mid,vel,mix):
    assert rule=="linear"
    # Face neighbours of each source, in local orientation including periodic seams.
    moving = np.flatnonzero(flux>0)
    full = m>=h.v*(1-1.e-12)
    take = moving[~port[moving] & full[src[moving]]]
    ids,inv = np.unique(src[take],return_inverse=True)
    inv = inv.ravel()
    local = 4*ids[:,None]+np.arange(4)
    f = h.ids[local]
    near = (h.left[f]+h.right[f]-local)//4
    vertices = h.x[h.t]
    centre = vertices.mean(axis=1)
    dx = centre[near]-centre[ids,None]
    periods = getattr(h,"periods",None)
    if hasattr(h,"labels") and periods is None:
        periods = [*np.ptp(h.x[:,:2],axis=0),0.]
    if periods is not None:
        for j,length in enumerate(periods):
            if length:
                dx[:,:,j] -= length*np.rint(dx[:,:,j]/length)
    du = u[near]-u[ids,None]
    mask = full[near] & (near!=ids[:,None])
    dx *= mask[:,:,None]
    du *= mask[:,:,None]
    # Reject thin tetrahedra, collapsing cells, exhausted donors and rank loss.
    radius2 = dot(vertices[ids]-centre[ids,None],vertices[ids]-centre[ids,None]).max(axis=1)
    small = ((h.v[ids]<.01*radius2**1.5) | (h.new[ids]<.25*h.v[ids]) |
             (remain[ids]<.05*m[ids]))
    gram = dx.transpose(0,2,1)@dx
    rank = (mask.sum(axis=1)<3) | (np.linalg.det(gram)<=1.e-6*np.trace(gram,axis1=1,axis2=2)**3)
    ok = ~(rank|small)
    slopes = np.zeros_like(gram)
    slopes[ok] = np.linalg.solve(gram[ok],dx[ok].transpose(0,2,1)@du[ok])
    span = np.sqrt(dot(du,du).max(axis=1))

    # Integrate the affine reconstruction over the full face prism by its centroid.
    # This is exact for a translating face. Use the same midpoint for deforming faces.
    i,j = src[take],dst[take]
    corner = faces[take]%4
    offset = (centre[i]-vertices[i,corner])/3
    wf = h.w[h.f[take]].mean(axis=1)
    advector = h.carrier[i,corner] if hasattr(h,"carrier") else u[i]
    offset += .5*h.dt*(wf-advector)
    dv = np.einsum("ni,nij->nj",offset,slopes[inv])
    # Bound both exported increments and the velocity left with the retained mass.
    ratio = np.minimum(1.,span[inv]/np.maximum(1.e-100,np.sqrt(dot(dv,dv))))
    dp = (flux[take]*ratio)[:,None]*dv
    sent = sum_edges(inv,dp,len(ids))
    limiter = np.minimum(1.,remain[ids]*span/np.maximum(1.e-100,np.sqrt(dot(sent,sent))))
    ratio *= limiter[inv]
    dp *= limiter[inv,None]
    delta = sum_edges(j,dp,len(m))
    delta[ids] -= sent*limiter[:,None]
    change = np.divide(delta,mid[:,None],out=np.zeros_like(delta),where=mid[:,None]>0)
    # E(alpha) - E(0) = b alpha + c alpha^2/2. Spend only this explicit transfer's variance.
    b = dot(vel,delta).sum()
    c = dot(change,delta).sum()
    alpha = 1.
    if b+.5*c>mix:
        root = np.sqrt(b*b+2*c*mix)
        alpha = 2*mix/(b+root) if b>=0 else (root-b)/c
    assert 0<=alpha<=1.+1.e-12
    gain = alpha*(b+.5*c*alpha)
    assert gain<=mix+1.e-11
    info = dict(alpha=alpha)
    for name,ix in (("port",moving[port[moving]]),("mixed",moving[~port[moving]&~full[src[moving]]]),
                    ("small",take[small[inv]]),("stencil",take[(rank&~small)[inv]]),
                    ("affine",take[ok[inv]]),("limited",take[ok[inv] & (ratio<1.-1.e-12)])):
        info[name+"_faces"] = len(ix)
        info[name+"_mass"] = flux[ix].sum()
    return vel+alpha*change,gain,info
