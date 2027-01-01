# Distributed under the Boost Software License, Version 1.0.
"""Move a planar wall through a fixed tank grid. Only its cut layer moves."""
from itertools import combinations
from functools import lru_cache
import numpy as np
from scipy.spatial import ConvexHull
from Fraction import UnitMesh,grid,volume,norm,dot,support,kick,geometric,portion

def lattice(side,planes):
    axis = np.arange(3)*side
    return grid([axis,axis,planes])

def tetrahedra(z):
    # Triangular prism over one of the two xy triangles in a grid square.
    triangle = np.array([[0.,0.],[1,0],[1,1]])
    x = np.column_stack([np.tile(triangle,(2,1)),np.repeat(z,3)])
    return x[np.array([[0,1,2,5],[0,1,4,5],[0,3,4,5]])]

def intersection(a,b):
    # Four barycentric half-spaces from each tetrahedron.
    def planes(x):
        return np.linalg.inv(np.column_stack([x,np.ones(4)])).T
    H = np.vstack([planes(a),planes(b)])
    A = H[np.array(list(combinations(range(8),3)))]
    A = A[np.abs(np.linalg.det(A[:,:,:3]))>1.e-12]
    pts = np.linalg.solve(A[:,:,:3],-A[:,:,3:])
    pts = pts[(H[:,:3]@pts+H[None,:,3:]).min(axis=(1,2))>=-1.e-12,:,0]
    if len(pts)<4 or np.linalg.matrix_rank(pts-pts[0],1.e-11)<3:
        return 0.
    return ConvexHull(pts).volume

@lru_cache(None)
def weights(a,b):
    whole = tetrahedra([0,a+b])
    pair = np.vstack([tetrahedra([0,a]),tetrahedra([a,a+b])])
    I = np.array([[intersection(s,t) for t in pair] for s in whole])
    old = np.repeat([a,b],3)/6
    assert norm(I.sum(axis=1)-(a+b)/6)<1.e-12 and norm(I.sum(axis=0)-old)<1.e-12
    return I/old

def groups(x,t):
    # Index by horizontal triangle, vertical layer, count of upper vertices.
    corners = x[t]
    z = corners[:,:,2]
    base = z.min(axis=1)
    rank = (z>base[:,None]).sum(axis=1)
    xy = corners[:,:,:2]
    offset = xy.min(axis=1)
    local = xy-offset[:,None,:]
    upper = np.any(local[:,:,0]<local[:,:,1],axis=1)
    order = np.lexsort((rank,base,upper,offset[:,1],offset[:,0]))
    return order.reshape(8,-1,3)

def merge(x,t,planes,m,u,h):
    y,cells = lattice(h,np.delete(planes,1))
    first = groups(x,t)
    last = groups(y,cells)
    src = first[:,:2].reshape(8,6)
    dst = last[:,0]
    a,b = np.round(np.diff(planes[:3])/h,13)
    W = weights(float(a),float(b))
    new = np.empty(len(cells))
    v = np.empty((len(cells),3))
    v[last[:,1:]] = u[first[:,2:]]
    new[last[:,1:]] = m[first[:,2:]]
    new[dst] = m[src]@W.T
    mom = W@(m[src,None]*u[src])
    v[dst] = np.divide(mom,new[dst,None],out=np.zeros_like(mom),where=new[dst,None]>0)
    # Verify both the partition and transfer against independent physical volumes.
    assert norm(volume(y,cells)[dst]-volume(x,t)[src]@W.T)<1.e-12
    loss = .5*(m@dot(u,u)-new@dot(v,v))
    dv = v[dst][:,:,None,:]-u[src][:,None,:,:]
    check = .5*np.sum(W[None,:,:]*m[src][:,None,:]*dot(dv,dv))
    return y,cells,new,v,dict(merge_loss=loss,merge_error=abs(loss-check),
        merge_mass=abs(m.sum()-new.sum()),merge_momentum=norm(m@u-new@v))

def simulate(case,method,n,k,gap,end,trigger="0.5",phase="0",speed="1",orientation="axial",test="touch",law="off"):
    speed = float(speed)
    dt = 1/(k*n)
    h = 1/n
    planes = np.arange(5*n//4+1)*h
    if float(phase):
        planes = np.r_[0.,planes[:-1]+float(phase)*h,planes[-1]]
    x,t = lattice(h,planes)
    m = volume(x,t)*portion(x[t,2]-gap)
    u = np.zeros((len(t),3))
    u[m>0,2] = speed-1
    factor = 1/(2*h)**2
    assert abs(m.sum()*factor-1)<1.e-12
    total = exported = 0.
    history = []
    with open("progress","w") as log:
        for i in range(round(end/dt)):
            remap = dict(merge_loss=0.,merge_error=0.,merge_mass=0.,merge_momentum=0.)
            merged = planes[1]-planes[0]<=h*float(trigger)+1.e-14
            if merged:
                x,t,m,u,remap = merge(x,t,planes,m,u,h)
                planes = np.delete(planes,1)
            y = x.copy()
            y[y[:,2]==planes[0],2] = speed*(i+1)*dt
            mesh = UnitMesh(x,t,y,dt)
            wall = mesh.bound & (x[mesh.f,2]==planes[0]).all(axis=1)
            port = mesh.bound & (x[mesh.f,2]==planes[-1]).all(axis=1)
            active,rec = support(mesh,m,wall,orientation)
            coverage = active.astype(float)
            tilt = 0.
            if rec is not None:
                ix,direction,level = rec
                start = mesh.left[wall]//4
                ok = np.isin(start,ix)
                if ok.any():
                    j = np.searchsorted(ix,start[ok])
                    tilt = norm(direction[j,:2])
                    from Fraction import triangle
                    face = np.array([[j for j in range(4) if j!=i] for i in range(4)])
                    wet_area = triangle(level[:,face])
                    coverage[np.flatnonzero(wall)[ok]] = wet_area[j,mesh.left[wall][ok]%4]
            if test=="full":
                active[wall] = m[mesh.left[wall]//4]>=(1-1.e-12)*mesh.v[mesh.left[wall]//4]
            if test=="centroid" and rec is not None:
                if ok.any():
                    active[np.flatnonzero(wall)[ok]] = level[j[:,None],face[mesh.left[wall][ok]%4]].mean(axis=1)>0
            if method=="slip":
                active = wall
            post,p,r = kick(mesh,m,u,wall,port,active)
            rate = r.pop("rate")
            reaction = -p[wall]@mesh.face[wall,2]*factor
            if method in ("slip","plane","both"):
                if method=="both":
                    rate = (dt*dot(mesh.avg,post[:,None,:])-mesh.sweep).ravel()
                new,v,s = mesh.transport(m,post,rate,port,True)
            else:
                new,v,s = geometric(mesh,m,post,port,rec,method)
            if law=="vent":
                from Vent import apply
                if not i:
                    prior = np.zeros(wall.sum(),bool)
                v,prior,f,stats = apply(mesh,new,v,wall,port,p,m,prior)
                r.update(stats,pressure_impulse=reaction,film_impulse=-f[:,2].sum()*factor)
                reaction -= f[:,2].sum()*factor
            total += reaction
            exported += s["export"]
            row = dict(time=(i+1)*dt,impulse=reaction,cumulative=total,initial=1.,
                       wall_cover=-factor*coverage[wall]@mesh.face[wall,2],tilt=tilt,
                       wall_max=float(np.max(m[mesh.left[wall]//4]/mesh.v[mesh.left[wall]//4])),
                       mass_error=abs((new.sum()+exported)*factor-1),
                       wall_min=float(np.min(m[mesh.left[wall]//4]/mesh.v[mesh.left[wall]//4])),
                       wet=active.sum(),loaded=(p[wall]>0).sum(),merged=int(merged),
                       thickness=(planes[1]-speed*(i+1)*dt)/h,**remap,**r,**s)
            history.append(row)
            planes[0] = speed*(i+1)*dt
            m,u,x = new,v,y
            print(i+1,total,row["wall_min"],row["loaded"],s["over"],r["kkt"],file=log,flush=True)
    return history
