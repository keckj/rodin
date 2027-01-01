# Distributed under the Boost Software License, Version 1.0.
"""Early oblique impact. Use R and the 10 m/s normal speed as units."""
import csv
from copy import copy
from time import monotonic
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import cg
from scipy.spatial import Delaunay
import Water
import Fraction
from Fraction import UnitMesh,dot,norm,volume,support,kick,geometric,portion
from Vent import apply

def points(n,depth,layout):
    radius = .5
    radii = list(np.linspace(0,radius,round(n*radius)+1))
    spacing = 1/n
    while radii[-1]+1.7*spacing<depth:
        spacing *= 1.55
        radii.append(radii[-1]+spacing)
    radii.append(depth)
    xy = [[0.,0.]]
    for j,r in enumerate(radii[1:],1):
        m = max(6 if r>radius else 3,round(np.pi*r/(r-radii[j-1])))
        theta = np.linspace(0,np.pi,m+1)
        if layout=="stagger":
            theta[1:-1] += .2*(-1)**j*np.pi/m
        for a in theta:
            xy.append([r*np.cos(a),r*np.sin(a) if 0<a<np.pi else 0.])
    xy = np.array(xy)
    xy[np.abs(xy)<1.e-14] = 0.
    return xy,Delaunay(xy).simplices

def mesh(n,end,depth,layout,clear):
    xy,tri = points(n,depth,layout)
    radius = np.linalg.norm(xy,axis=1)
    inner = radius<=.5+1.e-12
    roof = np.sqrt(1-np.minimum(.5,radius)**2)-1
    # Reserve one cut layer that remains positive through the short approach.
    z = list(np.arange(-n//8,3)/n)
    size = 1/n
    while z[-1]+1.6*size<depth:
        size *= 1.65
        z.append(z[-1]+size)
    z = np.r_[z,depth]
    cols = []
    at = []
    shift = []
    skin = []
    top = []
    for j,(r,b) in enumerate(zip(radius,roof)):
        levels = np.r_[b,z[z>b+(end if inner[j] else 0)+clear/n]]
        cols.append(np.arange(len(at),len(at)+len(levels)))
        for k,a in enumerate(levels):
            at.append([*xy[j],a])
            window = np.clip((depth-r)/(depth-.55),0.,1.)
            shift.append([3*window,0.,float(inner[j] and k==0)])
            skin.append(inner[j] and k==0)
            top.append(k==0)
    x = np.array(at)
    t = []
    # March by z and break equal levels by vertex id, including shared edges.
    for a,b,c in tri:
        lines = [cols[a],cols[b],cols[c]]
        base = [v[0] for v in lines]
        queue = sorted((x[idx,2],idx,j) for j,v in enumerate(lines) for idx in v[1:])
        for height,idx,j in queue:
            t.append([*base,idx])
            base[j] = idx
    t = np.array(t)
    neg = volume(x,t)<0
    t[neg] = t[neg][:,[0,1,3,2]]
    return x,t,np.array(shift),np.array(skin),np.array(top)

def path(x,t,w,end,dt):
    # All velocities lie in the xz plane. Both V and S are quadratic.
    first,mid,last = [UnitMesh(x+a*end*w,t) for a in (0.,.5,1.)]
    face_w = w[first.f].mean(axis=1)[first.ids].reshape(-1,4,3)
    def interpolate(name):
        a,b,c = [getattr(h,name) for h in (first,mid,last)]
        def sample(s):
            return a+(c-a)*s+(2*(a+c)-4*b)*s*(s-1)
        return sample
    V,S = interpolate("v"),interpolate("s")
    def step(i):
        h = copy(first)
        h.x,h.dt,h.w = x+i*dt*w,dt,w
        h.v,h.new = V(i*dt/end),V((i+1)*dt/end)
        h.s = S(i*dt/end)
        h.avg = (h.s+4*S((i+.5)*dt/end)+S((i+1)*dt/end))/6
        h.grad = -h.s/(3*h.v[:,None,None])
        h.face = h.avg.reshape(-1,3)[h.left]
        h.sweep = dt*dot(h.avg,face_w)
        h.gcl = norm(h.new-h.v-h.sweep.sum(axis=1))
        assert h.new.min()>0 and h.gcl<1.e-11
        return h
    return step

direct = Fraction.lcp
def obstacle(A,b):
    if len(b)<5000 or b.max()<=0:
        return direct(A,b)
    # Symmetric diagonal scaling. Use a Krylov solve in the large 3D tank.
    d = 1/np.sqrt(A.diagonal())
    H = (sp.diags(d)@A@sp.diags(d)).tocsr()
    g = b*d
    mask = np.ones(len(g),bool)
    y = np.zeros_like(g)
    for it in range(1,151):
        M = H[mask][:,mask]
        f = g[mask]
        v,rc = cg(M,f,x0=y[mask],rtol=min(2.e-12,1.e-12/max(1.,np.linalg.norm(f))),
                  atol=2.e-15,maxiter=10000)
        if norm(M@v-f)>3.e-12:
            correction,rc = cg(M,f-M@v,rtol=1.e-9,atol=2.e-14,maxiter=10000)
            v += correction
        if rc:
            raise ValueError(f"CG stalled {rc} {norm(M@v-f)}")
        y.fill(0.)
        y[mask] = v
        res = g-H@y
        new = y+res>0.
        change = new!=mask
        if not change.any() or norm((y+res)[change])<1.e-14:
            break
        mask = new
    else:
        raise ValueError(f"active iteration {norm(np.minimum(y,-res))}")
    p = np.maximum(0,d*y)
    return p,norm(np.minimum(p,A@p-b)),it

def simulate(case,method,n,k,gap,end,orientation="ls",layout="regular",clear="0.5",
             depth="3",contact="touch",film="vent"):
    dt = end/k
    x,t,w,skin,top = mesh(n,end,float(depth),layout,float(clear))
    print("cells",len(t),"vertices",len(x),flush=True)
    Fraction.lcp = Water.obstacle = obstacle
    step = path(x,t,w,end,dt)
    m = volume(x,t)*portion(x[t,2])
    u = np.zeros((len(t),3))
    initial = m.sum()
    history = []
    total = drag = exported = work = lost = outE = 0.
    outP = np.zeros(3)
    start = monotonic()
    with open("progress","w") as log,open("partial.csv","w") as out:
        for i in range(k):
            h = step(i)
            if i==0:
                wall = h.bound & skin[h.f].all(axis=1)
                mirror = h.bound & (x[h.f,1]==0).all(axis=1)
                port = h.bound & ~wall & ~mirror
                prior = np.zeros(wall.sum(),bool)
                assert norm(w[h.f[wall]]-[3,0,1])<1.e-12
                print("skin",wall.sum(),"mirror",mirror.sum(),"volume",initial,flush=True)
            active,rec = support(h,m,wall,orientation)
            if contact=="full":
                active[wall] = m[h.left[wall]//4]>=(1-1.e-12)*h.v[h.left[wall]//4]
            post,p,r = kick(h,m,u,wall,port,active)
            r.pop("rate")
            new,v,s = geometric(h,m,post,port,rec,method)
            v,prior,load,stats = apply(h,new,v,wall,port,p if film=="vent" else p*0,m,prior)
            pressure = -2*p[wall]@h.face[wall]
            film_force = -2*load.sum(axis=0)
            reaction = pressure+film_force
            drag += reaction[0]
            total += reaction[2]
            exported += s["export"]
            outE += h.out_E
            outP += h.out_P
            work += r["wall"]+stats["film_work"]
            lost += r["projection"]+stats["reflection"]+stats["film_loss"]+s["mixing"]
            P = 2*(new@v+outP)
            kinetic = .5*new@dot(v,v)+outE
            row = dict(time=(i+1)*dt,impulse=reaction[2],cumulative=total,drag=drag,
                       initial=2*initial,mass_error=abs(new.sum()+exported-initial)*2,
                       P=max(abs(P[0]-drag),abs(P[2]-total)),energy_balance=2*abs(kinetic-work+lost),
                       work_error=abs(2*work-3*drag-total),pressureX=pressure[0],pressureZ=pressure[2],
                       filmX=film_force[0],filmZ=film_force[2],wet=active.sum(),loaded=(p[wall]>0).sum(),
                       wall_area=-2*h.face[wall,2][p[wall]>0].sum(),**r,**s,**stats)
            if not i:
                writer = csv.DictWriter(out,row.keys(),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            history.append(row)
            m,u = new,v
            print(i+1,monotonic()-start,drag,total,r["iterations"],r["kkt"],s["over"],file=log,flush=True)
    return history
