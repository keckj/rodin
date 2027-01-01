# Distributed under the Boost Software License, Version 1.0.
"""Cut a fixed sector by translating material facets. Remesh the first layer only."""
import numpy as np
from Fraction import UnitMesh,volume,norm,dot,support,kick,geometric,portion

def coordinates(n,time,gap,phase):
    r = np.arange(3*n//4+1)/n
    theta = np.pi/(4*n)
    fixed = (np.arange(-n//2,n)+phase)/n
    fixed = np.r_[fixed,1.]
    levels = len(fixed)+1
    height = time-gap-(1-np.sqrt(1-r*r))
    z = np.column_stack([height,np.broadcast_to(fixed,(len(r),len(fixed)))])
    a = np.broadcast_to(r[:,None],z.shape).ravel()
    x = np.column_stack([a*np.cos(theta),a*np.sin(theta),z.ravel()])
    x = np.vstack([x,x*np.array([1.,-1.,1.])])
    return x,fixed,height,levels

def section(n,time,gap,phase,trigger):
    points,fixed,height,width = coordinates(n,time,gap,phase)
    count = len(points)//2
    # Stationary layers begin above the smallest permitted cut thickness.
    first = np.searchsorted(fixed,height+trigger/n+1.e-14,side="right")+1
    meridian = []
    for i,(l,r) in enumerate(zip(first[:-1],first[1:])):
        left,right = i*width,(i+1)*width
        a,b = left,right
        while l<width or r<width:
            if l<=r:
                c = left+l
                meridian.append((a,b,c))
                a = c
                l += 1
            else:
                c = right+r
                meridian.append((a,b,c))
                b = c
                r += 1
    tri = np.sort(meridian,axis=1)
    other = np.where(tri<width,tri,tri+count)
    prism = np.column_stack([tri,other])
    t = np.vstack([prism[:,cols] for cols in ([0,1,2,5],[0,1,4,5],[0,3,4,5])])
    t = t[(np.diff(np.sort(t),axis=1)>0).all(axis=1)]
    neg = volume(points,t)<0
    t[neg] = t[neg][:,[0,1,3,2]]
    ids,cells = np.unique(t,return_inverse=True)
    cells = cells.reshape(-1,4)
    band = ((t%count)//width).min(axis=1)
    key = np.ascontiguousarray(np.sort(t,axis=1)).view("V32").ravel()
    return points[ids],cells,ids,band,key,width,count

def remap(old,mesh,m,u,prev,cur):
    # Unchanged cells retain both invariants. Merge the rest separately
    # in each annulus. Their unions share the same old wall and ceiling.
    _,a,b = np.intersect1d(prev[4],cur[4],assume_unique=True,return_indices=True)
    left = np.ones(len(m),bool)
    right = np.ones(len(mesh.v),bool)
    left[a] = False
    right[b] = False
    assert norm(old.new[a]-mesh.v[b])<1.e-12
    x,y = prev[3][left],cur[3][right]
    size = int(cur[3].max()+1)
    amount = np.bincount(x,weights=m[left],minlength=size)
    start = np.bincount(x,weights=old.new[left],minlength=size)
    end = np.bincount(y,weights=mesh.v[right],minlength=size)
    assert norm(start-end)<1.e-12 and (end[y]>0).all()
    momentum = np.zeros((size,3))
    np.add.at(momentum,x,m[left,None]*u[left])
    mean = np.divide(momentum,amount[:,None],out=np.zeros_like(momentum),where=amount[:,None]>0)
    new = np.empty(len(mesh.v))
    v = np.empty((len(new),3))
    new[b],v[b] = m[a],u[a]
    new[right],v[right] = mesh.v[right]*amount[y]/end[y],mean[y]
    loss = .5*(m@dot(u,u)-new@dot(v,v))
    change = u[left]-mean[x]
    actual = .5*m[left]@dot(change,change)
    return new,v,dict(merged=left.sum(),merge_loss=loss,merge_error=abs(loss-actual),
                      merge_mass=abs(m.sum()-new.sum()),merge_momentum=norm(m@u-new@v))

def simulate(case,method,n,k,gap,end,trigger="0.5",phase="0",orientation="cap",test="touch",law="off"):
    dt = 1/(k*n)
    trigger,phase = float(trigger),float(phase)
    factor = 4*n
    total = exported = 0.
    history = []
    with open("progress","w") as log:
        for i in range(round(end/dt)):
            cur = section(n,i*dt,gap,phase,trigger)
            x,t,ids,band,key,width,count = cur
            y = x.copy()
            y[ids%width==0,2] += dt
            mesh = UnitMesh(x,t,y,dt)
            wall = mesh.bound & (ids[mesh.f]%width==0).all(axis=1)
            port = mesh.bound & ((ids[mesh.f]%width==width-1).all(axis=1) |
                                ((ids[mesh.f]%count)//width==3*n//4).all(axis=1))
            mirror = mesh.bound & ~wall & ~port
            assert norm(mesh.face[mirror,2])<1.e-12
            assert wall.sum()==3*n//2-1
            if i==0:
                m = mesh.v*portion(x[t,2])
                initial = m.sum()
                exact = .5*(.75**2)*np.sin(np.pi/(2*n))
                assert abs(initial-exact)<1.e-12
                u = np.zeros((len(t),3))
                z = dict(merged=0,merge_loss=0.,merge_error=0.,merge_mass=0.,merge_momentum=0.)
            else:
                m,u,z = remap(old,mesh,m,u,prev,cur)
            active,rec = support(mesh,m,wall,orientation)
            if test=="full":
                active[wall] = m[mesh.left[wall]//4]>=(1-1.e-12)*mesh.v[mesh.left[wall]//4]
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
                code = key[mesh.left[wall]//4]
                prior = np.isin(code,attached) if i else np.zeros(len(code),bool)
                v,wet,f,stats = apply(mesh,new,v,wall,port,p,m,prior)
                attached = code[wet]
                r.update(stats,pressure_impulse=reaction,film_impulse=-f[:,2].sum()*factor)
                reaction -= f[:,2].sum()*factor
            total += reaction
            exported += s["export"]
            row = dict(time=(i+1)*dt,impulse=reaction,cumulative=total,initial=initial*factor,
                       mass_error=abs(new.sum()+exported-initial)*factor,
                       wall_min=float(np.min(m[mesh.left[wall]//4]/mesh.v[mesh.left[wall]//4])),
                       wet=active.sum(),loaded=(p[wall]>0).sum(),**z,**r,**s)
            history.append(row)
            old,prev = mesh,cur
            m,u = new,v
            print(i+1,total,row["wall_min"],row["loaded"],s["over"],r["kkt"],file=log,flush=True)
    return history
