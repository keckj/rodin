# Distributed under the Boost Software License, Version 1.0.
"""Independent pressure, movement, topology and sliver controls."""
import csv
import sys
import time
import os
from pathlib import Path
import resource
if __name__=="__main__":
    node,cpu = map(int,Path("slot").read_text().split())
    assert os.sched_getaffinity(0)=={cpu}
    Path("ready").write_text(f"{node} {cpu}\n")
    started = time.monotonic()
import numpy as np
from Water import Mesh,grid,volume,norm,dot


def emit(case,mode,n,steps,**stats):
    row = dict(case=case,mode=mode,n=n,steps=steps,**stats)
    assert all(np.isfinite(v) for v in stats.values())
    print(*[f"{k}={v:.9g}" if isinstance(v,float) else f"{k}={v}" for k,v in row.items()],flush=True)
    with open("values.csv","w") as out:
        writer = csv.DictWriter(out,row.keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


def harmonic(mode,n,steps):
    # Unit normal speed on the mean mode and a cosine horizontal perturbation.
    x,t = grid([np.linspace(0,1,n+1)]*3)
    h = Mesh(x,t)
    w = np.zeros_like(x)
    w[:,2] = (x[:,2]==0)*(1+.5*np.cos(np.pi*x[:,0]))
    top = h.center[:,2]==1
    v,p,load,rate,r = h.impulse(mode,h.v,np.zeros((len(t),3)),top,w)
    k = np.pi
    def exact(x):
        a,b,z = x.T
        return 1-z+.5*np.cos(k*a)*np.sinh(k*(1-z))/(k*np.cosh(k))
    loc = x if mode=="node" else h.center
    diff = p-exact(loc)
    wall = loc[:,2]==0
    a,b,z = x[t].mean(axis=1).T
    target = np.column_stack([.5*np.sin(k*a)*np.sinh(k*(1-z))/np.cosh(k),np.zeros_like(z),
                         1+.5*np.cos(k*a)*np.cosh(k*(1-z))/np.cosh(k)])
    emit("harmonic",mode,n,steps,**r,wall_rms=np.sqrt(np.mean(diff[wall]**2)),
        velocity_rms=np.sqrt(h.v@dot(v-target,v-target)),force_error=abs(load[x[:,2]==0,2].sum()+1),
        work_error=abs(r["wall"]-1-.125*np.tanh(k)/k))


def advance(mesh,mode,m,u,port,slack=False):
    v,p,f,q,kick = mesh.impulse("face" if mode=="remap" else mode,m,u,port,slack=slack)
    y,z,flow = mesh.transport(m,v,q,port,mode=="remap")
    return y,z,f,p,{**kick,**flow}


class Log:
    def __init__(self):
        self.stats = {}
        self.log = open("steps.csv","w")
        self.start = time.monotonic()
        self.n = 0

    def add(self,r):
        if not self.stats:
            self.writer = csv.DictWriter(self.log,["step",*r],lineterminator="\n")
            self.writer.writeheader()
        self.n += 1
        self.writer.writerow(dict(step=self.n,**r))
        self.log.flush()
        for k,v in r.items():
            if k in ("wall","export"):
                self.stats[k] = self.stats.get(k,0.)+v
            elif k in ("projection","mixing","min_p"):
                self.stats[k] = min(self.stats.get(k,v),v)
            else:
                self.stats[k] = max(self.stats.get(k,v),v)
        assert np.isfinite(list(r.values())).all()
        print(self.n,r["over"],r["flux_excess"],r["max_p"],flush=True)

    def done(self,case,mode,n,steps,**extra):
        emit(case,mode,n,steps,**self.stats,**extra,steps_s=self.n/(time.monotonic()-self.start))


def piston(mode,n,steps,thin=0):
    # Unit column, bottom z=.1 t^2, upper pressure zero. Thin layer by the outlet.
    axis = np.linspace(0,1,n+1)
    z = axis.copy()
    if thin:
        z[-2] = 1.-10.**(-thin)
    x,t = grid([axis,axis,z])
    dt = 1/steps
    m = volume(x,t)
    u = np.zeros((len(t),3))
    log = Log()
    total = 0.
    speed_error = 0.
    for j in range(steps):
        y = x.copy()
        y[:,2] += (1-x[:,2])*.1*((j+1)*dt)**2
        old = x.copy()
        old[:,2] += (1-x[:,2])*.1*(j*dt)**2
        h = Mesh(old,t,y,dt)
        m,u,load,p,r = advance(h,mode,m,u,h.center[:,2]==1.)
        total -= load[x[:,2]==0,2].sum()
        speed_error = max(speed_error,norm(u-[0,0,.2*(j+.5)*dt]))
        log.add(r)
    log.done("thin" if thin else "piston",mode,n,steps,thin=thin,impulse=total,
             impulse_error=abs(total-.2*(1-.1/3)),speed_error=speed_error,
             final_mass_error=abs(m.sum()-.9),min_volume=h.v.min())


def thin(mode,n,steps):
    piston(mode,n,4,steps)


def crease(n):
    x = np.linspace(-4,4,8*n+1)
    y = np.linspace(0,2,2*n+1)
    z = np.unique(np.r_[np.linspace(-2,2,4*n+1),.5])
    return grid([x,y,z],lambda p:(np.abs(p[:,0])>1)|(p[:,1]>1)|(np.abs(p[:,2])>1))


def shear(x,a):
    # Extend the same displacements through the neighbouring water, fixing the outer tank.
    y = x.copy()
    w = np.clip((4-np.abs(x[:,0]))/3,0,1)*np.minimum(1,2-x[:,1])
    w *= np.clip(2-np.abs(x[:,2]),0,1)
    y[:,0] += a*w*(np.clip(x[:,2]-.5,0,.5)-1/16)
    return y


def ray_check(h):
    tri = h.x[h.f[h.bound]]
    d = np.array([2,.5,1.])
    # Intersect the actual liquid boundary triangles, including the tank.
    v = np.stack([tri[:,1]-tri[:,0],tri[:,2]-tri[:,0],np.broadcast_to(-d,tri[:,0].shape)],axis=2)
    ok = np.abs(np.linalg.det(v))>1.e-13
    u,w,r = np.linalg.solve(v[ok],-tri[ok,0,:,None])[:,:,0].T
    hits = np.sort(r[(u>=-1.e-12)&(w>=-1.e-12)&(u+w<=1+1.e-12)&(r>0)])
    hits = hits[np.r_[True,np.diff(hits)>1.e-11]]
    print("S2 ray",hits)
    assert len(hits)==4
    missed = (hits[1]**3-hits[0]**3)*np.linalg.norm(d)**3/3
    return max(norm(hits-[.375,.625,1,2]),abs(missed-.7674919254735642))


def fold(mode,n,steps):
    x,t = crease(n)
    m = volume(x,t)
    u = np.zeros((len(t),3))
    log = Log()
    end = x
    error = 0.
    impulse = np.zeros(3)
    ray = None
    for j in range(steps):
        old = end
        end = shear(x,4*(1-abs(2*(j+1)/steps-1)))
        h = Mesh(old,t,end,1/steps)
        if j==steps//2:
            ray = ray_check(h)
        # Upper atmospheric outlet only. All other boundaries material or fixed slip.
        m,u,load,p,r = advance(h,mode,m,u,h.center[:,2]==2.,mode!="node")
        impulse += load.sum(axis=0)
        error = max(error,abs(h.new.sum()-60.))
        log.add(r)
    log.done("fold",mode,n,steps,ray_error=ray,water_domain_error=error,
             cycle_error=abs(m.sum()+log.stats["export"]-60.),final_speed_component=norm(u),
             wall_x=impulse[0],wall_z=impulse[2])


def gate(mode,n,steps):
    # Insert and remove a massless divider twice. Preserve the same water tetrahedra.
    x,t = grid([np.linspace(-1,1,2*n+1),*[np.linspace(0,1,n+1)]*2])
    left = x[t,0].mean(axis=1)<0
    seam = np.flatnonzero(x[:,0]==0)
    separated = t.copy()
    label = np.arange(len(x))
    label[seam] = len(x)+np.arange(len(seam))
    separated[~left] = label[t[~left]]
    split = np.vstack([x,x[seam]])
    m = volume(x,t)
    u = np.zeros((len(t),3))
    u[:,0] = np.where(left,1.,-.25)
    log = Log()
    d = {}
    closed_flux = 0.
    for j in range(steps):
        closed = j%2==0
        h = Mesh(split,separated,dt=.01) if closed else Mesh(x,t,dt=.01)
        assert norm(h.v-volume(x,t))<1.e-14
        on_seam = (h.x[h.f,0]==0).all(axis=1)
        assert (h.bound[on_seam]==closed).all()
        if j==0:
            # Perturb just the other component to test for leakage.
            trial = u.copy()
            trial[~left] *= 2
            alt,pa,_,_,_ = h.impulse(mode,m,trial,h.center[:,2]==1)
            ref,pr,_,_,_ = h.impulse(mode,m,u,h.center[:,2]==1)
            q = h.center[:,0]<=0 if mode=="face" else h.x[:,0]<=0
            if mode=="face":
                q &= left[h.left//4]
            else:
                q[len(x):] = False
            d["leak"] = max(norm((ref-alt)[left]),norm((pr-pa)[q]))
        before = m[left].sum()
        m,u,load,p,r = advance(h,mode,m,u,h.center[:,2]==1,mode!="node")
        if j==0 and mode=="face":
            d["p_left"] = np.mean(p[on_seam & left[h.left//4]])
            d["p_right"] = np.mean(p[on_seam & ~left[h.left//4]])
        if closed:
            closed_flux = max(closed_flux,norm(h.transferred[on_seam]))
        if j==1:
            d["rejoined_change"] = abs(before-m[left].sum())
            d["rejoined_transfer"] = np.abs(h.transferred[on_seam]).sum()
            d["closed_flux"] = closed_flux
        log.add(r)
    log.done("gate",mode,n,steps,**d)


def contact(mode,n,steps):
    # Unit column under a piston crossing a dry quarter-unit gap in unit speed.
    # In z increasing up, the bottom wall advances. The upper outlet is at z=1.
    axis = np.linspace(0,1,n+1)
    z = np.r_[np.linspace(-.25,0,max(1,n//4)+1)[:-1],axis]
    x,t = grid([axis,axis,z])
    dt = .5/steps
    m = volume(x,t)*(x[t,2].mean(axis=1)>0)
    u = np.zeros((len(t),3))
    log = Log()
    old = x
    total,early = 0.,0.
    for j in range(steps):
        new = x.copy()
        new[:,2] += (1-x[:,2])*(j+1)*dt/1.25
        mesh = Mesh(old,t,new,dt)
        m,u,load,p,r = advance(mesh,mode,m,u,mesh.center[:,2]==1,mode!="node")
        total -= load[x[:,2]==-.25,2].sum()
        if j+1==steps//2:
            early = total
        old = new
        log.add(dict(**r,impulse_so_far=total))
    log.done("contact",mode,n,steps,impulse=total,early=early,impulse_error=abs(total-1),
             final_mass_error=abs(m.sum()-.75))


def dry(mode,n,exponent):
    axis = np.linspace(0,1,n+1)
    eps = 10.**(-exponent)
    x,t = grid([axis,axis,np.r_[axis,1+eps]])
    m = volume(x,t)*(x[t,2].mean(axis=1)<1)
    u = np.zeros((len(t),3))
    u[m>0,2] = 1.
    dt = .025
    y = x.copy()
    y[:,2] += dt*(1-x[:,2]/(1+eps))
    h = Mesh(x,t,y,dt)
    top = (x[h.f,2]>1).all(axis=1)
    new,v,load,p,r = advance(h,mode,m,u,top,True)
    emit("dry",mode,n,1,**r,thin=exponent,exact_export=max(0.,dt-eps),
         outlet_error=abs(r["export"]-max(0.,dt-eps)),speed_error=norm(v[new>0]-[0,0,1]),
         impulse=norm(load),min_volume=h.v.min())


def impact(mode,n,exponent):
    # The wall crosses an initially dry slot during one step. The water plug has
    # unit length, area and density. A closed-form impulsive solution exists.
    axis = np.linspace(0,1,n+1)
    eps = 10.**(-exponent)
    dt = .025
    touch = mode=="event" and dt>eps
    z = axis if touch else np.r_[-eps,axis]
    x,t = grid([axis,axis,z])
    m = volume(x,t)*(x[t,2].mean(axis=1)>0)
    u = np.zeros((len(t),3))
    y = x.copy()
    # With a known planar front, remove the empty layer exactly at contact.
    wet_dt = dt-eps if touch else dt
    y[:,2] += wet_dt*(1-x[:,2])/(1-z[0])
    h = Mesh(x,t,y,wet_dt)
    top = (x[h.f,2]==1).all(axis=1)
    new,v,load,p,r = advance(h,"remap" if mode=="event" else mode,m,u,top,True)
    kick = -load[x[:,2]==z[0],2].sum()
    expected = float(dt>eps)
    emit("impact",mode,n,1,**r,thin=exponent,exact_export=max(0.,dt-eps),target=expected,
         outlet_error=abs(r["export"]-max(0.,dt-eps)),speed_error=norm(v[new>0]-[0,0,expected]),
         impulse=kick,impulse_error=abs(kick-expected),min_volume=h.v.min())


def sphere(mode,n,layers):
    # Initial flooded impulse around the actual N4 skin with zero initial deformation.
    import os
    from scipy import sparse as sp
    from Water import obstacle,root
    import subprocess
    assert n==4 and mode=="coupled"
    with (root/"ball4h.mesh").open() as stream:
        for _ in range(3):
            next(stream)
        x = np.loadtxt(stream,max_rows=int(next(stream)))[:,:3]
    env = dict(os.environ,LD_LIBRARY_PATH=os.environ["FOLD_LIBS"])
    program = root/"build/examples/PETSc/FreeSurface/FoldResponse"
    with subprocess.Popen([program],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,env=env) as proc:
        print("solid PID",proc.pid,flush=True)
        count,mass = map(float,proc.stdout.readline().split())
        count = int(count)
        data = np.loadtxt(proc.stdout,max_rows=count)
        faces = data[:,:3].astype(int)
        area = data[:,3:]
        mobility = np.loadtxt(proc.stdout,max_rows=count)
        ids,f = np.unique(faces,return_inverse=True)
        f = np.sort(f.reshape(-1,3),axis=1)
        size = len(ids)
        points = np.vstack([r*x[ids] for r in np.linspace(1.,2.,layers+1)])
        prism = np.column_stack([f,f+size])
        t = np.vstack([prism[:,cols]+j*size for j in range(layers)
                       for cols in ([0,1,2,5],[0,1,4,5],[0,3,4,5])])
        neg = volume(points,t)<0
        t[neg] = t[neg][:,[0,1,3,2]]
        h = Mesh(points,t)
        lookup = {tuple(tri):i for i,tri in enumerate(h.f)}
        wall = np.array([lookup[tuple(tri)] for tri in f])
        assert norm(h.face[wall]-area)<1.e-12
        mirror = (points[h.f,1]==0.).all(axis=1)
        outlet = h.bound & (h.f>=(size*layers)).all(axis=1)
        assert h.bound.sum()==len(wall)+mirror.sum()+outlet.sum()
        g = h.gradient("face")
        take = sp.csc_matrix((np.ones(count),(wall,np.arange(count))),shape=(len(h.f),count))
        # The mirror plane enforces exact symmetry. Its reaction can have either sign.
        # Eliminate that normal velocity component before imposing unilateral pressure.
        allowed = np.ones((len(t),3))
        allowed[(h.left[mirror]//4),1] = 0.
        inv = sp.diags((allowed/h.v[:,None]).ravel())
        fluid = g.T@inv@g
        a = fluid+take@sp.csc_matrix(mobility)@take.T
        b = take@area[:,2]  # ball velocity -ez
        free = ~(outlet|mirror)
        p = np.zeros(len(h.f))
        p[free],residual,it = obstacle(a[:,free][free,:],b[free])
        water = -(inv@(g@p)).reshape(-1,3)
        proc.stdin.write(" ".join(map(str,p[wall]))+"\n")
        proc.stdin.flush()
        dx,dz,body_jump,work = map(float,proc.stdout.readline().split())
        assert proc.wait()==0
    impulse = p[wall]@area
    fluid_p = h.v@water
    norm_water = h.v@dot(water,water)
    # Initial translation contributes -I_z to solid kinetic change.
    expected_loss = .5*norm_water+body_jump
    loss = impulse[2]-expected_loss
    emit("sphere",mode,n,layers,kkt=residual,iterations=it,min_p=p.min(),max_p=p.max(),
         projection=loss,ledger=abs(loss-expected_loss),mass=mass,impulse=impulse[2],
         momentum=max(abs(dx),abs(dz),norm((impulse+fluid_p)[[0,2]])),solid_work_error=abs(2*body_jump-work),
         response_error=abs(work-p[wall]@mobility@p[wall]),symmetry=norm(mobility-mobility.T),
         contact_faces=int((p[wall]>0).sum()),wall_residual=norm(np.minimum(p[wall],(a@p-b)[wall])))


def layers(mode,n,which):
    # A and B have identical P0 water storage in every background tetrahedron.
    # Common dry ends also give the same P1 vertex distances to water.
    assert which in (0,1)
    g,a,b,dt = .01,.1,.9,.025
    s = (1-1/np.sqrt(2))/2
    l,r = a+(b-a)*s,b-(b-a)*s
    intervals = [[(g,l),(.5,r),(b,1-g)],[(g,a),(l,.5),(r,1-g)]]
    axis = np.linspace(0,1,n+1)
    x,t = grid([axis,axis,[0.,1.]])
    high = (x[t,2]==1).sum(axis=1)
    # Exact CDF of height in a tetrahedron with k vertices on the upper plane.
    def cdf(z):
        return np.choose(high-1,[1-(1-z)**3,3*z*z-2*z**3,z**3])
    fill = np.array([sum(cdf(hi)-cdf(lo) for lo,hi in pieces) for pieces in intervals])
    phi = np.array([np.min(np.abs(x[:,2,None]-np.ravel(pieces)),axis=1) for pieces in intervals])
    assert norm(fill[0]-fill[1])<1.e-14 and norm(phi[0]-phi[1])<1.e-14
    exact = intervals[which][0][1]-g
    projected = volume(x,t)*fill[which]
    # Use the common exact moments (roundoff canonicalised) for the aggregate check.
    if mode=="remap":
        m = volume(x,t)*np.round(fill[which],14)
        y = x.copy()
        y[:,2] += dt*(1-x[:,2])
        h = Mesh(x,t,y,dt)
        post,v,f,p,stats = advance(h,mode,m,np.zeros((len(t),3)),h.center[:,2]==1,True)
        impulse = -f[x[:,2]==0,2].sum()
    elif mode=="fitted":
        # Retain ALL interfaces until the event. Move the top free face of the
        # first piece with the plug. The two other pieces stay at rest.
        xs,ts,ys = [],[],[]
        for i,(lo,hi) in enumerate(intervals[which]):
            points,cells = grid([axis,axis,np.linspace(lo,hi,n+1)])
            ts.append(cells+sum(map(len,xs)))
            xs.append(points)
            end = points.copy()
            if i==0:
                end[:,2] += dt-g
            ys.append(end)
        x,t = np.vstack(xs),np.vstack(ts)
        h = Mesh(x,t,np.vstack(ys),dt-g)
        free_surface = (np.ptp(x[h.f,2],axis=1)==0)&(x[h.f[:,0],2]!=g)
        m = h.v
        post,v,f,p,stats = advance(h,"remap",m,np.zeros((len(t),3)),free_surface,True)
        impulse = -f[x[:,2]==g,2].sum()
        # Independent post-impact velocities for the three exact plugs.
        stats["speed_error"] = norm(v[:,2]-(x[t,2].mean(axis=1)<g+exact))
    else:
        raise ValueError(mode)
    emit("layers",mode,n,1,**stats,geometry=which,impulse=impulse,target=exact,
         impulse_error=abs(impulse-exact),distance_difference=norm(phi[0]-phi[1]),
         fraction_difference=norm(fill[0]-fill[1]),initial_volume=projected.sum(),
         final_mass_error=abs(post.sum()-projected.sum()),min_fraction=fill.min(),max_fraction=fill.max())


def openings(mode,n,steps):
    # First shear kick, before any partial filling. A separating triangle needs
    # at least one pair of distinct vertex traces in a fitted P1 transport.
    x,t = crease(n)
    h = Mesh(x,t,shear(x,8/steps),1/steps)
    top = h.center[:,2]==2.
    v,p,f,q,kick = h.impulse("face",h.v,np.zeros((len(t),3)),top,slack=True)
    opening = -np.bincount(h.ids,weights=q)
    # Duplicate each vertex on the components of its star joined across
    # contacting faces. No shared liquid face may open when it has pressure.
    from scipy import sparse as sp
    from scipy.sparse.csgraph import connected_components
    keep = ~h.bound & (p>1.e-10)
    def corners(side):
        owner = side//4
        idx = (t[owner,:,None]==h.f[:,None,:]).argmax(axis=1)
        return owner[:,None]*4+idx
    i,j = corners(h.left),corners(h.right)
    rows,cols = i[keep].ravel(),j[keep].ravel()
    graph = sp.coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(t.size,t.size))
    count,labels = connected_components(graph,directed=False)
    stuck = (labels[i]==labels[j]).all(axis=1)
    released = ~h.bound & (opening>1.e-10)
    blocked = stuck & released
    # If only the zero-gap rim of a single triangle stays shared, a
    # centroid split can open it with three linear subtriangles per side.
    print("contact",keep.sum(),"released",released.sum(),"blocked",blocked.sum())
    if blocked.any():
        idx = np.argmax(opening*blocked)
        print("worst",idx,h.f[idx],x[h.f[idx]],opening[idx],p[idx])
    np.savetxt("gaps.csv",np.column_stack([h.f,h.center,p,opening,stuck,h.bound]),
               delimiter=",",header="a,b,c,x,y,z,impulse,gap,locked,boundary")
    emit("openings",mode,n,steps,**kick,released=released.sum(),locked=blocked.sum(),
         opening=opening[released].sum(),lost=opening[blocked].sum(),worst=norm(opening[blocked]))


def boundary(mode,n,steps):
    # Recover the separating free surface at the first kick of the crease.
    # Shared contact vertices must have nonnegative normal clearance in
    # every incident facet. A positive impulse pins all three normal traces.
    from scipy import sparse as sp
    from scipy.sparse.linalg import lsqr
    from scipy.optimize import linprog
    x,t = crease(n)
    y = shear(x,8/steps)
    h = Mesh(x,t,y,1/steps)
    top = h.center[:,2]==2.
    v,p,f,q,kick = h.impulse("face",h.v,np.zeros((len(t),3)),top,slack=True)
    wall = np.flatnonzero(h.bound & ~top)
    tri = h.f[wall]
    gap = -q[h.left[wall]]
    normals = -h.face[wall]
    opened = gap>1.e-10
    # One row per triangle and vertex. Averages give signed swept volumes
    # in the linearised kinematics of the face pressure solve.
    ni = np.arange(tri.size).reshape(-1,3,1)
    col = tri[:,:,None]*3+np.arange(3)
    c = sp.coo_matrix((np.broadcast_to(normals[:,None,:],col.shape).ravel(),
        (np.broadcast_to(ni,col.shape).ravel(),col.ravel())),shape=(tri.size,3*len(x))).tocsr()
    avg = sp.kron(sp.eye(len(tri)),np.ones((1,3))/3).tocsr()
    mat = avg@c
    d = lsqr(mat,gap,atol=1.e-14,btol=1.e-14,iter_lim=1000)[0]
    defect = mat@d-gap
    # Bound the maximum absolute error with no penetration anywhere.
    column = sp.csr_matrix(-np.ones((len(tri),1)))
    ub = sp.vstack([sp.hstack([mat,column]),sp.hstack([-mat,column]),sp.hstack([-c,sp.csr_matrix((tri.size,1))])])
    opt = linprog(np.r_[np.zeros(c.shape[1]),1.],A_ub=ub,b_ub=np.r_[gap,-gap,np.zeros(tri.size)],
                  bounds=(None,None),method="highs",options={"primal_feasibility_tolerance":1.e-10})
    assert opt.success
    owner = h.left[wall]//4
    request = np.bincount(owner,weights=np.maximum(0,gap),minlength=len(t))
    # Insert one independent vertex per separating face, move it normally
    # and keep the rim fixed. Check all three resulting tetrahedra.
    worst = 1.
    for idx in np.flatnonzero(opened):
        a,b,d = y[tri[idx]]
        end = np.cross(b-a,d-a)/2
        if end@normals[idx]<0:
            end *= -1
        z = (a+b+d)/3+3*gap[idx]*end/(end@end)
        w = y[t[owner[idx],h.left[wall[idx]]%4]]
        for aa,bb in [(a,b),(b,d),(d,a)]:
            axis = np.cross(bb-aa,w-aa)
            ratio = axis@(z-aa)/(axis@((a+b+d)/3-aa))
            worst = min(worst,ratio)
    np.savetxt("boundary.csv",np.column_stack([tri,h.center[wall],p[wall],gap,defect,mat@opt.x[:-1]-gap]),
               delimiter=",",header="a,b,c,x,y,z,impulse,gap,ls_error,lp_error")
    emit("boundary",mode,n,steps,**kick,released=opened.sum(),opening=gap[opened].sum(),
         peak_gap=norm(gap),fit_l2=np.linalg.norm(defect),fit_inf=opt.fun,
         residual_ratio=opt.fun/norm(gap),max_fraction=np.max(request/h.new),centroid_min=worst)


def split(mode,n,steps,substeps=1):
    # First release: insert a free vertex on each opening face, retaining
    # the material rim. Move towards the opposite vertex to keep all children positive.
    dt = 1/steps
    x,t = crease(n)
    y = shear(x,8*dt)
    z = shear(x,8*dt*(1+1/substeps))
    h = Mesh(x,t,y,dt)
    top = h.center[:,2]==2.
    v,p,f,q,kick = h.impulse("face",h.v,np.zeros((len(t),3)),top,slack=True)
    wall = np.flatnonzero(h.bound & ~top)
    gap = -q[h.left[wall]]
    released = wall[gap>1.e-10]
    owner = h.left[released]//4
    void = -q[h.left[released]]
    assert len(set(owner))==len(owner)
    frac = void/h.new[owner]
    assert np.max(frac)<1
    tri = h.f[released]
    opp = t[owner,h.left[released]%4]
    def positions(points):
        b = points[tri].mean(axis=1)
        return np.vstack([points,b+frac[:,None]*(points[opp]-b)])
    next_x,next_y = positions(y),positions(z)
    keep = np.ones(len(t),bool)
    keep[owner]=False
    idx = np.arange(len(released))+len(x)
    child = np.vstack([np.column_stack([opp,idx,tri[:,k],tri[:,(k+1)%3]]) for k in range(3)])
    neg = volume(next_x,child)<0
    child[neg] = child[neg][:,[0,1,3,2]]
    cells = np.vstack([t[keep],child])
    parents = np.r_[np.flatnonzero(keep),np.tile(owner,3)]
    amount = volume(next_x,cells)
    actual = np.bincount(parents,weights=amount)
    h.new[owner] -= void
    assert norm(actual-h.new)<1.e-12
    m,u,flow = h.transport(h.v,v,q,top,True)
    h2 = Mesh(next_x,cells,next_y,dt/substeps)
    assert norm(m-h.new)<1.e-10
    free = (h2.f>=len(x)).any(axis=1)&h2.bound
    assert free.sum()==3*len(idx)
    port = free|(h2.center[:,2]==2.)
    rim = None
    if mode in ("edgeforce","supported"):
        sub = np.flatnonzero(free)
        face = h2.f[sub]
        target = next_x[tri[face[:,2]-len(x)]]
        direction = np.cross(target[:,1]-target[:,0],target[:,2]-target[:,0])
        direction *= np.sign(dot(direction,next_x[opp[face[:,2]-len(x)]]-target[:,0]))[:,None]
        direction /= np.linalg.norm(direction,axis=1)[:,None]
        # The largest wall speed is the binding one for a constant cell velocity.
        vertex = np.where(dot(h2.w[face[:,0]]-h2.w[face[:,1]],direction)>=0,face[:,0],face[:,1])
        rim = h2.left[sub]//4,vertex,direction
        if mode=="supported":
            _,base_p,_,_,_ = h2.impulse("face",h2.v,u[parents],port,slack=True)
            loaded = h2.f[h2.bound & ~port & (base_p>0)]
            eligible = np.array([np.any((loaded==a).any(axis=1) & (loaded==b).any(axis=1))
                                 for a,b in face[:,:2]])
            rim = tuple(q[eligible] for q in rim)
    w,p2,load,rate,r = h2.impulse("face",h2.v,u[parents],port,slack=True,rim=rim)
    r["edge_impulse"] = p2[len(h2.f):].sum()
    r["line_only"] = 0.
    if rim is not None:
        # Check whether a positive bulk pressure actually acts on any
        # wet triangle containing the same edge after the coupled solve.
        pressure_faces = h2.f[h2.bound & ~port & (p2[:len(h2.f)]>0)]
        support = np.array([np.any((pressure_faces==a).any(axis=1) & (pressure_faces==b).any(axis=1))
                            for a,b in face[:,:2]])
        if mode=="supported":
            support = support[eligible]
        r["line_only"] = p2[len(h2.f):][~support].sum()
    if mode in ("refined","substep","edgeforce","supported"):
        return refine_free(n,steps,x,z,h2,idx,tri,opp,free,w,rate,kick,flow,r,mode,substeps)

    # For the second kick keep the computed cell velocities. Fit a straight
    # path for each free vertex with the rim on the moving original triangle.
    data = []
    required = np.zeros_like(next_y)
    for k,j in enumerate(idx):
        sub = np.flatnonzero(free & (h2.f==j).any(axis=1))
        assert np.all(h2.f[sub,2]==j)
        start = next_x[h2.f[sub]]
        a,b,c = start.transpose(1,0,2)
        sign = np.sign(dot(np.cross(b-a,c-a),h2.s.reshape(-1,3)[h2.left[sub]]))
        def flux(move):
            end = next_y[h2.f[sub]]
            end[:,2] += move
            def normal(points):
                a,b,c = points.transpose(1,0,2)
                return np.cross(b-a,c-a)*sign[:,None]/2
            area = (normal(start)+4*normal(.5*(start+end))+normal(end))/6
            return dot(area,dt*w[h2.left[sub]//4]-(end-start).mean(axis=1))
        # Dependence on the one moving apex is affine. Any quadratic
        # term is a triple product involving that displacement twice.
        rhs = rate[h2.left[sub]]
        assert norm(flux(np.zeros(3))-rhs)<1.e-12
        mat = np.column_stack([rhs-flux(d) for d in np.eye(3)])
        if mode=="linear":
            move = np.linalg.solve(mat,rhs)
        else:
            direction = z[opp[k]]-z[tri[k]].mean(axis=0)
            move = direction*rhs.sum()/(mat.sum(axis=0)@direction)
        required[j] = move
        assert norm(flux(move)-rhs+mat@move)<1.e-12
        base = z[tri[k]]
        normal = np.cross(base[1]-base[0],base[2]-base[0])
        frac_new = frac[k]+normal@move/(normal@(z[opp[k]]-base[0]))
        data.append([j,*sub,*rhs,*move,frac[k],frac_new,norm(flux(move)),np.linalg.cond(mat),
                     *mat.ravel(),norm(flux(move).sum())])
    trial = next_y+required
    ratio = volume(trial,cells)/h2.new
    table = np.array(data)
    np.savetxt("split.csv",table,delimiter=",",header="vertex,f0,f1,f2,q0,q1,q2,dx,dy,dz,old_fraction,requested_fraction,flux_defect,condition,m00,m01,m02,m10,m11,m12,m20,m21,m22,net")
    print("minimum",table[table[:,11].argmin()])
    print("inverted",np.flatnonzero(ratio<=0))
    np.savetxt("orientation.csv",np.column_stack([cells,ratio]),delimiter=",",header="a,b,c,d,ratio")
    emit("split",mode,n,steps,**kick,**flow,released=len(owner),first_cut_error=norm(actual-h.new),
         min_child_fraction=1-frac.max(),second_ledger=r["ledger"],second_momentum=r["momentum"],
         second_kkt=r["kkt"],max_move=norm(required),min_orientation=ratio.min(),
         min_gap_fraction=table[:,11].min(),negative_count=int((table[:,11]<0).sum()),
         swept_error=table[:,12].max(),condition=table[:,13].max(),net=table[:,-1].max(),
         new_internal_gaps=int(((~h2.bound)&(np.bincount(h2.ids,weights=rate)<-1.e-10)).sum()))


def refine_free(n,steps,x,z,h,idx,tri,opp,free,u,rate,kick,flow,r,mode,substeps):
    # One new vertex per subtriangle, initially at its centroid. Follow
    # the line to the opposite vertex. Require exact space-time flux on
    # each of the three patches before subdivision. Advancing into the
    # dry region is allowed only up to the material surface.
    new = h.x+h.dt*h.w
    select = np.flatnonzero(free)
    face = h.f[select]
    owners = h.left[select]//4
    other = h.t[owners,h.left[select]%4]
    parent = face[:,2]-len(x)
    assert np.array_equal(other,opp[parent])
    direction = new[other]-new[face].mean(axis=1)
    def flux(fraction):
        val = np.zeros(len(select))
        for i in range(3):
            start = np.stack([h.x[face[:,i]],h.x[face[:,(i+1)%3]],h.x[face].mean(axis=1)],axis=1)
            end = np.stack([new[face[:,i]],new[face[:,(i+1)%3]],new[face].mean(axis=1)+fraction[:,None]*direction],axis=1)
            def normal(points):
                a,b,c = points.transpose(1,0,2)
                return np.cross(b-a,c-a)/2
            sign = np.sign(dot(normal(start),h.s.reshape(-1,3)[h.left[select]]))
            area = sign[:,None]*(normal(start)+4*normal(.5*(start+end))+normal(end))/6
            val += dot(area,h.dt*u[owners]-(end-start).mean(axis=1))
        return val
    rhs = rate[h.left[select]]
    assert norm(flux(np.zeros(len(face)))-rhs)<1.e-12
    frac = rhs/(rhs-flux(np.ones(len(face))))
    point = new[face].mean(axis=1)+frac[:,None]*direction
    base = z[tri[parent]]
    normal = np.cross(base[:,1]-base[:,0],base[:,2]-base[:,0])
    clearance = dot(normal,point-base[:,0])/dot(normal,new[other]-base[:,0])
    # Negative clearance on this ray must lie within the parent's wall
    # triangle to count as a material crossing.
    at_wall = (point-clearance[:,None]*new[other])/(1-clearance[:,None])
    e0,e1 = base[:,1]-base[:,0],base[:,2]-base[:,0]
    b = dot(normal,np.cross(at_wall-base[:,0],e1))/dot(normal,normal)
    c = dot(normal,np.cross(e0,at_wall-base[:,0]))/dot(normal,normal)
    inside = np.minimum.reduce([b,c,1-b-c])>=-1.e-10
    crossing = (clearance<-1.e-10)&inside
    # At t=0+ the two rim vertices of each subtriangle touch the
    # prescribed material. A negative one-sided relative normal velocity
    # immediately closes part of the free patch along that edge.
    start_base = h.x[tri[parent]]
    s = np.cross(start_base[:,1]-start_base[:,0],start_base[:,2]-start_base[:,0])
    s *= np.sign(dot(s,h.x[other]-start_base[:,0]))[:,None]
    s /= np.linalg.norm(s,axis=1)[:,None]
    edge = face[:,:2]
    vn = dot(s[:,None,:],u[owners,None,:]-h.w[edge])
    # At an interior point of the old edge the material can end at a crease.
    # Check coplanarity of each adjoining original material triangle.
    # Only use edges with positive interior clearance in that plane on both sides.
    other_faces = np.vstack([h.f[h.bound & ~free],tri])
    flat = []
    for k,(va,vb) in enumerate(edge):
        other_tri = other_faces[(other_faces==va).any(axis=1)&(other_faces==vb).any(axis=1)]
        flat.append(any(norm((h.x[t]-h.x[va])@s[k])<1.e-12 for t in other_tri if not np.array_equal(t,tri[parent[k]])))
    flat = np.array(flat)
    # Check the whole relative interior, including the first and last
    # eighth points. A midpoint can miss a change of sign along the edge.
    speed = np.minimum(vn[:,0]*7+vn[:,1],vn[:,1]*7+vn[:,0])/8
    approach = flat & (speed<-1.e-10)
    path = np.flatnonzero(approach)
    corners = h.x[edge]
    alpha = np.where(vn[:,0]<=vn[:,1],.125,.875)[:,None]
    start = corners[:,0]+alpha*(corners[:,1]-corners[:,0])
    # Independent material check. Translate a point by the post-kick
    # velocity, then invert the prescribed solid shear analytically.
    small = min(h.dt*.01,1.e-7)
    # Probe strictly inside an element as well as the edge limit.
    interior = start+1.e-8*(h.x[face[:,2]]-start)+1.e-9*(h.x[other]-start)
    moved = interior+small*u[owners]
    moved[:,0] -= 8*(1/steps+small)*(np.maximum(0.,moved[:,2]-.5)-1/16)
    penetration = 1-np.maximum.reduce([abs(moved[:,0]),moved[:,1],abs(moved[:,2])])
    body = approach & (penetration>1.e-12) & (moved[:,1]>0)
    if body.any():
        k = np.argmax(body*penetration)
        print("approach",select[k],edge[k],interior[k],s[k],vn[k],u[owners[k]],moved[k],penetration[k],flush=True)
    np.savetxt("children.csv",np.column_stack([select,owners,parent,rhs,frac,clearance,b,c,flux(frac),flat,vn,edge,speed,interior,u[owners],penetration]),
               delimiter=",",header="face,owner,parent,q,motion,clearance,b,c,residual,flat,v0,v1,node0,node1,speed,x,y,z,ux,uy,uz,penetration")
    emit("split",mode,n,steps,**kick,**flow,released=len(idx),second_kkt=r["kkt"],edge_impulse=r["edge_impulse"],line_only=r["line_only"],
         min_orientation=(1-frac).min(),min_gap_fraction=clearance.min(),substeps=substeps,
         negative_count=int(crossing.sum()),swept_error=norm(flux(frac)),rim_count=len(path),
         worst_closing=min(speed[flat],default=0.),body_count=body.sum(),
         probe_dt=small,penetration=max(penetration[body],default=0.),second_ledger=r["ledger"],second_momentum=r["momentum"],
         new_internal_gaps=int(((~h.bound)&(np.bincount(h.ids,weights=rate)<-1.e-10)).sum()))


def substep(mode,n,factor):
    split(mode,n,128,factor)


if __name__=="__main__":
    case,mode,n,steps = sys.argv[1:]
    globals()[case](mode,int(n),int(steps))
    elapsed = time.monotonic()-started
    usage = [resource.getrusage(scope) for scope in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN)]
    charge = sum(a.ru_utime+a.ru_stime for a in usage)
    with open("worker","w") as f:
        print(elapsed,charge,os.sched_getaffinity(0)=={cpu},file=f)
