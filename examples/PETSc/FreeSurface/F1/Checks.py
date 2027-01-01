# Distributed under the Boost Software License, Version 1.0.
"""Independent pressure, movement, topology and sliver controls."""
import csv
import sys
import time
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
    # Unit pressure impulse on the mean mode and a cosine horizontal perturbation.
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
    v,p,f,q,kick = mesh.impulse(mode,m,u,port,slack=slack)
    y,z,flow = mesh.transport(m,v,q,port)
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
        m,u,load,p,r = advance(h,mode,m,u,h.center[:,2]==2.,mode=="face")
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
        m,u,load,p,r = advance(h,mode,m,u,h.center[:,2]==1,mode=="face")
        if j==0 and mode=="face":
            d["p_left"] = np.mean(p[on_seam & left[h.left//4]])
            d["p_right"] = np.mean(p[on_seam & ~left[h.left//4]])
        if j==1:
            d["rejoined_change"] = abs(before-m[left].sum())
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
        m,u,load,p,r = advance(mesh,mode,m,u,mesh.center[:,2]==1,mode=="face")
        total -= load[x[:,2]==-.25,2].sum()
        if j+1==steps//2:
            early = total
        old = new
        log.add(dict(**r,impulse_so_far=total))
    log.done("contact",mode,n,steps,impulse=total,early=early,impulse_error=abs(total-1),
             final_mass_error=abs(m.sum()-.75))


if __name__=="__main__":
    case,mode,n,steps = sys.argv[1:]
    globals()[case](mode,int(n),int(steps))
