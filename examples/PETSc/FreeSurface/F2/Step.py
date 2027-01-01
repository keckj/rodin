# Distributed under the Boost Software License, Version 1.0.
"""Strong iteration of the S3 material and F2 face projector on a flooded skin."""
import os
from pathlib import Path
import subprocess
import numpy as np
from Fold import ball,shell
from Water import root,norm,dot
from Fraction import UnitMesh,kick,geometric
from scipy.sparse.linalg import cg,LinearOperator

class Material:
    def __init__(self,n,speed):
        base = Path.cwd()/"solid"
        wd = base/"a/b/c"
        wd.mkdir(parents=True)
        (base/"ball4h.mesh").symlink_to(f"../../../../ball{n}h.mesh")
        env = dict(os.environ,LD_LIBRARY_PATH=os.environ["FOLD_LIBS"])
        self.proc = subprocess.Popen([root/"build/examples/PETSc/FreeSurface/FoldStep"],cwd=wd,
                    stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,env=env)
        print("Material",self.proc.pid,flush=True)
        self.issue(str(speed))
        count,tri,mass = self.proc.stdout.readline().split()
        self.size = int(count)
        self.mass = float(mass)
        data = np.loadtxt(self.proc.stdout,max_rows=self.size)
        facets = np.loadtxt(self.proc.stdout,max_rows=int(tri)).astype(int)
        self.keys = self.proc.stdout.readline().strip().split(",")[1:]
        ids = data[:,0].astype(int)
        self.x = data[:,1:]
        self.f = np.sort(np.searchsorted(ids,facets),axis=1)
        ref,_,faces = ball(n)
        assert np.allclose(self.x,ref[ids],rtol=0,atol=1.e-14)
        assert set(map(tuple,ids[self.f]))==set(map(tuple,faces))

    def issue(self,action,load=None):
        print(action,file=self.proc.stdin)
        if load is not None:
            np.savetxt(self.proc.stdin,load,fmt="%.17g")
        self.proc.stdin.flush()

    def send(self,*args):
        self.issue(*args)
        v = np.loadtxt(self.proc.stdout,max_rows=self.size)
        assert v.shape==self.x.shape and np.isfinite(v).all()
        return v

    def stop(self):
        self.proc.stdin.close()
        assert self.proc.wait()==0

def distribute(ids,forces,count):
    load = np.zeros((count,3))
    for j in range(3):
        np.add.at(load,ids[:,j],forces/3)
    return load

def recoil(force,mass):
    return force.sum(axis=0)*[1.,0.,1.]/mass

def attach(s,h,wall,port,m,u,p,velocity,trace_map=None,prior=None):
    # Apply symmetry after donor mixing. There is only one reflection plane.
    mirror = h.left[h.bound & ~wall & ~port]//4
    reflect = .5*m[mirror]@u[mirror,1]**2
    u[mirror,1] = 0.
    speed = s.send("accept")
    facets = h.f[wall]
    cell = h.left[wall]//4
    vectors = h.face[wall] if trace_map is None else h.s.reshape(-1,3)[h.left[wall]]
    area = np.linalg.norm(vectors,axis=1)
    n = vectors/area[:,None]
    normal = n.copy()
    normal[np.isin(cell,mirror),1] = 0.
    cover = m[cell]>=(1-1.e-7)*h.new[cell]
    if prior is not None:
        attached = np.zeros(len(m),bool)
        spread = attached.copy()
        attached[cell] = prior
        donor = np.where(h.flux>0,h.left,h.right)//4
        target = np.where(h.flux>0,h.right,h.left)//4
        spread[target[(~h.bound)&(h.flux!=0)&attached[donor]]] = True
        cover |= (prior|spread[cell]) & (m[cell]>1.e-7*h.new[cell])
    wet = (p[wall]>0)&(n[:,2]>=0)&cover
    steps = 0
    while True:
        j = np.flatnonzero(wet)
        scale = np.sqrt(m[cell[j]]/dot(normal[j],normal[j]))
        def load(value):
            if trace_map is not None:
                return trace_map[j].T@(value[:,None]*n[j])
            return distribute(facets[j],value[:,None]*n[j],s.size)
        def trace(v):
            if trace_map is not None:
                return dot(n[j],trace_map[j]@v)
            return dot(n[j],v[facets[j]].mean(axis=1))
        def action(x):
            nonlocal steps
            steps += 1
            L = load(x*scale)
            return x+scale*trace(s.send("response",L)+recoil(L,s.mass))
        rhs = scale*(dot(n[j],u[cell[j]])-trace(speed+velocity))
        if len(j):
            result,ok = cg(LinearOperator((len(j),len(j)),matvec=action,dtype=float),rhs,
                           rtol=1.e-12,atol=1.e-13,maxiter=len(j)+1)
            assert ok==0
        else:
            result = rhs
        value = result*scale
        release = value < -p[wall][j]*area[j]
        if not release.any():
            break
        wet[j[release]] = False
    L = load(value)
    delta = -normal[j]*(value/m[cell[j]])[:,None]
    before = u.copy()
    u[cell[j]] += delta
    jump = recoil(L,s.mass)
    new_speed = s.send("film",L)
    info = dict(zip(s.keys,map(float,s.proc.stdout.readline().strip().split(",")[1:]),strict=True))
    work = np.sum(L*((new_speed+speed+jump)/2+velocity))
    water = .5*m@(dot(u,u)-dot(before,before))
    loss = .5*m[cell[j]]@dot(delta,delta)+.5*s.mass*dot(jump,jump)
    dx = new_speed-speed
    # The constrained response has kinetic jump norm L.dx.
    loss += .5*np.sum(L*dx)
    momentum = m@(u-before)+L.sum(axis=0)
    if prior is not None:
        prior[:] = False
        prior[j] = True
        info.update(film_x=L[:,0].sum(),film_z=L[:,2].sum(),film_norm=np.abs(value).sum(),
                    film_water_work=-work,film_work_total=work)
    # Work against the mean solid velocity equals the opposite water work
    # plus half the combined jump norm. Check the final normal trace too.
    return u,velocity+jump,dict(film=len(j),film_iterations=steps,film_loss=loss,reflection=reflect,
        film_ledger=abs(work+water+loss),film_momentum=norm(momentum[[0,2]]),
        film_residual=norm(dot(n[j],u[cell[j]])-trace(new_speed+velocity+jump)),
        net_min=(p[wall][j]*area[j]+value).min(initial=0.),**info)

def simulate(case,method,n,k,gap,end,layers="2"):
    U = 10
    s = Material(n,U)
    try:
        return solve(s,method,k*1.e-6*U/.0262,int(layers))
    finally:
        s.stop()

def solve(s,method,dt,layers):
    x,t = shell(s.x,s.f,layers,2.)
    base = UnitMesh(x,t)
    wall = (base.f<s.size).all(axis=1)
    port = (base.f>=layers*s.size).all(axis=1)
    assert wall.sum()==len(s.f)
    m = base.v
    u = np.zeros((len(t),3))
    imposed = np.array([0.,0.,-1.])
    guess = np.broadcast_to(imposed,s.x.shape).copy()
    old = []
    errors = []
    trace = open("progress","w")
    # Use the same three-component velocity trace for kinematics and work.
    for i in range(240):
        y = x.copy()
        y[:s.size] += dt*guess
        h = UnitMesh(x,t,y,dt)
        post,p,r = kick(h,m,u,wall,port,wall)
        L = distribute(h.f[wall],p[wall,None]*h.face[wall],s.size)
        jump = recoil(L,s.mass)
        velocity = imposed+jump
        target = (s.send(f"trial {dt:.17g}",L)-s.x)/dt+velocity
        residual = target-guess
        mismatch = norm(residual)
        print(i+1,mismatch,norm(guess),jump[2],r["kkt"],file=trace,flush=True)
        if mismatch<=1.e-6:
            break
        if method=="plain":
            guess += .1*residual
        else:
            old.append(guess.ravel().copy())
            errors.append(residual.ravel().copy())
            old,errors = old[-13:],errors[-13:]
            if len(old)>1:
                D = np.diff(errors,axis=0).T
                coef = np.linalg.lstsq(D,errors[-1],rcond=1.e-10)[0]
                guess += (.2*errors[-1]-(np.diff(old,axis=0).T+.2*D)@coef).reshape(guess.shape)
            else:
                guess += .2*residual
    trace.close()
    r.pop("rate")
    if mismatch>1.e-6:
        raise ValueError(f"unconverged {mismatch}")
    # Recompute the geometry for accepted motion before transporting.
    y[:s.size] = x[:s.size]+dt*target
    accepted = UnitMesh(x,t,y,dt)
    new,v,d = geometric(accepted,m,post,port,None,"prism")
    previous = .5*new@dot(v,v)
    v,last,film = attach(s,accepted,wall,port,new,v,p,velocity)
    correction = -np.sum(L*residual)
    translation = .5*s.mass*(dot(last,last)-1)
    pressure_loss = r["projection"]+correction+.5*s.mass*dot(jump,jump)
    # Water begins at rest. Recover the outflow energy from transport.
    exportK = .5*m@dot(post,post)-d["mixing"]
    # Film changes the inventory, so compute the transport end plus its
    # water change independently from the pre-film inventory.
    solid_end = .5*(film["solidK"]+film["stored"]+film["solidLoss"]-film["constraintWork"])
    combined = translation+solid_end+exportK-previous+.5*new@dot(v,v)+pressure_loss+d["mixing"]+film["film_loss"]+film["reflection"]
    row = dict(time=dt,impulse=s.mass*(last[2]+1),cumulative=s.mass*(last[2]+1),
               shift=translation,work_adjust=correction,coupled_loss=pressure_loss,
               fsi=i+1,mismatch=mismatch,min_volume_ratio=(accepted.new/base.v).min(),
               combined=abs(combined),body_ledger=abs(film["shapeDE"]),**r,**d,**film)
    return [row]
