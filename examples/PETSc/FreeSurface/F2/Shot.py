# Distributed under the Boost Software License, Version 1.0.
"""S3 soft A, material triangles against tetrahedral water. Units R, U and rho."""
import csv
import os
from copy import copy
from time import monotonic
from pathlib import Path
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import cg
from Fraction import UnitMesh,dot,norm,volume,support,geometric,portion
from Early import obstacle
from Step import Material,attach,recoil
from Tow import inlet_mass
import Water

U = 16.35
R = .0262
angle = np.deg2rad(15.6)
gravity = np.array([0.,0.,-9.81*R/U**2])

def subdivision(f,size,r):
    # Refine every true material triangle, keeping coincident edge vertices.
    table = {}
    tris,weights = [],[]
    for face in f:
        ids = {}
        for j in range(r+1):
            for k in range(r-j+1):
                key = tuple((int(i),w) for i,w in zip(face,(r-j-k,j,k)) if w)
                if key not in table:
                    table[key] = len(table)
                    weights.extend((table[key],i,w/r) for i,w in key)
                ids[j,k] = table[key]
        for j in range(r):
            for k in range(r-j):
                tris.append((ids[j,k],ids[j+1,k],ids[j,k+1]))
                if j+k<r-1:
                    tris.append((ids[j+1,k],ids[j+1,k+1],ids[j,k+1]))
    a,b,w = zip(*weights)
    return sp.csr_matrix((w,(a,b)),shape=(len(table),size)),np.sort(tris,axis=1)

class Tank:
    def __init__(self,s,n,pitch,outer,extend):
        self.ref = s.x.copy()
        r = int(np.ceil(1/(pitch*n)))
        B,f = subdivision(s.f,s.size,r)
        inner = B@s.x
        size = len(inner)
        radii = [1.]
        dr = 2*pitch
        while radii[-1]<outer:
            radii.append(radii[-1]+dr)
            dr *= 1.16
        self.radii = np.array(radii)
        directions = inner/np.linalg.norm(inner,axis=1)[:,None]
        x = np.vstack([inner]+[a*directions for a in radii[1:]])
        prism = np.column_stack([f,f+size])
        t = np.vstack([prism[:,cols]+j*size for j in range(len(radii)-1)
                       for cols in ([0,1,2,5],[0,1,4,5],[0,3,4,5])])
        neg = volume(x,t)<0
        t[neg] = t[neg][:,[0,1,3,2]]
        h = UnitMesh(x,t)
        self.start = h
        self.wall = (h.f<size).all(axis=1)
        self.port = (h.f>=len(x)-size).all(axis=1)
        self.mirror = h.left[h.bound & ~self.wall & ~self.port]//4
        assert norm(h.face[h.bound & ~self.wall & ~self.port][:,[0,2]])<1.e-12
        assert self.wall.sum()==len(f)
        self.trace = sum(B[h.f[self.wall,j]] for j in range(3))/3
        self.B = B
        # Array f was constructed in material order. Rodin wall faces are
        # in mesh order. Preserve the correspondence for every subtriangle.
        index = {tuple(t):i//(r*r) for i,t in enumerate(f)}
        self.parent = np.array([index[tuple(sorted(t))] for t in h.f[self.wall]])
        assert np.all(np.bincount(self.parent)==r*r)
        self.extension = extend
        self.directions = directions
        if extend=="cut":
            weight = np.zeros(len(radii))
            weight[0] = 1.
        elif extend=="spread":
            weight = (self.radii[-1]-self.radii)/(self.radii[-1]-1)
        elif extend=="decay":
            weight = np.maximum(0,2-self.radii)
        elif extend in ("sleeve","rotate"):
            weight = np.maximum(0,1-(self.radii-1)/2.)
        else:
            raise ValueError(extend)
        self.weight = weight[:,None,None]
        self.triples = t[:,np.array([[j for j in range(4) if j!=i] for i in range(4)])]
        print("pitch",pitch,"split",r,"skin",len(f),"cells",len(t),"outer",radii[-1],flush=True)

    def geometry(self,x):
        if self.extension in ("sleeve","rotate"):
            # Keep the actual material positions. Interpolate the angular
            # and normal displacement separately in the two-radius band.
            inner = self.B@x
            size = np.linalg.norm(inner,axis=1)[:,None]
            weight = self.weight
            base = self.directions
            if self.extension=="rotate":
                # Remove the least-squares rigid rotation about the normal
                # to the symmetry plane before extending deformation.
                a,b = self.ref[:,[0,2]].T
                c,d = x[:,[0,2]].T
                angle = np.arctan2(a@d-b@c,a@c+b@d)
                C,S = np.cos(angle),np.sin(angle)
                base = base@np.array([[C,0.,S],[0.,1.,0.],[-S,0.,C]])
            direction = base+weight*(inner/size-base)
            direction /= np.linalg.norm(direction,axis=2)[:,:,None]
            y = (self.radii[:,None,None]+weight*(size-np.linalg.norm(self.B@self.ref,axis=1)[:,None]))*direction
            y[0] = inner
            return self.repair(y.reshape(-1,3))
        return self.start.x+(self.weight*(self.B@(x-self.ref))).reshape(-1,3)

    def repair(self,y):
        # Move only interior vertices. A volume derivative is a third of
        # the opposite inward normal. Limit each proposed move by averaging
        # the projections incident on the same vertex. Use accepted sweeps.
        t = self.start.t
        free = np.repeat((self.radii>1)&(self.radii<3),self.B.shape[0])
        symmetric = self.start.x[:,1]==0
        for it in range(200):
            ratio = volume(y,t)/self.start.v
            j = np.flatnonzero(ratio<.06)
            if not len(j):
                break
            a,b,c = y[self.triples[j]].transpose(2,0,1,3)
            grad = np.cross(b-a,c-a)*np.array([-1,1,-1,1])[None,:,None]/6
            ids = t[j]
            grad[~free[ids]] = 0.
            grad[:,:,1][symmetric[ids]] = 0.
            size = np.sum(grad**2,axis=(1,2))
            if size.min()==0.:
                break
            index,inv,count = np.unique(ids,return_counts=True,return_inverse=True)
            motion = np.zeros((len(index),3))
            scale = (.10-ratio[j])*self.start.v[j]/size
            np.add.at(motion,inv.ravel(),(scale[:,None,None]*grad).reshape(-1,3))
            y[index] += motion/count[:,None]
        if it:
            print("interior repair",it,ratio.min(),flush=True)
        return y

    def current(self,x,dt):
        # Push the reference Rodin area basis by the exact affine cofactor.
        h = copy(self.start)
        h.x,h.dt = x,dt
        h.v = volume(x,h.t)
        h.s = self.area(x)
        h.grad = -h.s/(3*h.v[:,None,None])
        h.face = h.s.reshape(-1,3)[h.left]
        assert h.v.min()>0
        return h

    def area(self,x):
        a,b,c = x[self.triples].transpose(2,0,1,3)
        return .5*np.cross(b-a,c-a)*np.array([1,-1,1,-1])[None,:,None]

    def move(self,h,y,velocity):
        h.new = volume(y,h.t)
        ratio = h.new/self.start.v
        if ratio.min()<=0:
            i = ratio.argmin()
            raise ValueError(f"turned water cell {i} layer {h.t[i].min()//self.B.shape[0]} J {ratio[i]}")
        h.avg = (h.s+4*self.area((h.x+y)/2)+self.area(y))/6
        h.w = (y-h.x)/h.dt+velocity
        h.face = h.avg.reshape(-1,3)[h.left]
        h.sweep = h.dt*dot(h.avg,h.w[h.f].mean(axis=1)[h.ids].reshape(-1,4,3))
        h.gcl = norm(h.new-h.v-h.sweep.sum(axis=1))
        assert h.gcl<1.e-11
        return ratio.min()

class Pressure:
    """Hold geometry fixed in the impulse. Apply the accepted sweeps in transport."""
    def __init__(self,tank,h,m,u,active,previous=None):
        self.h,self.m,self.u,self.tank = h,m,u,tank
        self.wall = tank.wall
        wet = m>1.e-12*h.v
        ids = h.ids.reshape(-1,4)
        free = ~h.bound | active
        free[ids[~wet].ravel()] = False
        self.p = np.zeros(len(free))
        self.ids = ids
        self.free = free
        self.inv = np.divide(1,m,out=np.zeros_like(m),where=wet)
        self.s = h.s.copy()
        self.s[tank.mirror,:,1] = 0.
        area = np.linalg.norm(h.s,axis=2)
        self.budget = np.maximum(0,h.v-m)[:,None]*area/area.sum(axis=1)[:,None]/h.dt
        self.b = np.bincount(h.ids,weights=(dot(self.s,u[:,None,:])-self.budget).ravel())
        block = (self.s@self.s.transpose(0,2,1))*self.inv[:,None,None]
        A = sp.coo_matrix((block.ravel(),(np.repeat(ids,4,axis=1).ravel(),np.tile(ids,(1,4)).ravel())),
                          shape=(len(free),len(free))).tocsr()
        self.A = A[free][:,free]
        self.scale = 1/np.sqrt(self.A.diagonal())
        D = sp.diags(self.scale)
        self.H = (D@self.A@D).tocsr()
        self.mask = np.ones(len(self.scale),bool)
        self.y = np.zeros(len(self.scale))
        if previous is not None:
            loose = np.bincount(h.ids,weights=np.repeat(m<(1-1.e-12)*h.v,4))
            self.mask = (loose[free]==0)|(previous[free]>0)
            self.y = previous[free]/self.scale
        self.steps = 0

    def solve(self,guess):
        h,wall = self.h,self.wall
        rhs = self.b.copy()
        rhs[wall] -= dot(h.face[wall],self.tank.trace@guess)
        b = rhs[self.free]
        g = self.scale*b
        if g.max(initial=0)<=0:
            self.y.fill(0.)
        else:
            if not self.steps:
                self.mask |= g>0
            for i in range(120):
                mask = self.mask
                M = self.H[mask][:,mask]
                val,code = cg(M,g[mask],x0=self.y[mask],rtol=1.e-11,atol=5.e-15,maxiter=10000)
                if code:
                    # The full set can include almost empty neighbours
                    # before any releases. Recheck a smaller feasible set.
                    if not i:
                        self.mask = (self.y>0)|(g>0)
                        self.y.fill(0.)
                        continue
                    if len(val)<20000:
                        val = sp.linalg.spsolve(M.tocsc(),g[mask])
                    else:
                        val,code = cg(M,g[mask],x0=val,rtol=1.e-11,atol=5.e-15,maxiter=30000)
                        if code:
                            raise ValueError(f"pressure CG {code} at active set {i}")
                self.steps += 1
                self.y.fill(0.)
                self.y[mask] = val
                test = self.y+g-self.H@self.y
                new = test>0
                if norm(test[new!=mask])<1.e-13:
                    break
                self.mask = new
            else:
                raise ValueError("unresolved pressure active set")
        self.p[self.free] = np.maximum(0,self.y*self.scale)
        self.kkt = norm(np.minimum(self.p[self.free],self.A@self.p[self.free]-b))
        return self.tank.trace.T@(self.p[wall,None]*h.face[wall])

    def accept(self,L,guess,target,s):
        p,h = self.p,self.h
        water_load = np.einsum("ni,nij->nj",p[self.ids],self.s)
        post = self.u-self.inv[:,None]*water_load
        post[self.tank.mirror,1] = 0.
        delta = post-self.u
        work = -np.sum(L*guess)
        change = .5*self.m@(dot(post,post)-dot(self.u,self.u))
        loss = .5*self.m@dot(delta,delta)+np.sum(p[self.ids]*self.budget)
        adjust = -np.sum(L*(target-guess))
        jump = recoil(L,s.mass)
        projection = work-change+adjust+.5*s.mass*dot(jump,jump)
        return post,dict(wall=work,work_adjust=adjust,projection=projection,ledger=abs(work-change-loss),
                  min_p=p.min(),max_p=p.max(),iterations=self.steps,kkt=self.kkt,
                  momentum=norm((self.m@delta+L.sum(axis=0))[[0,2]]))

def couple(s,op,free,predict,dt,output):
    guess = predict+free
    values,errors = [],[]
    for it in range(1,241):
        L = op.solve(guess)
        speed = free+recoil(L,s.mass)
        x = s.send(f"trial {dt:.17g}",L)
        target = (x-s.x)/dt+speed
        e = target-guess
        mismatch = norm(e)
        print(it,mismatch,op.kkt,op.steps,file=output,flush=True)
        if mismatch<=1.e-6:
            post,r = op.accept(L,guess,target,s)
            r.update(fsi=it,mismatch=mismatch)
            return x,speed,L,post,r
        if it in (60,120,180):
            values,errors = [],[]
        damping = .2 if it<60 else .08
        values.append(guess.ravel().copy())
        errors.append(e.ravel().copy())
        values,errors = values[-13:],errors[-13:]
        if len(values)>1:
            D = np.diff(errors,axis=0).T
            coef = np.linalg.lstsq(D,errors[-1],rcond=1.e-10)[0]
            guess += (damping*errors[-1]-(np.diff(values,axis=0).T+damping*D)@coef).reshape(guess.shape)
        else:
            guess += damping*e
    raise ValueError(f"coupling mismatch {mismatch}")

def simulate(case,method,n,k,gap,end,pitch,outer="4",extension="cut",normal="ls",contact="touch",transfer="single"):
    global U,angle,gravity
    U,degree = (21.32,31.91) if case=="V2" else (16.35,15.6)
    angle = np.deg2rad(degree)
    gravity = np.array([0.,0.,-9.81*R/U**2])
    Water.obstacle = obstacle
    dt = k*1.e-6*U/R
    os.environ.update(S1_CONTINUE="1",S1_REGRID="1")
    s = Material(n,U)
    try:
        tank = Tank(s,n,float(pitch),float(outer),extension)
        sub = int(np.ceil(dt/(float(pitch)*.225))) if transfer=="split" else 1
        return drop(s,tank,dt,end,method,normal,contact,sub,case=="V2")
    finally:
        s.stop()

def transport(tank,h,y,speed,z,m,post,rec,method,normal,sub):
    wall,port = tank.wall,tank.port
    eta = h.dt/sub
    new,v = m,post
    imported = np.zeros(len(m))
    out_P = np.zeros(3)
    out_E = 0.
    flux = np.zeros(len(h.f))
    for j in range(sub):
        if sub==1:
            part = h
        else:
            part = tank.current(h.x+(j/sub)*(y-h.x),eta)
            tank.move(part,h.x+((j+1)/sub)*(y-h.x),speed)
            if j:
                _,rec = support(part,new,wall,normal)
        inlet = inlet_mass(part,port,-z-speed[2]*j*eta-part.x[:,2],-part.w[:,2])
        new,v,stats = geometric(part,new,v,port,rec,method,inlet)
        imported += inlet
        out_P += part.out_P
        out_E += part.out_E
        flux += part.flux
        if not j:
            d = stats
        else:
            for key,value in stats.items():
                if key in ("mixing","export","donor_loss","limited","mix_error","transport_P","volume"):
                    d[key] += value
                else:
                    d[key] = max(d[key],value)
        assert stats["mixing"]>=-5.e-10
    h.flux,h.out_P,h.out_E = flux,out_P,out_E
    return new,v,d,imported

def intersections(x,ref,f):
    # S3's reference-chord correction is used only in the fold diagnostic.
    faces = x[f]
    original = ref[f]
    det = np.linalg.det(faces)
    flipped = det*np.linalg.det(original)<0
    n = 0
    spread = 0.
    count = 1
    if flipped.any():
        direction = faces[flipped].mean(axis=1)
        direction /= np.linalg.norm(direction,axis=1)[:,None]
        assert np.all(det!=0)
        w = np.linalg.inv(faces.transpose(0,2,1))@direction.T
        radius = 1/np.linalg.norm(original.transpose(0,2,1)@w,axis=1)
        for i,mask in enumerate((w.min(axis=1)>=-1.e-11).T):
            radii = np.sort(radius[mask,i])
            if len(radii)>1 and radii[-1]-radii[0]>1.e-11:
                n += 1
                count = max(count,1+int(np.sum(np.diff(radii)>1.e-11)))
                spread = max(spread,radii[-1]-radii[0])
    return flipped,dict(multiple=n,hits=count,separation=spread)

def frame(i,tank,skin,faces,y,amount,prior,p,centre,time,dt):
    h = tank.current(y,dt)
    sub_wet,rec = support(h,amount,tank.wall,"ls")
    wet = np.zeros(len(faces),bool)
    sub_wet = sub_wet[tank.wall]
    wet[tank.parent[sub_wet]] = True
    reverse,r = intersections(skin,tank.ref,faces)
    if i==0:
        np.savez("mesh.npz",reference=tank.ref,faces=faces,subfaces=h.f[tank.wall],
                 parent=tank.parent,tet=h.t,wall_cell=h.left[tank.wall]//4)
    if rec is None:
        rec = (np.array([],int),np.empty((0,3)),np.empty((0,4)))
    ix,direction,level = rec
    np.savez(f"frame-{i:04d}.npz",time=time,centre=centre,skin=skin,wet=wet,
             sub_wet=sub_wet,film=prior,pressure=p[tank.wall],reversed=reverse,
             vertices=y,fraction=amount/h.v,mixed=ix,levels=level)
    r.update(wet_faces=int(wet.sum()),reverse_wet=int((reverse&wet).sum()),
             reverse_load=int(((p[tank.wall]>0)&reverse[tank.parent]).sum()),
             centre_x=centre[0],sheet=len(ix))
    return r

def drop(s,tank,dt,end,method,normal,contact,sub,save=False):
    wall,port = tank.wall,tank.port
    z = 1+.002/R
    velocity = np.array([np.cos(angle),0.,-np.sin(angle)])
    initial_speed = velocity.copy()
    predict = np.zeros_like(s.x)
    x = tank.geometry(s.x)
    m = tank.start.v*portion(-x[tank.start.t,2]-z)
    u = np.zeros((len(m),3))
    prior = np.zeros(wall.sum(),bool)
    previous = np.zeros(len(wall))
    horizontal = 0.
    if save:
        frame(0,tank,s.x,s.f,x,m,prior,previous,[0.,0.,z],0.,dt)
    initial = m.sum()
    history = []
    enter = exported = outE = losses = grav = wallwork = 0.
    total = np.zeros(3)
    outP = np.zeros(3)
    start = monotonic()
    with open("progress","w") as log,open("partial.csv","w") as out,open("iteration","w") as trace:
        for i in range(round(end/dt)):
            print("step",i+1,file=trace,flush=True)
            h = tank.current(x,dt)
            if not i:
                assert norm(tank.start.s-h.s)<1.e-11
            active,rec = support(h,m,wall,normal)
            if contact=="full":
                j = h.left[wall]//4
                active[wall] = m[j]>=(1-1.e-12)*h.v[j]
            free = velocity+dt*gravity
            grav += dt*s.mass*dot(gravity,(velocity+free)/2)
            op = Pressure(tank,h,m,u,active,previous)
            ax,speed,L,post,r = couple(s,op,free,predict,dt,trace)
            p = op.p
            previous = p
            del op
            y = tank.geometry(ax)
            try:
                ratio = tank.move(h,y,speed)
            except ValueError:
                np.savez_compressed("turn.npz",skin=ax,old=s.x,faces=s.f,
                    start=tank.ref,dt=dt,time=i*dt,volume=volume(y,h.t),baseline=tank.start.v,
                    cells=h.t,water=y,amount=m)
                raise
            if i==0 or i%100==99:
                check = UnitMesh(x,h.t,y+dt*speed,dt)
                assert max(norm(check.avg-h.avg),norm(check.sweep-h.sweep))<1.e-11
            new,v,d,inlet = transport(tank,h,y,speed,z,m,post,rec,method,normal,sub)
            v,last,f = attach(s,h,wall,port,new,v,p,speed,tank.trace,prior)
            enter += inlet.sum()
            exported += d["export"]
            outE += h.out_E
            outP += h.out_P
            losses += r["projection"]+f["film_loss"]+f["reflection"]+d["mixing"]
            jump = speed-free
            wallwork += r["wall"]+r["work_adjust"]+.5*s.mass*dot(jump,jump)+f["film_water_work"]
            reaction = L.sum(axis=0)+[f["film_x"],0.,f["film_z"]]
            total += reaction
            time = (i+1)*dt
            z += dt*speed[2]
            horizontal += dt*speed[0]
            P = new@v+outP+total
            kinetic = .5*new@dot(v,v)+outE
            shape = .5*(f["solidK"]+f["stored"]+f["solidLoss"]-f["constraintWork"])
            combined = .5*s.mass*(dot(last,last)-1.)-grav+shape+kinetic+losses
            body_error = norm((s.mass*(last-initial_speed-time*gravity)-total)[[0,2]])
            flipped = np.linalg.det(ax[s.f])*np.linalg.det(tank.ref[s.f])<0
            j = h.left[wall]//4
            row = dict(time=time,ms=time*R/U*1000,sub=sub,impulse=2*reaction[2],cumulative=2*total[2],
                       brake=-2*total[0],initial=2*initial,centre_z=z,clearance=z+ax[:,2].min(),
                       vx=U*last[0],vz=U*last[2],et=last[0]/initial_speed[0],en=-last[2]/initial_speed[2],
                       support=2*(p[wall]@np.linalg.norm(h.s.reshape(-1,3)[h.left[wall]],axis=1)+f["film_norm"]),
                       flipped=flipped.sum(),mass_error=2*abs(new.sum()+exported-initial-enter),
                       P=2*norm(P[[0,2]]),energy_balance=2*abs(kinetic+losses-wallwork),
                       body_error=2*body_error,combined=2*abs(combined),work=2*wallwork,water=2*kinetic,
                       loss=2*losses,min_volume_ratio=ratio,gcl=h.gcl,wet=active.sum(),
                       wall_fill=np.mean(m[j]/h.v[j]),loaded=(p[wall]>0).sum(),**r,**d,**f)
            if save:
                row.update(frame(i+1,tank,ax,s.f,y,new,prior,p,[horizontal,0.,z],time,dt))
            if not i:
                writer = csv.DictWriter(out,row.keys(),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(i+1,monotonic()-start,row["ms"],r["fsi"],row["loaded"],ratio,
                  row["combined"],row["energy_balance"],row["et"],row["en"],file=log,flush=True)
            if not save and (i%10==0 or i==round(end/dt)-1):
                np.savez_compressed(f"state-{i+1}.npz",skin=ax,centre_z=z,faces=s.f,
                    wet=prior,load=p[wall],fill=new[j]/h.new[j],time=time)
            assert np.isfinite(list(row.values())).all()
            assert max(row[a] for a in ("mass_error","P","energy_balance","over","kkt","film_ledger"))<1.e-7
            assert row["combined"]<=1.e-6 and row["body_error"]<=1.e-6 and f["film_residual"]<=1.e-10
            assert min(r["projection"],d["mixing"],f["film_loss"])>=-5.e-10
            history.append(row)
            predict = (ax-s.x)/dt
            velocity,s.x,m,u,x = last,ax,new,v,y
    return history
