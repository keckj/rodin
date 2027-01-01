# Distributed under the Boost Software License, Version 1.0.
"""Manufactured nonradial motions of the material half-ball skins."""
import numpy as np
from Fraction import UnitMesh,grid,volume,norm,dot,support,kick,geometric
from Vent import apply
from Water import root

def ball(n):
    with open(root/f"ball{n}h.mesh") as f:
        for i in range(3):
            next(f)
        x = np.loadtxt(f,max_rows=int(next(f)))[:,:3]
        assert next(f).strip()=="Tetrahedra"
        t = np.loadtxt(f,max_rows=int(next(f)))[:,:4].astype(int)-1
    tri = t[:,[[0,1,2],[0,2,3],[0,1,3],[1,2,3]]].reshape(-1,3)
    faces,c = np.unique(np.sort(tri,axis=1),axis=0,return_counts=True)
    faces = faces[(c==1)&~(x[faces,1]==0).all(axis=1)]
    assert len(faces)==12*n*n
    return x,t,faces

def shell(x,f,layers,outer):
    size = len(x)
    points = np.vstack([r*x for r in np.linspace(1.,outer,layers+1)])
    prism = np.column_stack([f,f+size])
    cells = np.vstack([prism[:,cols]+j*size for j in range(layers)
                       for cols in ([0,1,2,5],[0,1,4,5],[0,3,4,5])])
    neg = volume(points,cells)<0
    cells[neg] = cells[neg][:,[0,1,3,2]]
    return points,cells

def probe(solid,faces,reverse):
    longest = 1
    for direction in solid[faces[reverse]].mean(axis=1):
        a,b,c = solid[faces].transpose(1,0,2)
        mat = np.stack([b-a,c-a,np.broadcast_to(-direction,a.shape)],axis=2)
        ok = abs(np.linalg.det(mat))>1.e-13
        u,w,r = np.linalg.solve(mat[ok],-a[ok,:,None])[:,:,0].T
        hits = np.sort(r[(u>=-1.e-10)&(w>=-1.e-10)&(u+w<=1+1.e-10)&(r>0)])
        longest = max(longest,1+int((np.diff(hits)>1.e-10).sum()))
    assert longest>=3
    return longest

def simulate(case,method,n,k,gap,end,layers="2",contact="touch"):
    dt = 1/k
    if case=="fold":
        solid,cells,faces = ball(n)
        ids,f = np.unique(faces,return_inverse=True)
        x,t = shell(solid[ids],f.reshape(-1,3),int(layers),1.2)
        weight = volume(solid,cells)
        shift = np.average((np.maximum(solid[:,2],0)**3)[cells].mean(axis=1),weights=weight)
        def shear(points,a):
            y = points.copy()
            z = points[:,2]
            y[:,0] += a*(np.clip(z,0,1)**3+3*np.maximum(0,z-1)-shift)
            return y
        peak = shear(solid,1.7)
        jac = (volume(peak,cells)/weight).min()
        reverse = np.linalg.det(peak[faces])*np.linalg.det(solid[faces])<0
        hits = probe(peak,faces,reverse)
        print("reversed",reverse.sum(),"hits",hits,"J",jac,flush=True)
        assert jac>0
        def at(time):
            return shear(x,1.7*(1-abs(2*time-1)))
        shape = dict(minJ=jac,reversed=reverse.sum(),hits=hits)
    else:
        from Checks import crease,shear,ray_check
        x,t = crease(n)
        def at(time):
            return shear(x,4*(1-abs(2*time-1)))
        shape = dict(ray_error=ray_check(UnitMesh(at(.5),t)))
    initial = volume(x,t)
    m = initial.copy()
    u = np.zeros((len(t),3))
    total = exported = 0.
    history = []
    with open("progress","w") as log:
        for i in range(k):
            h = UnitMesh(at(i*dt),t,at((i+1)*dt),dt)
            if not i:
                mirror = (x[h.f,1]==0).all(axis=1)
                if case=="fold":
                    port = (h.f>=len(x)-len(ids)).all(axis=1)
                    skin = (h.f<len(ids)).all(axis=1)
                    assert skin.sum()==len(faces)
                else:
                    port = (x[h.f,2]==2).all(axis=1)
                    c = h.center
                    skin = h.bound & ~mirror & (abs(c[:,0])<=1) & (c[:,1]<=1) & (abs(c[:,2])<=1)
                wall = h.bound & ~mirror & ~port
                assert (wall[skin]).all()
                prior = np.zeros(skin.sum(),bool)
            active,rec = support(h,m,wall,"ls")
            if contact=="full":
                j = h.left[wall]//4
                active[wall] = m[j]>=(1-1.e-12)*h.v[j]
            post,p,r = kick(h,m,u,wall,port,active)
            r.pop("rate")
            new,v,s = geometric(h,m,post,port,rec,method)
            v,prior,film,stats = apply(h,new,v,skin,port|(wall&~skin),p,m,prior)
            force = p[skin]@h.face[skin]+film.sum(axis=0)
            total += force[0]
            exported += s["export"]
            row = dict(time=(i+1)*dt,impulse=force[0],cumulative=total,initial=initial.sum(),
                       mass_error=abs(new.sum()+exported-initial.sum()),min_volume_ratio=(h.new/initial).min(),
                       wet=active.sum(),loaded=(p[skin]>0).sum(),**shape,**r,**s,**stats)
            history.append(row)
            m,u = new,v
            print(i+1,total,prior.sum(),s["over"],r["kkt"],file=log,flush=True)
    return history
