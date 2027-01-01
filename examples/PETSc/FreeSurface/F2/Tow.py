# Distributed under the Boost Software License, Version 1.0.
"""S4 vertical tow from tangency. Complete spherical surface, moving window."""
import csv
import numpy as np
from Fraction import UnitMesh,dot,norm,volume,support,kick,geometric,portion
from Vent import apply

def inlet_mass(h,port,z,w):
    # Positive sweep across the port draws quiescent exterior water. The
    # exterior free plane z=0 cuts a space-time face prism.
    j = h.f[port]
    start = z[j]
    end = start+h.dt*w[j]
    prism = np.column_stack([start,end])
    pattern = [[0,1,2,5],[0,1,4,5],[0,3,4,5]]
    c = portion(prism[:,pattern].reshape(-1,4)).reshape(-1,3).mean(axis=1)
    amount = c*np.maximum(0,h.sweep.ravel()[h.left[port]])
    return np.bincount(h.left[port]//4,weights=amount,minlength=len(h.v))

def wedge(pitch,outer,dr):
    nr = round(np.pi/pitch)
    factor = 4*round(np.pi/(2*pitch))
    a = np.pi/factor
    theta = np.linspace(0,np.pi,nr+1)
    radii = [1.]
    step = dr*pitch
    while radii[-1]<outer:
        radii.append(radii[-1]+step)
        step *= 1.16
    r,s = np.meshgrid(radii,theta,indexing="ij")
    width = s.shape[1]
    y = (r*np.sin(s)).ravel()
    y[abs(y)<1.e-13] = 0.
    points = np.column_stack([y*np.cos(a),y*np.sin(a),(r*np.cos(s)).ravel()])
    size = len(points)
    points = np.vstack([points,points*[1.,-1.,1.]])
    cell = np.arange(size).reshape(r.shape)[:-1,:-1].ravel()
    tri = np.vstack([cell[:,None]+idx for idx in ([0,1,width+1],[0,width,width+1])])
    prism = np.column_stack([tri,np.where(y[tri]==0,tri,tri+size)])
    t = np.vstack([prism[:,cols] for cols in ([0,1,2,5],[0,1,4,5],[0,3,4,5])])
    t = t[(np.diff(np.sort(t),axis=1)>0).all(axis=1)]
    neg = volume(points,t)<0
    t[neg] = t[neg][:,[0,1,3,2]]
    ids,cells = np.unique(t,return_inverse=True)
    return points[ids],cells.reshape(-1,4),factor,ids%size//width,radii[-1],theta[ids%width]

def simulate(case,method,n,k,gap,end,outer="5",dr="2",normal="ls",contact="touch"):
    dt = 1/k
    x,t,factor,layer,radius,angle = wedge(n/1000,float(outer),float(dr))
    h = UnitMesh(x,t,dt=dt)
    wall = h.bound & (layer[h.f]==0).all(axis=1)
    port = h.bound & (layer[h.f]==layer.max()).all(axis=1)
    h.w[:,2] = 1.
    h.sweep = h.dt*h.avg[:,:,2]
    h.gcl = norm(h.sweep.sum(axis=1))
    assert h.gcl<1.e-12 and norm(h.face[h.bound & ~wall & ~port,2])<1.e-12
    theta = np.rad2deg(angle[h.f[wall]].mean(axis=1))
    j = h.left[wall]//4
    m = h.v*portion(x[t,2]-1)
    u = np.zeros((len(t),3))
    prior = np.zeros(wall.sum(),bool)
    history = []
    initial = m.sum()
    total = enter = exported = outp = oute = loss = 0.
    print("cells",len(t),"sectors",factor,"outer",radius,flush=True)
    with open("progress","w") as log,open("partial.csv","w") as out:
        for i in range(round(end*k)):
            active,rec = support(h,m,wall,normal)
            if contact=="full":
                active[wall] = m[j]>=(1-1.e-12)*h.v[j]
            post,p,r = kick(h,m,u,wall,port,active)
            r.pop("rate")
            inlet = inlet_mass(h,port,x[:,2]-1+i*dt,h.w[:,2])
            new,v,s = geometric(h,m,post,port,rec,method,inlet)
            v,prior,f,stats = apply(h,new,v,wall,port,p,m,prior)
            force = -factor*(p[wall]*h.face[wall,2]+f[:,2])
            total += force.sum()
            enter += inlet.sum()
            exported += s["export"]
            outp += h.out_P[2]
            oute += h.out_E
            loss += r["projection"]+stats["reflection"]+stats["film_loss"]+s["mixing"]
            row = dict(time=(i+1)*dt,impulse=force.sum(),cumulative=total,initial=initial*factor,
                       mass_error=abs(new.sum()+exported-initial-enter)*factor,
                       P=(new@v[:,2]+outp)*factor-total,energy_balance=(.5*new@dot(v,v)+oute+loss)*factor-total,
                       sectors=factor,radius=radius,film_impulse=-factor*f[:,2].sum(),
                       rear=force[theta>90].sum(),forward=force[theta<=45].sum(),
                       edge=theta[p[wall]>0].max(initial=0),backfill=(new[j]/h.v[j])[theta>150].max(),
                       wake=(new/h.v)[(x[t,2].mean(axis=1)<-1.1)&(x[t,0].mean(axis=1)<.25)].max(initial=0),
                       wet=active.sum(),loaded=(p[wall]>0).sum(),**r,**s,**stats)
            if not i:
                writer = csv.DictWriter(out,row.keys(),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            history.append(row)
            m,u = new,v
            print(i+1,total,force.sum()*2/(np.pi*dt),r["kkt"],s["over"],file=log,flush=True)
    return history
