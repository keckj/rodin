# Distributed under the Boost Software License, Version 1.0.
"""Freely falling Z4 cap. Positive z points down. Units R, U and rho."""
import csv
import numpy as np
from Fraction import UnitMesh,dot,norm,volume,support,kick,geometric,portion
from Cap import remap
from Vent import apply

radius = .02964
rim = .022225/radius
body = .537/(1000*radius**3)

def extend(a,end,h):
    tail = []
    while a+1.6*h<end:
        a += h
        tail.append(a)
        h *= 1.25
    return np.r_[tail,end]

def profile(n,depth):
    m = round(rim*n)
    r = np.r_[np.linspace(0,rim,m+1),extend(rim,depth,1/n)]
    z = np.r_[-extend(.5,1.5,1/n)[::-1],np.arange(-n//2,3*n+1)/n,extend(3.,depth,1/n)]
    return m,r,z

def section(n,grid,d,trigger):
    m,r,z = grid
    a = np.pi/(4*n)
    top = d-1+np.sqrt(1-np.minimum(r,rim)**2)
    height = np.column_stack([top,np.broadcast_to(z,(len(r),len(z)))])
    width = height.shape[1]
    x = np.broadcast_to(r[:,None],height.shape).ravel()
    points = np.column_stack([x*np.cos(a),x*np.sin(a),height.ravel()])
    count = len(points)
    points = np.vstack([points,points*[1.,-1.,1.]])
    indices = np.arange(1,width)
    cols = []
    for i,b in enumerate(top):
        if i<=m:
            ids = np.r_[0,indices[z>b+trigger/n]]
            if i==m:
                ids = np.r_[indices[z<b-trigger/n],ids]
        else:
            ids = indices
        cols.append(ids+i*width)
    meridian = []
    zz = points[:,2]
    for i,(l,s) in enumerate(zip(cols,cols[1:])):
        if i==m-1:
            s = s[np.flatnonzero(s==m*width)[0]:]
        j = k = 0
        while j+1<len(l) or k+1<len(s):
            if k+1==len(s) or (j+1<len(l) and zz[l[j+1]]<=zz[s[k+1]]):
                meridian.append((l[j],s[k],l[j+1]))
                j += 1
            else:
                meridian.append((l[j],s[k],s[k+1]))
                k += 1
    tri = np.sort(meridian,axis=1)
    other = np.where(tri<width,tri,tri+count)
    prism = np.column_stack([tri,other])
    t = np.vstack([prism[:,cols] for cols in ([0,1,2,5],[0,1,4,5],[0,3,4,5])])
    t = t[(np.diff(np.sort(t),axis=1)>0).all(axis=1)]
    neg = volume(points,t)<0
    t[neg] = t[neg][:,[0,1,3,2]]
    ids,cells = np.unique(t,return_inverse=True)
    band = ((t%count)//width).min(axis=1)
    key = np.ascontiguousarray(np.sort(t,axis=1)).view("V32").ravel()
    return points[ids],cells.reshape(-1,4),ids,band,key,width,count

def simulate(case,method,n,k,gap,end,U,depth="6",normal="ls",side="dry",cut="0.5",
             water="gravity",contact="touch",film="vent"):
    g = 9.81*radius/float(U)**2
    gw = g if water=="gravity" else 0.
    grid = profile(n,float(depth))
    factor = 4*n
    mass = body/factor
    speed = 1.
    d = total = exported = outp = oute = tank = weight = work = losses = grav = 0.
    history = []
    with open("progress","w") as log,open("partial.csv","w") as out:
        for i in range(int(np.ceil(end*k*n-1.e-10))):
            start = i/(k*n)
            dt = min(end-start,1/(k*n))
            time = start+dt
            free = speed+dt*g
            cur = section(n,grid,d,float(cut))
            x,t,ids,band,key,width,count = cur
            y = x.copy()
            moving = ids%width==0
            y[moving,2] += dt*free
            h = UnitMesh(x,t,y,dt)
            column = (ids[h.f]%count)//width
            skin = h.bound & moving[h.f].all(axis=1)
            back = h.bound & (column==grid[0]).all(axis=1)
            roof = h.bound & (ids[h.f]%width==1).all(axis=1)
            basin = h.bound & ((column==len(grid[1])-1).all(axis=1) |
                               (ids[h.f]%width==width-1).all(axis=1))
            port = roof | (back & (side=="dry"))
            fixed = basin | (back & (side=="slip"))
            wall = fixed | skin
            assert norm(h.face[h.bound & ~wall & ~port,2])<1.e-12
            assert skin.sum()==2*grid[0]-1 and back.any()
            if i==0:
                m = h.v*portion(x[t,2])
                initial = m.sum()
                u = np.zeros((len(t),3))
                z = dict(merged=0,merge_loss=0.,merge_error=0.,merge_mass=0.,merge_momentum=0.)
                moment = m@x[t,2].mean(axis=1)
                print("cells",len(t),"initial",initial*factor,"wall",skin.sum(),flush=True)
            else:
                m,u,z = remap(old,h,m,u,prev,cur)
            weight += gw*dt*m.sum()
            grav += gw*dt*(m@u[:,2]+.5*gw*dt*m.sum())
            u[:,2] += gw*dt
            active,rec = support(h,m,wall,normal)
            if contact=="full":
                active[skin] = m[h.left[skin]//4]>=(1-1.e-12)*h.v[h.left[skin]//4]
            post,p,r = kick(h,m,u,wall,port,active,(skin,mass))
            r.pop("rate")
            pressure = -p[skin]@h.face[skin,2]
            tank -= p[fixed]@h.face[fixed,2]
            bulk = free-pressure/mass
            # Rebuild the geometric sweeps for the accepted bulk translation.
            # Only z changes. Area is affine, vertical projected area constant.
            h.avg = h.s+(h.avg-h.s)*(bulk/free)
            h.face = h.avg.reshape(-1,3)[h.left]
            h.w[moving,2] = bulk
            h.sweep *= bulk/free
            y[moving,2] = x[moving,2]+dt*bulk
            h.new = volume(y,t)
            r["gcl"] = norm(h.new-h.v-h.sweep.sum(axis=1))
            assert h.new.min()>0 and r["gcl"]<1.e-11
            new,v,s = geometric(h,m,post,port,rec,method)
            code = key[h.left[skin]//4]
            prior = np.isin(code,attached) if i else np.zeros(len(code),bool)
            v,wet,f,stats = apply(h,new,v,skin,port|fixed,p if film=="vent" else p*0,m,prior,mass=mass)
            attached = code[wet]
            film_impulse = -f[:,2].sum()
            speed = bulk-film_impulse/mass
            d += bulk*dt
            reaction = pressure+film_impulse
            total += reaction
            exported += s["export"]
            outp += h.out_P[2]
            oute += h.out_E
            losses += (r["projection"]+s["mixing"]+z["merge_loss"]+
                       stats["reflection"]+stats["film_loss"])
            work += .5*mass*(free**2-speed**2)
            pe = gw*(new@y[t,2].mean(axis=1)-moment)
            kinetic = .5*new@dot(v,v)+oute
            j = h.left[skin]//4
            row = dict(time=time,impulse=reaction*factor,cumulative=total*factor,
                       depth=d,speed=speed,pressure=pressure*factor,film_impulse=film_impulse*factor,
                       initial=initial*factor,mass_error=abs(new.sum()+exported-initial)*factor,
                       P=(new@v[:,2]+outp-total-weight-tank)*factor,
                       E=(kinetic-grav-work)*factor,energy_balance=(kinetic-grav-work+losses)*factor,
                       potential=(kinetic-pe-work)*factor,body_error=(mass*(1+time*g-speed)-total)*factor,
                       water_work=work*factor,gravity_work=grav*factor,energy=kinetic*factor,
                       exported=exported*factor,outP=outp*factor,outE=oute*factor,rank=mass,
                       weight=weight*factor,tank=tank*factor,losses=losses*factor,
                       wall_min=float(np.min(m[j]/h.v[j])),wet=active[skin].sum(),loaded=(p[skin]>0).sum(),
                       wall_fill=np.average(m[j]/h.v[j],weights=-h.face[skin,2]),
                       wall_area=-h.face[skin,2][p[skin]>0].sum()*factor,
                       **z,**r,**s,**stats)
            if not i:
                writer = csv.DictWriter(out,row.keys(),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            history.append(row)
            old,prev = h,cur
            m,u = new,v
            print(i+1,time,total*factor,row["E"],row["P"],row["energy_balance"],r["kkt"],file=log,flush=True)
    return history
