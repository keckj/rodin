# Distributed under the Boost Software License, Version 1.0.
"""S3 post-transport slip projection for prescribed solid motion."""
import numpy as np
from Water import norm,dot

def apply(h,m,u,wall,port,p,old,prior,up=-1,mass=None):
    mirror = h.bound & ~wall & ~port
    facets = np.flatnonzero(wall)
    owners = h.left[facets]//4
    assert len(set(owners))==len(owners)
    # Transported mass with full coverage or an attached film. Detect
    # lateral spread through a common face of two wall elements.
    spread = np.zeros(len(m),bool)
    attached = np.zeros(len(m),bool)
    attached[owners] = prior
    a,b = h.left//4,h.right//4
    if hasattr(h,"flux"):
        donor = np.where(h.flux>0,a,b)
        target = np.where(h.flux>0,b,a)
        spread[target[(~h.bound)&(h.flux!=0)&attached[donor]]] = True
    c = m[owners]/h.new[owners]
    area = np.linalg.norm(h.face[wall],axis=1)
    n = h.face[wall]/area[:,None]
    wet = ((c>=1-1.e-7)|((prior|spread[owners])&(c>1.e-7))) & (up*n[:,2]>=0) & (p[wall]>0)
    # Project transported velocity and contact normal on reflection planes.
    before = u.copy()
    normal = np.zeros_like(u)
    normal[owners] = n
    # Intersect the two reflection planes at the axis in a single
    # orthogonal projection. Applying them consecutively is not a projector.
    which = h.left[mirror]//4
    cells,count = np.unique(which,return_counts=True)
    first = np.flatnonzero(mirror)[np.unique(which,return_index=True)[1]]
    dirs = h.face[first]
    dirs = dirs/np.linalg.norm(dirs,axis=1)[:,None]
    one = count==1
    for field in (u,normal):
        field[cells[one]] -= dirs[one]*dot(field[cells[one]],dirs[one])[:,None]
        if (~one).any():
            assert norm(h.face[mirror,2])<1.e-12
            field[cells[~one],:2] = 0.
    reflect = .5*m@dot(u-before,u-before)
    w = h.w[h.f[wall]].mean(axis=1)
    rel = dot(u[owners]-w,n)
    size = dot(normal[owners],normal[owners])
    scale = np.divide(m[owners],size,out=np.zeros(len(n)),where=size>1.e-14)
    while True:
        delta = 0.
        if mass is not None:
            nz = n[wet,2]
            delta = (scale[wet]*rel[wet])@nz/(mass+scale[wet]@(nz*nz))
        value = scale*(rel-n[:,2]*delta)
        release = wet & (value < -p[wall]*area)
        if not release.any():
            break
        wet[release] = False
    value[~wet] = 0.
    load = value[:,None]*n
    jump = -normal[owners]*np.divide(value,m[owners],out=np.zeros_like(value),where=m[owners]>0)[:,None]
    u[owners] += jump
    work = -np.sum(load*w)
    loss = .5*m[owners]@dot(jump,jump)
    if mass is not None:
        w[:,2] += delta
        work -= .5*mass*delta**2
        loss += .5*mass*delta**2
    energy = .5*m@(dot(u,u)-dot(before,before))
    balance = m@(u-before)+load.sum(axis=0)
    # Only vertical momentum is independent of the sector side reactions.
    stats = dict(film=wet.sum(),film_work=work,film_loss=loss,reflection=reflect,
                 film_ledger=abs(work-energy-loss-reflect),film_momentum=abs(balance[2]),
                 net_min=(value+p[wall]*area).min(),film_residual=norm(dot(u[owners]-w,n)[wet]))
    return u,wet,load,stats
