# Distributed under the Boost Software License, Version 1.0.
"""Static vertical cuts of saved half-domain V2 meshes through an overhang."""
from pathlib import Path
import numpy as np
from itertools import combinations

def crossing(pts):
    # Last coordinate is signed distance to the section.
    cuts = []
    for i,j in combinations(range(len(pts)),2):
        a,b = pts[i],pts[j]
        if (a[-1]<0)!=(b[-1]<0):
            cuts.append((b[-1]*a[:-1]-a[-1]*b[:-1])/(b[-1]-a[-1]))
    return np.array(cuts)

def portion(polygon):
    if len(polygon)<3:return []
    x = polygon[:,:2]
    u,v = (x-x.mean(axis=0)).T
    shape = polygon[np.argsort(np.arctan2(v,u))]
    # Clip the convex section at the local reconstructed liquid plane.
    points = []
    for i,b in enumerate(shape):
        a = shape[i-1]
        if (a[2]<0)!=(b[2]<0):
            points.append((b[2]*a[:2]-a[2]*b[:2])/(b[2]-a[2]))
        if b[2]>=0:
            points.append(b[:2])
    return points

def scene(folder,step):
    with np.load(Path(folder)/"mesh.npz") as mesh:
        f,ref,t = mesh["faces"],mesh["reference"],mesh["tet"]
    with np.load(Path(folder)/f"frame-{step:04d}.npz") as snap:
        x,y,c = snap["skin"],snap["vertices"],snap["fraction"]
        centre = snap["centre"]
        ix,levels = snap["mixed"],snap["levels"]
        when = float(snap["time"])*26.2/21.32
    ratio = np.linalg.det(x[f])/np.linalg.det(ref[f])
    index = np.argmin(ratio)
    assert ratio[index]<0
    d = x[f[index]].mean(axis=0)
    d /= np.linalg.norm(d)
    a = np.arctan2(d[1],d[0])
    axis = np.array([np.cos(a),np.sin(a),0.])
    normal = np.array([-np.sin(a),np.cos(a),0.])
    wet,skin,radii = [],[],[]
    for sign in [1,-1]:
        shift = np.array([1.,sign,1.])
        z = np.column_stack([y@(axis*shift),y[:,2],y@(normal*shift)])
        dist = z[t,2]
        js = np.flatnonzero((dist.min(axis=1)<0)&(dist.max(axis=1)>=0)&(c>1.e-12))
        for j in js:
            val = np.ones(4) if c[j]>=1-1.e-12 else levels[np.searchsorted(ix,j)]
            poly = portion(crossing(np.column_stack([z[t[j],:2],val,z[t[j],2]])))
            if len(poly)>2:
                wet.append(np.array(poly))
        z = np.column_stack([x@(axis*shift),x[:,2],x@(normal*shift)])
        for j,tri in enumerate(z[f]):
            segment = crossing(tri)
            if len(segment)!=2:continue
            skin.append((segment,ratio[j]<0))
            along = np.array([np.linalg.norm(d[:2]),d[2]])
            pp = crossing(np.column_stack([segment,segment@np.array([-along[1],along[0]])]))
            if len(pp) and pp[0]@along>0:
                radii.append(pp[0])
    return wet,skin,np.array(sorted(radii,key=np.linalg.norm)),centre[2],np.rad2deg(a),when

def draw(parts,label,folder,step,left,top,panel):
    wet,skin,radii,cz,azimuth,ms = scene(folder,step)
    n = Path(folder).name.split("-")[2]
    assert len(radii)>=3
    label(left,top-52,f"{panel}   V2   /   N{n} at {ms:.3f} ms",18,"#142f42",weight=700)
    label(left,top-24,f"Vertical section at {azimuth:.1f}° from the direction of travel",14,"#4a6171")
    width,height,scale = 456,244,99
    def point(p):
        return f"{left+width/2+p[0]*scale:.2f},{top+height/2-p[1]*scale:.2f}"
    parts.append(f'<clipPath id="frame{panel}"><rect x="{left}" y="{top}" width="{width}" height="{height}"/></clipPath>')
    parts.append(f'<g clip-path="url(#frame{panel})">')
    parts.append(f'<rect x="{left}" y="{top}" width="{width}" height="{height}" fill="#f3f6f7"/>')
    paths = []
    for shape in wet:
        if np.all(shape[:,1]<-1.3) or np.all(shape[:,1]>1.3) or np.all(abs(shape[:,0])>2.4):continue
        paths.append("M"+" L".join(map(point,shape))+" Z")
    parts.append('<path d="'+" ".join(paths)+'" stroke="#90cbd9" stroke-width=".27" fill="#90cbd9"/>')
    parts.append(f'<path d="M{point([-3,-cz])} L{point([3,-cz])}" stroke="#587583" stroke-width="1" stroke-dasharray="4 4"/>')
    for s,rev in sorted(skin,key=lambda v:v[1]):
        col = "#b54927" if rev else "#142f42"
        parts.append(f'<path d="M{point(s[0])} L{point(s[1])}" stroke="{col}" stroke-width="{4 if rev else 2}" stroke-linecap="round"/>')
    parts.append(f'<path d="M{point([0,0])} L{point(3*radii[-1])}" stroke="#6751a6" stroke-width="1.5" stroke-dasharray="3 2"/>')
    for p in radii:
        parts.append(f'<circle cx="{point(p).split(",")[0]}" cy="{point(p).split(",")[1]}" r="2.4" fill="white" stroke="#6751a6" stroke-width="1.5"/>')
    parts.append(f'<circle cx="{left+width/2}" cy="{top+height/2}" r="3" fill="#142f42"/>')
    parts.append("</g>")
    label(left,top+height+23,f"{len(radii)} skin crossings   ·   dot at the centre   ·   horizontal bar = R",13,"#4a6171")
    parts.append(f'<path d="M{left+width-scale} {top+height+18} h{scale}" stroke="#142f42" stroke-width="3"/>')
