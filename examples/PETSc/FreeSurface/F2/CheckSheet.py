# Distributed under the Boost Software License, Version 1.0.
"""Verify the stored sheet and recover the intersections from material triangles."""
import os
import sys
import csv
from pathlib import Path
import numpy as np
from Report import read,write
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"F1"))
os.environ.setdefault("Q1",str(Path.cwd()))
from Fraction import portion
from Water import volume

def ray_hits(x,ref,f,face):
    tri = x[f]
    ray = tri[face].mean(axis=0)
    ray /= np.linalg.norm(ray)
    # Intersect the actual planes first, then correct the reference chord.
    a,b,c = tri.transpose(1,0,2)
    normals = np.cross(b-a,c-a)
    projection = normals@ray
    loc = np.flatnonzero(abs(projection)>1.e-15)
    dist = np.sum(a[loc]*normals[loc],axis=1)/projection[loc]
    pos = dist[:,None]*ray
    v = normals[loc]/np.sum(normals[loc]**2,axis=1)[:,None]
    u = np.sum(np.cross(pos-a[loc],c[loc]-a[loc])*v,axis=1)
    w = np.sum(np.cross(b[loc]-a[loc],pos-a[loc])*v,axis=1)
    weight = np.stack([1-u-w,u,w],axis=1)
    ok = (dist>0)&(np.min(weight,axis=1)>=-1.e-11*dist)
    ref_point = np.einsum("ni,nij->nj",weight[ok],ref[f[loc[ok]]])
    r = dist[ok]/np.linalg.norm(ref_point,axis=1)
    return sorted(zip(r,loc[ok],dist[ok]))

def audit(p,history,limit=None,probes=None):
    a = history
    mesh = np.load(p/"mesh.npz")
    ref,f,tet,parent,cell,sub = [mesh[k] for k in ("reference","faces","tet","parent","wall_cell","subfaces")]
    assert len(parent)==len(cell)==len(sub) and np.all(np.bincount(parent)>0)
    initial = np.linalg.det(ref[f])
    row = dict(run=str(p),faces=len(f),wall=len(cell),cells=len(tet))
    hits = []
    count = len(a["ms"]) if limit is None else min(limit,len(a["ms"]))
    highest = 0.
    minimum = np.inf
    onset = None
    for i in range(count+1):
        with np.load(p/f"frame-{i:04d}.npz") as snap:
            x,y,centre = snap["skin"],snap["vertices"],snap["centre"]
            ix,c,levels = snap["mixed"],snap["fraction"],snap["levels"]
            wet,part,pressure,film = snap["wet"],snap["sub_wet"],snap["pressure"],snap["film"]
            assert np.isfinite(x).all() and np.isfinite(y).all() and len(c)==len(tet)
            assert c.min()>=-1.e-7 and c.max()<=1+1.e-7 and min(pressure)>=0
            assert np.all(~film|(pressure>0))
            assert np.array_equal(ix,np.flatnonzero((c>1.e-12)&(c<1-1.e-12)))
            error = np.max(abs(portion(levels)-c[ix]),initial=0.)
            assert error<1.e-10
            highest = max(error,highest)
            # Recover geometric touch from the three local levels on a wall face.
            proposed = c[cell]>=1-1.e-12
            parts = np.flatnonzero((c[cell]>1.e-12)&~proposed)
            near = tet[cell[parts]]
            mask = (near[:,:,None]==sub[parts,None,:]).any(axis=2)
            assert np.all(mask.sum(axis=1)==3)
            proposed[parts] = (levels[np.searchsorted(ix,cell[parts])][mask].reshape(-1,3)>0).any(axis=1)
            assert np.array_equal(part,proposed)
            assert np.array_equal(wet,np.bincount(parent[part],minlength=len(f))>0)
            cone = np.linalg.det(x[f])/initial
            reverse = cone<0
            assert np.array_equal(reverse,snap["reversed"])
            if probes is not None:
                # Material labels selected from the first two h=1/16 comparisons.
                for idx in ([72,421] if len(f)==432 else [185]):
                    select = parent==idx
                    location = x[f[idx]].mean(axis=0)
                    probes.append(dict(run=str(p),step=i,ms=0. if not i else a["ms"][i-1],
                                face=idx,cone_ratio=cone[idx],x_R=location[0],y_R=location[1],
                                z_R=location[2],height_mm=26.2*(centre[2]+location[2]),
                                wet=wet[idx],touching=part[select].sum(),peak_fill=c[cell[select]].max(),
                                peak_pressure=pressure[select].max(),film=film[select].sum()))
            vol = volume(y,tet)
            assert min(vol)>0
            if i==0:
                v0 = vol
                assert np.allclose(x,ref,rtol=0,atol=1.e-13)
                assert abs(2*c@vol-a["initial"][0])<1.e-9
                continue
            j = i-1
            assert abs(float(snap["time"])-a["time"][j])<1.e-10
            assert max(abs(centre-[a["centre_x"][j],0,a["centre_z"][j]]))<1.e-10
            assert wet.sum()==a["wet_faces"][j] and len(ix)==a["sheet"][j]
            assert reverse.sum()==a["flipped"][j] and (pressure>0).sum()==a["loaded"][j]
            ratio = np.min(vol/v0)
            minimum = min(minimum,ratio)
            assert abs(ratio-a["min_volume_ratio"][j])<1.e-10
            nrays = 0
            widest = 0.
            for face in np.flatnonzero(reverse):
                cuts = ray_hits(x,ref,f,face)
                if len(cuts)<2 or cuts[-1][0]-cuts[0][0]<=1.e-11:
                    continue
                nrays += 1
                widest = max(widest,cuts[-1][0]-cuts[0][0])
                if onset is None:
                    onset = i
                if onset!=i:continue
                for no,(corrected,idx,raw) in enumerate(cuts,1):
                    pt = x[f[idx]].mean(axis=0)
                    sites = parent==idx
                    fill = c[cell[sites]]
                    hits.append(dict(run=str(p),step=i,ms=a["ms"][j],probe=face,hit=no,face=idx,
                          radius_R=raw,corrected_R=corrected,wet=int(wet[idx]),reversed=int(reverse[idx]),
                          loaded=int(np.any(pressure[sites]>0)),film=int(np.any(film[sites])),
                          subdivisions=sites.sum(),touching=part[sites].sum(),peak_fill=fill.max(),
                          mean_fill=fill.mean(),peak_pressure=max(pressure[sites]),
                          x_R=pt[0],y_R=pt[1],z_R=pt[2],height_mm=26.2*(centre[2]+pt[2])))
            assert nrays==a["multiple"][j] and abs(widest-a["separation"][j])<1.e-7,(p,i,nrays,widest)
    row.update(frames=count+1,fold_step=onset,max_fraction_error=highest,min_ratio=minimum)
    return row,hits

if __name__=="__main__":
    stats,rays,probes = [],[],[]
    for r in csv.DictReader(open("report/f2-V2.csv")):
        if not r.get("steps"):continue
        p = Path(r["run"])
        a = read(p/("history.csv" if (p/"history.csv").exists() else "partial.csv"))
        info,details = audit(p,a,probes=probes)
        print(info,flush=True)
        stats.append(info)
        rays.extend(details)
    write("sheet",stats)
    write("probes",probes)
    if rays:write("rays",rays)
