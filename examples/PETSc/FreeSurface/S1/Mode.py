# Distributed under the Boost Software License, Version 1.0.
"""Fit the dry free frequency and solve a single-mode flooded vibration."""
import csv
import math
from pathlib import Path
import sys
import numpy as np

folder = Path("runs")/sys.argv[1]
alpha = float((folder/"added0.05/log").read_text().splitlines()[-1].split(",")[2])
# Ball.cpp normalizes by maximum speed, so recover the polar surface velocity.
k = 2.665622189235568
j1 = math.sin(k)/k**2-math.cos(k)/k
j2 = 3*j1/k-math.sin(k)/k
A = (2*k*j1-(16-k*k)*j2)/2
for tag in ["p1","q2"]:
    a = np.genfromtxt(folder/tag/"history.csv",delimiter=",",names=True)
    t = a["time"]
    def residual(f):
        y = np.sin(2*np.pi*t*f)
        return np.linalg.norm(a["mode"]-y*np.dot(a["mode"],y)/np.dot(y,y))
    f = min(np.arange(35,100,.1),key=residual)
    for step in [.001,.00001]:
        f = min(f+step*np.arange(-101,102),key=residual)
    mesh = Path("ball4h.mesh" if tag=="p1" else "a4.mesh")
    n = int(mesh.read_text().split("Vertices")[1].split()[0])
    x = np.loadtxt(mesh,skiprows=4,max_rows=n)[:,:3]
    r = np.linalg.norm(x,axis=1)
    e = x[r>0]/r[r>0,None]
    r = r[r>0]
    z = k*r
    b = np.sin(z)/z**2-np.cos(z)/z
    c = 3*b/z-np.sin(z)/z
    u = e[:,2]
    w = ((2*A*r+6*c/r)*(3*u*u-1)*.5)**2+((A*r+(z*b-2*c)/r)*3*u)**2*(1-u*u)
    pole = abs(2*A+6*j2)/np.sqrt(w.max())
    solid = 4*a["kinetic"][0]/(.001*pole)**2
    scale = 1000*.0262**3*4*np.pi/5
    omega = 2*np.pi*f
    # Free vibration in the dry Ritz coordinate with additional kinetic energy.
    wet = f/math.sqrt(1+alpha*scale/solid)
    ref = f/math.sqrt(1+scale/(3*solid))
    print(tag,"dry_Hz",f,"relative_L2",residual(f)/np.linalg.norm(a["mode"]),
          "modal_kg",solid,"polar_factor",pole,"wet_Hz",wet,"analytical_inertia_Hz",ref)
    assert abs(f/58.66785-1)<(.10 if tag=="p1" else .01)
