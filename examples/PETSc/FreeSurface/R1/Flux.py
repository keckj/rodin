# Distributed under the Boost Software License, Version 1.0.
"""Compare the P1 pair flux to four-point quadrature on a skew tetrahedron."""
import numpy as np

x = np.array([[1.,-2.,.3],[2.,-3.,.1],[2.,3.,1.],[-.3,1.,2.]])
e = (x[1:]-x[0]).T
volume = np.linalg.det(e)/6
assert volume > 0
g = np.linalg.inv(e)
g = np.vstack((-g.sum(axis=0), g))
q = np.eye(4)/np.sqrt(5) + (1.-1./np.sqrt(5))/4
rng = np.random.default_rng(7)
for a in (np.ones((4,3)), rng.normal(size=(4,3)), np.eye(12).reshape(12,4,3)[7]):
    avg = a.mean(axis=0)
    old = volume/4 * g @ avg
    centroid = old[:,None]-old[None,:]
    b = volume/20 * g @ (a-avg).T
    exact = centroid + (b-b.T)
    z = volume/4 * g @ (q@a).T @ q
    quad = z-z.T
    assert np.max(abs(exact-quad)) < 1.e-14
    assert np.max(abs(exact.sum(axis=1)-centroid.sum(axis=1))) < 1.e-14
    assert np.max(abs(exact+exact.T)) == 0.
    print("centroid error", np.max(abs(centroid-quad)), "corrected", np.max(abs(exact-quad)))
