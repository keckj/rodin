# Distributed under the Boost Software License, Version 1.0.
# (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
"""Generate a Q2 half-ball and a matching tetrahedral visualization mesh.

Run python3 QuadraticBall.py PREFIX N [DEGREES]. PREFIX.hex holds one row
per pressure cell with zero-based x-fastest tensor numbering. PREFIX.mesh
uses the same nodes. Its linear boundary triangles are the contact surface.
"""
from itertools import product
from pathlib import Path
import math
import sys
import numpy as np


def generate(n, angle):
    if n < 2 or n % 2:
        raise ValueError("Expected an even positive number of core cells")
    # Same concentric cubed sphere and 0.42 core half-width as the linear mesh.
    nodes = {}
    bricks = []
    lattice = list(product(range(3), repeat=3))

    def block(nz, index):
        for i, j, k in product(range(n), range(n), range(nz)):
            keys = [index(2*i+u, 2*j+v, 2*k+w) for w, v, u in lattice]
            if keys[13][1] > 0:
                bricks.append([nodes.setdefault(key, len(nodes)) for key in keys])

    block(n, lambda i, j, k: (i-n, j-n, k-n, 0))
    for axis, sign in product(range(3), (-1, 1)):
        def patch(i, j, k):
            xyz = (sign*n, i-n, j-n)
            return xyz[axis:] + xyz[:axis] + (k,)
        block(n//2, patch)

    u = np.asarray(list(nodes))/n
    x = u[:, :3]
    s = u[:, 3]
    x *= (.42*(1-s) + s/np.maximum(np.linalg.norm(x, axis=1), 1/n))[:, None]
    c, b = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    x = x @ np.array([[c, 0, b], [0, 1, 0], [-b, 0, c]])
    h = np.asarray(bricks).reshape(-1, 3, 3, 3)
    J = x[h[:, 0, 0, 0, None]] - x[h[:, [0, 0, 2], [0, 2, 0], [2, 0, 0]]]
    flip = np.linalg.det(J) > 0
    h[flip] = h[flip, :, :, ::-1]
    # Pull from the least numbered vertex of each subcube. The same rule
    # on shared faces gives a single diagonal, including across block seams.
    tets = []
    indices = np.array(list(product(range(2), repeat=3)))
    for cell in h:
        for i, j, k in indices:
            v = cell[i:i+2, j:j+2, k:k+2].ravel()
            root = np.argmin(v)
            for axis in (1, 2, 4):
                face = np.flatnonzero((np.arange(8) ^ root) & axis)
                p = face[v[face].argmin()]
                d = 7 ^ axis
                for edge in (1, 2, 4):
                    if edge != axis:
                        tets.append(v[[root, p, p ^ edge, p ^ d]])
    t = np.asarray(tets)
    det = np.linalg.det(x[t[:, 1:]]-x[t[:, :1]])
    if np.any(det == 0):
        raise ValueError("Degenerate tetrahedron")
    t[det < 0] = t[det < 0][:, [0, 1, 3, 2]]
    return x, h.reshape(-1, 27), t


if __name__ == "__main__":
    prefix = Path(sys.argv[1])
    X, H, T = generate(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0)
    np.savetxt(str(prefix)+".hex", H, fmt="%d")
    with open(str(prefix)+".mesh", "w") as stream:
        print("MeshVersionFormatted 2\nDimension 3\nVertices\n", len(X), file=stream)
        np.savetxt(stream, X, fmt="%.17g %.17g %.17g 0")
        print("Tetrahedra\n", len(T), file=stream)
        np.savetxt(stream, np.c_[T+1, np.repeat(np.arange(len(H))+1, 48)], fmt="%d")
        print("End", file=stream)
