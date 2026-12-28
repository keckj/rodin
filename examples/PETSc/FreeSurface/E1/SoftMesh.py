"""Generate the P1 half-ball meshes for the Belden launches in this directory."""
from itertools import product
from pathlib import Path
import numpy as np


def mesh(n):
    # Each macroelement has six face fans with shared face centres.
    nodes = {}
    cells = []

    def vertex(q, layer):
        key = (*q, layer)
        return nodes.setdefault(key, len(nodes))

    def block(layers, corner):
        for i, j, k in product(range(n), range(n), range(layers)):
            def node(x, y, z):
                return corner(2*i+1+x, 2*j+1+y, 2*k+1+z)
            c = node(0, 0, 0)
            for axis, sign in product(range(3), (-1, 1)):
                def face(u, v):
                    xyz = [sign, u, v]
                    return node(*(xyz[axis:] + xyz[:axis]))
                f = face(0, 0)
                v = [face(u, w) for u, w in [(-1,-1), (1,-1), (1,1), (-1,1)]]
                for b, d in zip(v, v[1:] + v[:1]):
                    cells.append((c, f, b, d))

    block(n, lambda i, j, k: vertex((i-n, j-n, k-n), 0))
    for axis, sign in product(range(3), (-1, 1)):
        def patch(i, j, k):
            xyz = [sign*n, i-n, j-n]
            return vertex(xyz[axis:] + xyz[:axis], k)
        block(n//2, patch)

    u = np.array(list(nodes))
    x = u[:, :3].astype(float)/n
    length = np.linalg.norm(x, axis=1)
    s = u[:, 3]/n
    x *= (0.42*(1-s) + s/np.maximum(length, 1/n))[:, None]
    t = np.array(cells)
    t = t[x[t[:, 0], 1] > 0]
    ids, ind = np.unique(t.ravel(), return_inverse=True)
    x, t = x[ids], ind.reshape(-1, 4)
    d = np.linalg.det(x[t[:, 1:]] - x[t[:, :1]])
    assert np.min(abs(d)) > 0 and len(t) == 48*n**3
    t[d < 0] = t[d < 0][:, [0, 1, 3, 2]]
    return x, t


if __name__ == '__main__':
    for n in (4, 8):
        x, t = mesh(n)
        with Path(f'ball{n}h.mesh').open('x') as out:
            print('MeshVersionFormatted 2\nDimension 3\nVertices\n', len(x), file=out)
            np.savetxt(out, x, fmt='%.17g %.17g %.17g 0')
            print('Tetrahedra\n', len(t), file=out)
            label = np.arange(len(t))//24 + 1
            np.savetxt(out, np.column_stack([t+1, label]), fmt='%d')
            print('End', file=out)
