# Distributed under the Boost Software License, Version 1.0.
"""Moving tetrahedra with cellwise momentum and nodal or face pressure impulses."""
import itertools
import os
from pathlib import Path
import subprocess
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu, spsolve

root = Path(os.environ["Q1"])
exe = root/"build/examples/PETSc/FreeSurface/FoldForms"
tol = 1e-10  # Maximum absolute defect in the nondimensional verification problems.


def norm(a):
    return float(np.max(np.abs(a), initial=0))


def dot(a,b):
    return np.einsum("...i,...i->...", a,b)


def volume(x,t):
    a,b,c,d = x[t].transpose(1,0,2)
    return dot(b-a,np.cross(c-a,d-a))/6


def grid(axes, keep=None):
    """Freudenthal tetrahedra in a product grid, optionally outside a box."""
    size = tuple(map(len,axes))
    x = np.stack(np.meshgrid(*axes,indexing="ij"),axis=-1).reshape(-1,3)
    v = np.arange(len(x)).reshape(size)
    start = v[:-1,:-1,:-1].ravel()
    if keep is not None:
        start = start[keep((x[start]+x[v[1:,1:,1:].ravel()])/2)]
    cells = []
    for p in itertools.permutations([size[1]*size[2],size[2],1]):
        t = start[:,None]+np.cumsum([0,*p])
        if volume(x,t[:1])[0] < 0:
            t[:,[1,2]] = t[:,[2,1]]
        cells.append(t)
    used,t = np.unique(np.vstack(cells),return_inverse=True)
    return x[used],t.reshape(-1,4)


def forms(x,t):
    """Assemble in Rodin. Check the returned gradients against the assembled form."""
    packet = np.array([len(x),len(t)],float).tobytes()+x.astype(float).tobytes()+t.astype(float).tobytes()
    data = np.frombuffer(subprocess.run([exe],input=packet,stdout=subprocess.PIPE,check=True).stdout,float)
    cells = data[:13*len(t)].reshape(-1,13)
    i,j,k = data[13*len(t):].reshape(-1,3).T
    stiffness = sp.csc_matrix((k,(i.astype(int),j.astype(int))),shape=(len(x),len(x)))
    v = cells[:,0]
    grad = cells[:,1:].reshape(-1,4,3)
    assert norm(v-volume(x,t)) < tol and v.min()>0
    return v,grad,stiffness


def obstacle(a,b):
    """Primal active set with diagonal scaling. Return nonnegative impulse and KKT defect."""
    if len(b)==0:
        return np.empty(0),0.,0
    scale = 1/np.sqrt(a.diagonal())
    if not np.isfinite(scale).all():
        raise ValueError("singular diagonal")
    d = sp.diags(scale)
    h = (d@a@d).tocsc()
    rhs = b*scale
    mask = np.ones(len(b),bool)
    # The projected residual must be well below the volume acceptance threshold.
    eps = 2.e-13*max(1,norm(rhs))
    for iteration in range(1,101):
        y = np.zeros(len(b))
        if mask.any():
            y[mask] = spsolve(h[:,mask][mask,:],rhs[mask])
        if not np.isfinite(y).all():
            raise ValueError("singular active pressure problem")
        updated = y+rhs-h@y > eps
        if np.array_equal(mask,updated) or (y.min()>=-eps and mask.all()):
            p = np.maximum(0,y*scale)
            return p,norm(np.minimum(p,a@p-b)),iteration
        mask = updated
    raise ValueError("pressure active set cycled")


class Mesh:
    """Oriented water mesh. A boundary face has one owner. Internal faces have two."""
    def __init__(self,x,t,end=None,dt=1.):
        self.x,self.t,self.dt = x,t,dt
        self.v,grad,self.k = forms(x,t)
        self.new = self.v if end is None else volume(end,t)
        if self.new.min()<=0:
            raise ValueError("mesh turnover")
        # For an affine tetrahedron the outward area vector opposite i is -3 V grad N_i.
        self.s = -3*self.v[:,None,None]*grad
        self.grad = grad
        pattern = np.array([[j for j in range(4) if j!=i] for i in range(4)])
        triples = t[:,pattern].reshape(-1,3)
        f,first,ids,count = np.unique(np.sort(triples,axis=1),axis=0,
                                     return_index=True,return_inverse=True,return_counts=True)
        assert count.max()<=2
        self.f,self.ids,self.bound = f,ids.ravel(),count==1
        self.left = first
        self.right = np.full(len(f),-1)
        np.maximum.at(self.right,self.ids,np.arange(len(self.ids)))
        self.w = np.zeros_like(x) if end is None else (end-x)/dt
        # The area is quadratic in time. Keep both the old and space-time normal.
        self.avg = self.s.copy()
        if end is not None:
            def area(y):
                a,b,c = y[triples].transpose(1,0,2)
                return (np.cross(b-a,c-a)/2).reshape(-1,4,3)*np.array([1,-1,1,-1])[None,:,None]
            assert norm(area(x)-self.s)<tol
            self.avg = (self.s+4*area((x+end)/2)+area(end))/6
        self.sweep = dt*dot(self.avg,self.w[triples].mean(axis=1).reshape(-1,4,3))
        self.gcl = norm(self.new-self.v-self.sweep.sum(axis=1))
        assert self.gcl<tol
        self.face = self.avg.reshape(-1,3)[first]
        self.center = x[f].mean(axis=1)

    def gradient(self,mode):
        # Integrated gradient, with three rows per cell.
        ids = self.t if mode=="node" else self.ids.reshape(-1,4)
        width = len(self.x) if mode=="node" else len(self.f)
        basis = -self.s/3 if mode=="node" else self.avg
        rows = np.arange(3*len(ids)).reshape(-1,1,3)
        return sp.coo_matrix((basis.ravel(),(np.broadcast_to(rows,basis.shape).ravel(),
                  np.broadcast_to(ids[:,:,None],basis.shape).ravel())),shape=(rows.size,width)).tocsr()

    def impulse(self,mode,m,u,open_face,wall=None,slack=False,rim=None):
        """Project the cell velocities. Wall speeds are prescribed nodal values."""
        if wall is None:
            wall = self.w
        g = self.gradient(mode)
        wet = m>0
        inv = np.divide(1.,m,out=np.zeros_like(m),where=wet)
        mass = sp.diags(np.repeat(inv,3))
        a = (g.T@mass@g).tocsc()
        port = self.bound & open_face
        solid = self.bound & ~port
        width = g.shape[1]
        free = np.ones(width,bool)
        # T maps pressure to positive outward force on the material. The same
        # matrix evaluates weighted prescribed speeds, including at creases.
        if mode=="node":
            if norm(m-self.v)<1.e-14:
                diff = norm((self.k-a).data)
                assert diff<tol
                a = self.k
            free[self.f[port].ravel()] = False
            free[self.t[~wet].ravel()] = False
            tri = self.f[solid]
            s = self.s.reshape(-1,3)[self.left[solid]]
            weights = (np.ones((3,3))+np.eye(3))/12
            src = np.broadcast_to(tri[:,None,:,None],(len(s),3,3,3))
            dst = np.broadcast_to(3*tri[:,:,None,None]+np.arange(3),src.shape)
            val = s[:,None,None,:]*weights[None,:,:,None]
        else:
            free[port] = False
            free[self.ids.reshape(-1,4)[~wet].ravel()] = False
            dst = 3*self.f[solid,:,None]+np.arange(3)
            src = np.broadcast_to(np.flatnonzero(solid)[:,None,None],dst.shape)
            val = np.broadcast_to(self.face[solid,None,:]/3,dst.shape)
        trace = sp.coo_matrix((val.ravel(),(dst.ravel(),src.ravel())),shape=(3*len(self.x),width)).tocsr()
        if rim is not None:
            # Diagnostic endpoint reactions. Use the same normal for the
            # two bodies and the transpose for the velocity constraint.
            cell,vertex,normal = rim
            def lift(index,size):
                row = 3*index[:,None]+np.arange(3)
                col = np.arange(len(index)).repeat(3)
                return sp.coo_matrix((-normal.ravel(),(row.ravel(),col)),shape=(3*size,len(index)))
            g = sp.hstack([g,lift(cell,len(m))]).tocsr()
            trace = sp.hstack([trace,lift(vertex,len(wall))]).tocsr()
            a = (g.T@mass@g).tocsc()
            free = np.r_[free,np.ones(len(cell),bool)]
            width = len(free)
        budget = np.zeros((len(m),4))
        if slack:
            assert mode=="face"
            area = np.linalg.norm(self.avg,axis=2)
            budget = np.maximum(0,self.v-m)[:,None]*area/area.sum(axis=1)[:,None]
        b = g.T@u.ravel()-trace.T@wall.ravel()
        if slack:
            np.add.at(b,self.ids,-budget.ravel()/self.dt)
        p = np.zeros(width)
        p[free],residual,it = obstacle(a[:,free][free,:],b[free])
        delta = -(mass@(g@p)).reshape(-1,3)
        post = u+delta
        load = (trace@p).reshape(-1,3)
        work = -np.sum(load*wall)
        kinetic = .5*m@(dot(post,post)-dot(u,u))
        loss = .5*m@dot(delta,delta)
        if slack:
            loss += p[self.ids]@budget.ravel()/self.dt
        momentum = norm((m[:,None]*delta).sum(axis=0)+load.sum(axis=0))
        ledger = abs(work-kinetic-loss)
        if not np.isfinite([residual,work,kinetic,loss,ledger,momentum]).all():
            raise ValueError("nonfinite impulse")
        raw = self.dt*dot(self.avg,post[:,None,:])-self.sweep
        rate = (raw-budget).ravel()
        jump = np.bincount(self.ids,weights=rate)
        violation = float(np.maximum(0,jump[~port]).max(initial=0))
        stats = dict(kkt=residual,iterations=it,min_p=p.min(),max_p=p.max(),
                     wall=work,projection=work-kinetic,ledger=ledger,momentum=momentum,
                     flux_excess=violation,gcl=self.gcl)
        return post,p,load,rate,stats

    def transport(self,m,u,rate,open_face,correct=False):
        """Implicit upwind transfer of P0 fraction and momentum using one signed sweep per face."""
        a,b = self.left,self.right
        # The smallest magnitude sweep consistent with each outgoing request.
        # With a positive residual the two lower bounds can be incompatible.
        q = np.maximum(0,rate[a])-np.maximum(0,rate[b])
        port = self.bound & open_face
        q[port] = np.maximum(0,rate[a[port]])  # no incoming water at an air boundary
        i,j = np.where(q>=0,a,b)//4,np.where(q>=0,b,a)//4
        correction = 0.
        if correct:
            q,correction = self.capacity(m,q,port)
            i,j = np.where(q>=0,a,b)//4,np.where(q>=0,b,a)//4
        interior = ~self.bound
        flux = np.abs(q)
        out = np.bincount(i,weights=flux,minlength=len(m))
        arrivals = sp.coo_matrix((flux[interior],(j[interior],i[interior])),shape=(len(m),len(m))).tocsc()
        h = (sp.diags(self.new+out)-arrivals).tocsc()
        rhs = np.column_stack([m,m[:,None]*u])
        y = splu(h).solve(rhs)
        c = y[:,0]
        v = np.divide(y[:,1:],c[:,None],out=np.zeros_like(u),where=c[:,None]>0)
        new = c*self.new
        self.transferred = q*c[i]
        loss = .5*(m@dot(u,u)-(new+np.bincount(i[port],weights=flux[port]*c[i[port]],
                                               minlength=len(m)))@dot(v,v))
        # Independent dissipation from the diagonal time term and incoming fluxes.
        mix = .5*(m@dot(v-u,v-u)+(flux[interior]*c[i[interior]])@dot(
            v[j[interior]]-v[i[interior]],v[j[interior]]-v[i[interior]]))
        defect = (self.new[:,None]*y-rhs).sum(axis=0)+flux[port]@y[i[port]]
        return new,v,dict(correction=correction,volume=abs(defect[0]),transport_P=norm(defect[1:]),mixing=loss,
            mix_error=abs(loss-mix),under=max(0.,-c.min()),over=max(0.,c.max()-1.),
            fill=norm(c-1),export=flux[port]@c[i[port]],local=norm(h@y-rhs))

    def capacity(self,m,q,port):
        """Correct the signed donor sweeps for a sufficient upper bound on filling."""
        interior = ~self.bound
        i,j = self.left//4,self.right//4
        outgoing = np.flatnonzero(interior|port)
        incoming = np.flatnonzero(interior)
        a = sp.coo_matrix((np.r_[np.ones(len(outgoing)),-np.ones(len(incoming))],
                           (np.r_[i[outgoing],j[incoming]],np.r_[outgoing,incoming])),
                           shape=(len(m),len(q))).tocsr()
        need = m-self.new-a@q
        if need.max()<=1.e-14:
            return q,0.
        # Minimise the Euclidean correction on open faces. The dual is an
        # element graph Laplacian. Ports discharge only, since mu >= 0.
        mu,residual,_ = obstacle(a@a.T,need)
        if residual>tol:
            raise ValueError(f"capacity residual {residual}")
        change = a.T@mu
        return q+change,norm(change)
