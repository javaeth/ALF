"""Periodic 2x2 at two particles per color. Work entirely in the physical X basis."""
from functools import lru_cache
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh, expm_multiply


@lru_cache(None)
def basis(lattice,with_states=False):
    # Cell ordering is x+2*y. On a two-cell torus the reverse parallel link
    # remains a separate spin. X=-1 is represented by a set bit.
    assert lattice in ('Square', 'Triangular')
    bonds = [(i,i^d) for i in range(4) for d in range(1,3+(lattice=='Triangular'))]
    fermions = [i for i in range(16) if i.bit_count()==2]
    states = []
    for x in range(1<<len(bonds)):
        charge = 0
        for b,(i,j) in enumerate(bonds):
            if x>>b & 1:
                charge ^= (1<<i)|(1<<j)
        for up in fermions:
            down = up^charge
            if down in fermions:
                states.append((x,up,down))
    index = {state:i for i,state in enumerate(states)}
    n = len(states)
    assert n == 36*2**(len(bonds)-3)
    trial = np.zeros(n)
    trial[index[0,3,3]] = 1.
    transverse = np.array([2*x.bit_count()-len(bonds) for x,_,_ in states])
    kinetic = sparse.csr_matrix((n,n))
    factors = []
    for b,(i,j) in enumerate(bonds):
        lo,hi = sorted([i,j])
        between = (1<<hi)-(1<<(lo+1))
        for color in [1,2]:
            src,dst,sign = [],[],[]
            for a,state in enumerate(states):
                occ = state[color]
                if (occ>>i ^ occ>>j)&1:
                    target = list(state)
                    target[color] ^= (1<<i)|(1<<j)
                    target[0] ^= 1<<b
                    src.append(a)
                    dst.append(index[tuple(target)])
                    sign.append((-1)**((occ&between).bit_count()))
            factors.append(tuple(map(np.array,(src,dst,sign))))
            kinetic += sparse.csr_matrix((sign,(dst,src)),shape=(n,n))
    assert (kinetic-kinetic.T).nnz==0
    result = trial,transverse,kinetic,factors
    return (*result,states) if with_states else result


@lru_cache(None)
def reference(lattice,h,g=.8,dt=.125,theta=.5):
    trial,diag,hop,factors = basis(lattice)
    kinetic = g*hop
    potential = h*diag
    H = kinetic+sparse.diags(potential)
    e0,psi = eigsh(H,k=1,which='SA',v0=np.random.default_rng(42).normal(size=len(trial)),tol=1e-12)
    assert np.linalg.norm(H@psi[:,0]-e0[0]*psi[:,0]) < 1e-9
    exact = expm_multiply(-theta*H,trial)
    continuum = (exact@(H@exact))/(exact@exact)
    assert continuum >= e0[0]-1e-10
    # Apply the complete many-body transfer, without determinants or sampling.
    # A hop and its reverse form a signed two-state block in the X basis.
    def propagate(step,reverse):
        c,s = np.cosh(step*g),-np.sinh(step*g)
        half = np.exp(-step*potential/2)
        q = trial.copy()
        order = factors[::-1] if reverse else factors
        assert np.isclose(round(theta/step)*step,theta)
        for _ in range(round(theta/step)):
            q *= half
            for src,dst,sign in order:
                q[src] = c*q[src]+s*sign*q[dst]
            q *= half
        return q

    def energies(step):
        r,l = propagate(step,False),propagate(step,True)
        norm = l@r
        assert norm>0
        k,t = l@(kinetic@r)/norm,l@(potential*r)/norm
        return [k+t,k,t]
    return dict(dim=len(trial),ground=float(e0[0]),continuum=float(continuum),
                split=energies(dt),half_step=energies(dt/2)[0])
