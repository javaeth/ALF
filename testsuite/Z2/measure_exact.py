"""Independent 2x2 half-filled state vectors at the midpoint, dt=Theta=1/4.

Enumerate the complete Z basis for Z2. For Z2_NH, two parallel signs enter
each directed matrix element. Keep their symmetric three-state basis
(++), ((+-)+(-+))/sqrt(2), (--). The initial state and both transfers
preserve this symmetry. Track physical link identities until after multiplying
operators. In this basis one Z projects to diag(1,0,-1) and the product
of the two distinct parallel spins projects to diag(1,-1,1).
"""
import itertools
from functools import lru_cache

import numpy as np
from scipy.linalg import expm

DT = .25
OCC = list(itertools.combinations(range(4),2))


def hop(i,j):
    """One-spin c_i^dagger c_j in the two-particle Fock basis."""
    op = np.zeros((6,6))
    for k,state in enumerate(OCC):
        if j in state:
            rem = state[1-state.index(j)]
            if i!=rem:
                dest = tuple(sorted((i,rem)))
                op[OCC.index(dest),k] = (-1)**(state.index(j)+dest.index(i))
    return op


def digits(start,stop,base,axes):
    return (np.arange(start,stop)[:,None]//base**np.arange(axes-1,-1,-1))%base


@lru_cache(maxsize=1)
def histories(model,lattice):
    # Independent primitive coordinates in the cell order of the 2x2 tori.
    tri = lattice=='Triangular'
    coords = [(1,1),(0,0),(0,1),(1,0)] if tri else [(0,0),(0,1),(1,0),(1,1)]
    def shift(i,dx,dy):
        x,y = coords[i]
        return coords.index(((x+dx)%2,(y+dy)%2))
    directions=[(1,0),(0,1)]+([(-1,1)] if tri else [])
    edges=[(i,shift(i,*d)) for i in range(4) for d in directions]
    directed = model=='Z2_NH'
    base = 3 if directed else 2
    labels = sorted(set(edges)) if directed else edges
    axes = len(labels)
    count = base**axes
    assert not directed or all(edges.count(e)==1 and e[::-1] in edges for e in labels)
    axes_incident = [[k for k,e in enumerate(labels) if i in e] for i in range(4)]
    def link(i,j,d):
        # d gives the actual displacement traversed, even for parallel bonds.
        forward = d in directions
        b = edges.index((i,j) if forward else (j,i))
        return 2*b+int(forward) if directed else b
    # Z2: both orientations of a loop. Z2_NH: the loop of Z^>, then of Z^<.
    loops = [[] for _ in range(4 if tri else 2)]
    paths = [[(1,0),(0,1),(-1,0),(0,-1)]]
    if tri:
        paths = [[(1,0),(-1,1),(0,-1)],[(0,1),(-1,0),(1,-1)]]
    for i in range(4):
        for shape,path in enumerate(paths):
            start = i if not shape else shift(i,1,0)
            for orientation,steps in enumerate([[(-x,-y) for x,y in reversed(path)],path]):
                v = start
                loop = []
                for d in steps:
                    dest = shift(v,*d)
                    loop.append(link(v,dest,d))
                    v = dest
                if directed:
                    loop = [2*(f//2)+orientation for f in loop]
                assert v==start and len(set(loop))==len(loop)
                loops[2*shape+orientation].append(loop)
    # Physical fields 2b and 2b+1 multiply hops into and out of the origin.
    axis = [labels.index(e) for b in edges for e in (b,b[::-1])] if directed else list(range(axes))
    # Store one midstep amplitude for each (gauge, up, down) basis vector.
    # The outer +X half-step is a common factor and drops out.
    right = np.empty((count,6,6))
    left = np.empty_like(right)
    diagonal = np.empty((count,len(loops)+int(directed)))
    ops = np.array([hop(i,j) for i,j in labels])
    for start in range(0,count,4096):
        sl = slice(start,min(start+4096,count))
        nums = digits(start,sl.stop,base,axes)
        z = 1-nums if directed else 1-2*nums
        amp = np.prod(np.array([.5,2**(-.5),.5])[nums],axis=1) if directed else 2**(-axes/2)
        for k,group in enumerate(loops):
            diagonal[sl,k] = np.mean([np.prod(z[:,[axis[k] for k in loop]],axis=1) for loop in group],axis=0)
        if directed:
            diagonal[sl,-1] = np.mean([z[:,labels.index((i,j))]*z[:,labels.index((j,i))]
                                       for i,j in edges],axis=0)
            # Full 6x6 Fock transfer at each fixed background. No Green function.
            H = (2*z@ops.reshape(axes,36)).reshape(-1,6,6)
            U = expm(-DT*H)
        else:
            U = np.broadcast_to(np.eye(6),(len(z),6,6))
            for k,op in enumerate(ops):
                V = expm(-DT*(op+op.T))
                U = np.where((z[:,k]>0)[:,None,None],V,np.linalg.inv(V))@U
        right[sl] = U[:,:,0,None]*U[:,None,:,0]
        left[sl] = U[:,0,:,None]*U[:,None,0,:]
        if directed:
            right[sl] *= amp[:,None,None]
            left[sl] *= amp[:,None,None]
        else:
            right[sl] *= amp
            left[sl] *= amp
    return base,axes,right,left,diagonal,axes_incident,coords,edges,axis,loops


def reference(model,lattice,h):
    base,axes,r,l,diagonal,incident,coords,edges,axis,loops = histories(model,lattice)
    X = np.array([[0.,1.],[1.,0.]]) if base==2 else np.sqrt(2)*np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,0.]])
    half = expm(DT*h/2*X)
    shape = (base,)*axes+(6,6)
    def midpoint(v):
        if h==0:
            return v
        v = v.reshape(shape)
        for axis in range(axes):
            v = np.moveaxis(np.tensordot(half,v,axes=(1,axis)),0,axis)
        return v.reshape(-1,6,6)
    right,left = midpoint(r),midpoint(l)
    weights = np.einsum('bij,bij->b',left,right)
    norm = np.sum(weights)
    assert norm>0
    fields = weights@diagonal/norm
    density = np.einsum('bij,bkl->ijkl',left,right,optimize=True).reshape(36,36)/norm
    def expect(op):
        return np.sum(density*op)
    n = [np.diag(hop(i,i)) for i in range(4)]
    sz = [np.subtract.outer(v,v)/2 for v in n]
    total = [np.add.outer(v,v) for v in n]
    spin,pair,nn = np.zeros((3,4))
    for i,(x,y) in enumerate(coords):
        for j,(u,v) in enumerate(coords):
            k = (x-u)%2+2*((y-v)%2)
            spin[k] += expect(np.diag((sz[i]*sz[j]).ravel()))/4
            nn[k] += expect(np.diag((total[i]*total[j]).ravel()))/4
            pair[k] += expect(np.kron(hop(i,j),hop(i,j)))/4
    # Act with every electric star as an explicit basis permutation.
    gauss = []
    for i,axes_i in enumerate(incident):
        parity = 1-2*n[i]
        twisted = np.flip(right.reshape(shape),axis=tuple(axes_i)).reshape(-1,6,6)
        gauss.append(np.einsum('bij,bij,i,j->',left,twisted,parity,parity)/norm)
    np.testing.assert_allclose(gauss,1.,atol=2e-10,rtol=0.)
    result = dict(Spin=spin,Pair=pair,DensityDensity=nn,Flux=fields[:2 if lattice=='Square' else 4],Gauss=[np.mean(gauss)])
    result.update(products(coords,edges,axis,loops,base,left,right,weights,norm))
    if model=='Z2_NH':
        result['RelativeZ'] = [fields[-1]]
        result['W'],ww = result.pop('Flux'),result.pop('FluxFlux')
        if lattice=='Triangular':
            result['WW'] = ww
        # Equal fields: X^> and X^< have the same mean. Each axis holds two spins.
        op = X/2
        total = sum(np.sum(left.reshape(shape)*np.moveaxis(np.tensordot(op,right.reshape(shape),axes=(1,a)),0,a))
                    for a in range(axes))
        result['X'] = [total/norm/axes]*2
    return result


def products(coords,edges,axis,loops,base,left,right,weights,norm):
    # Evaluate the diagonal matrix elements of the physical Pauli products
    # directly in the gauge basis. Two parallel signs can share a basis axis.
    axes = max(axis)+1
    states = digits(0,len(weights),base,axes).T.astype(np.int8)
    single = 1-states if base==3 else 1-2*states
    double = 2*single**2-1

    def gauge(fields):
        factors = np.ones(len(weights),dtype=np.int8)
        used = set()
        for f in fields:
            a = axis[f]
            if a in used:
                continue
            used.add(a)
            factors *= double[a] if sum(axis[k]==a for k in fields)==2 else single[a]
        return factors

    # Products of spin-summed 36x36 hopping matrices in the two-spin Fock
    # space. Vectorize only nonzero entries, independent of ALF's Wick code.
    left = left.reshape(-1,36)
    right = right.reshape(-1,36)
    def contract(op,fields):
        row,col = np.nonzero(op)
        values = np.zeros(len(weights))
        for i,j in zip(row,col):
            values += op[i,j]*left[:,i]*right[:,j]
        return (values@gauge(fields))/norm

    bonds = []
    for b,(i,j) in enumerate(edges):
        terms = []
        for u,op in enumerate((hop(i,j),hop(j,i))):
            field = 2*b+u if base==3 else b
            terms.append(({field},np.kron(op,np.eye(6))+np.kron(np.eye(6),op)))
        bonds.append(terms)
    nd = len(edges)//4
    nf = len(loops)
    means = np.zeros(nd)
    kin = np.zeros(2)   # terms c_i^dagger c_j and c_j^dagger c_i, summed over the bonds
    bb = np.zeros((nd,nd,4))
    ff = np.zeros((nf,nf,4))
    for i,(x,y) in enumerate(coords):
        for mu in range(nd):
            for u,(fields,op) in enumerate(bonds[i*nd+mu]):
                value = contract(op,fields)
                kin[u] += value
                means[mu] += value/4
        for j,(u,v) in enumerate(coords):
            r = (u-x)%2 + 2*((v-y)%2)
            for mu,nu in itertools.product(range(nd),repeat=2) if base==2 else ():
                for f,A in bonds[i*nd+mu]:
                    for g,B in bonds[j*nd+nu]:
                        bb[mu,nu,r] += contract(A@B,f^g)/4
            for mu,nu in itertools.product(range(nf),repeat=2):
                fields = set(loops[mu][i])^set(loops[nu][j])
                ff[mu,nu,r] += (weights@gauge(fields))/norm/4
    if base==3:
        return dict(Kin=kin,FluxFlux=ff.ravel())
    return dict(Kin=[sum(kin)],Bond=means,BondBond=bb.ravel(),FluxFlux=ff.ravel())
