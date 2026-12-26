"""Finite-step many-body references for the time-displaced observables of Z2_NH.

One particle per spin, starting at site 0, with g=0.8 and Dtau=Theta=0.25. The
window Beta=0.5 has two slices. The state is evolved in Fock space for every
configuration of the 2 Nb link fields. No determinants or Wick contractions
enter. For each bond (i,j) and tau = 0..2 slices the script evaluates

    GreenGtTau, GreenLtTau  <c_j(tau) Z^s_ij(0) c_i^dagger(0)>  (forward), i <-> j (backward)
    PairTau                 <b_j(tau) b_i^dagger(0)>,  b = c_up c_down
    SpinLocTau              <S^z_i(tau) S^z_i(0)>, averaged over the sites

with a physical insertion between the two halves of a transverse transfer, and
averages the first three over the bonds of a direction. These numbers are the anchors in
test_displaced.F90 (chain, loop) and chains.py (square).
Usage: displaced_reference.py [chain loop square]
"""
from itertools import combinations
import sys
import numpy as np

g, dt, STEPS = .8, .25, 2
CLUSTERS = {   # sites, directions, bonds
    'chain': (3, 1, [(0, 1), (1, 2)]),
    'loop': (2, 1, [(0, 1), (1, 0)]),
    'square': (4, 2, [(x+2*y, (x+dx) % 2+2*((y+dy) % 2))
                      for y in range(2) for x in range(2) for dx, dy in [(1, 0), (0, 1)]]),
}


def creation(sites, particles):
    """Matrices of c_i^dagger from particles to particles+1, sites in order."""
    low = list(combinations(range(sites), particles))
    high = {s: k for k, s in enumerate(combinations(range(sites), particles+1))}
    c = np.zeros((sites, len(high), len(low)))
    for col, occupied in enumerate(low):
        for i in set(range(sites))-set(occupied):
            c[i, high[tuple(sorted((*occupied, i)))], col] = (-1)**sum(k < i for k in occupied)
    return c


def exponential(a):
    total = term = np.eye(len(a))
    for k in range(1, 30):
        term = term@a/k
        total = total+term
    return total


def reference(cluster, h, symmetric):
    """Propagators (observable, direction, forward/backward, tau) and the local spin correlation (tau)."""
    sites, ndir, bonds = CLUSTERS[cluster]
    nb, nf = len(bonds), 2*len(bonds)
    states = 2**nf
    signs = 1.-2*((np.arange(states)[:, None] >> np.arange(nf)) & 1)
    # The four sign pairs of each bond select one Fock-space exponential.
    pair = [(np.arange(states) >> 2*b) & 3 for b in range(nb)]
    order = list(range(nb))
    step = dt
    if symmetric:
        order, step = order+order[::-1], dt/2
    up = [creation(sites, k) for k in range(3)]

    def factors(particles):
        c = up[particles-1]
        table = []
        for i, j in bonds:
            table.append(np.array([exponential(-step*g*((1-2*(k & 1))*c[i]@c[j].T+(1-(k & 2))*c[j]@c[i].T))
                                   for k in range(4)]))
        return table
    table = {1: factors(1), 2: factors(2) if sites > 1 else None}

    def half_field(psi):
        for a in range(nf):
            x = dt*h[a % 2]/2
            other = np.flip(psi.reshape((2**(nf-1-a), 2, 2**a, -1)), 1).reshape(psi.shape)
            psi = np.cosh(x)*psi+np.sinh(x)*other
        return psi

    def evolve(psi, sector, bra):
        """T_1/2 B T_1/2 on psi(gauge, up, down), or its transpose for a bra."""
        psi = half_field(psi)
        # B = F_1 F_2 ... acts on a ket from its last factor on.
        for b in (order if bra else order[::-1]):
            left, right = (table[s][b][pair[b]] for s in sector)
            if bra:
                psi = left.transpose(0, 2, 1)@psi@right
            else:
                psi = left@psi@right.transpose(0, 2, 1)
        return half_field(psi)

    trial = np.zeros((states, sites, sites))
    trial[:, 0, 0] = 1
    ket = evolve(trial, (1, 1), False)
    bras = [evolve(trial, (1, 1), True)]                 # bra at tau = STEPS
    for _ in range(STEPS):
        bras.insert(0, evolve(bras[0], (1, 1), True))
    norm = np.sum(bras[0]*ket)
    c = up[1]
    out = np.zeros((3, ndir, 2, STEPS+1))
    spin = np.zeros(STEPS+1)
    for i in range(sites):
        n = np.arange(sites) == i                         # one particle per spin, basis = its site
        sz = (n[:, None]*1.-n[None, :])/2
        for tau in range(STEPS+1):
            bra = bras[tau]*sz
            for _ in range(tau):
                bra = evolve(bra, (1, 1), True)
            spin[tau] += np.sum(bra*sz*ket)/norm/sites
    for tau in range(STEPS+1):
        for j in range(sites):
            single = c[j]@bras[tau]                       # c_j,up to the left
            double = c[j]@bras[tau]@c[j].T                # both spins, signs cancel in b b^dagger
            for _ in range(tau):
                single = evolve(single, (2, 1), True)
                double = evolve(double, (2, 2), True)
            for b, bond in enumerate(bonds):
                for direction, (first, second) in enumerate([bond, bond[::-1]]):
                    if second != j:
                        continue
                    added = np.sum(single*(c[first]@ket), axis=(1, 2))
                    for s in range(2):
                        out[s, b % ndir, direction, tau] += added@signs[:, 2*b+s]
                    out[2, b % ndir, direction, tau] += np.sum(double*(c[first]@ket@c[first].T))
    return out/norm*ndir/nb, spin


if __name__ == '__main__':
    np.set_printoptions(precision=14, linewidth=200)
    for cluster in sys.argv[1:] or CLUSTERS:
        for h, symmetric in [((.4, .9), True), ((.4, .9), False)] if cluster != 'square' else [((.4, .9), True)]:
            values, spin = reference(cluster, h, symmetric)
            print(cluster, h, 'symmetric' if symmetric else 'asymmetric')
            for name, block in zip(['GreenGtTau', 'GreenLtTau', 'PairTau'], values):
                print(' ', name, ', '.join(f'{v:.13g}' for v in block.reshape(-1)), flush=True)
            print('  SpinLocTau', ', '.join(f'{v:.13g}' for v in spin), flush=True)
            # An inversion exchanges both the fields and the two orientations. On the
            # square only the order of the bonds in the slice breaks it, at O(dt**2).
            if cluster == 'square':
                swapped, swapped_spin = reference(cluster, h[::-1], symmetric)
                print('  inversion mismatch', abs(values[:2]-swapped[1::-1, :, ::-1]).max(), abs(spin-swapped_spin).max())
