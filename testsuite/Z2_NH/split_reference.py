"""Finite-step many-body references for the slices of Z2_NH, without determinants.

One particle per spin, starting at site 0, with g=0.8, h=0.55, Dtau=Theta=0.25.
The state is stored as an N x N amplitude (up, down) for every configuration of
the 2 Nb link fields. Each slice acts as exp(-dt K) in one of three forms: the
full exponential, F_1 ... F_nb F_nb ... F_1 (Symm=T) or F_1 ... F_nb (Symm=F).
These numbers are the anchors in test_cycles.F90 (den, kin, trans) and
chains.py (kin, trans and their sum). Usage: split_reference.py [triangle ring square]
"""
import sys
import numpy as np

g, h, dt = .8, .55, .25
# ALF stores bonds site by site, first along (1,0), then along (0,1).
CLUSTERS = {
    'triangle': (3, [(0, 1), (1, 2), (2, 0)]),
    'ring': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    'square': (4, [(x+2*y, (x+dx) % 2+2*((y+dy) % 2))
                   for x in range(2) for y in range(2) for dx, dy in [(1, 0), (0, 1)]]),
}


def transpose(a):
    return a.transpose(0, 2, 1)


def exponential(a):
    term = np.broadcast_to(np.eye(a.shape[-1]), a.shape)
    total = term.copy()
    for k in range(1, 30):
        term = term@a/k
        total += term
    return total


def reference(sites, bonds, form):
    nf = 2*len(bonds)
    states = 2**nf
    signs = 1.-2*((np.arange(states)[:, None] >> np.arange(nf)) & 1)

    def hopping(which):
        k = np.zeros((states, sites, sites))
        for b in which:
            i, j = bonds[b]
            k[:, i, j] += g*signs[:, 2*b]
            k[:, j, i] += g*signs[:, 2*b+1]
        return k

    def flip(state, a):
        return np.flip(state.reshape((2,)*nf+(sites, sites)), a).reshape(state.shape)

    def half_field(state):              # exp(dt h/2 sum X)
        for a in range(nf):
            state = np.cosh(dt*h/2)*state+np.sinh(dt*h/2)*flip(state, a)
        return state

    full = hopping(range(len(bonds)))
    if form == 'full':
        B = exponential(-dt*full)
    else:
        order = list(range(len(bonds)))
        step = dt
        if form == 'symmetric':
            order += order[::-1]
            step = dt/2
        B = np.broadcast_to(np.eye(sites), full.shape)
        for b in order:
            B = B@exponential(-step*hopping([b]))
    trial = np.zeros(full.shape)
    trial[:, 0, 0] = 1
    right, left = (half_field(m@half_field(trial)@transpose(m)) for m in (B, transpose(B)))
    norm = np.sum(left*right)
    kin = np.sum(left*(full@right+right@transpose(full)))/norm
    trans = -h*sum(np.sum(left*flip(right, a)) for a in range(nf))/norm
    return norm/states, kin, trans


if __name__ == '__main__':
    for cluster in sys.argv[1:] or CLUSTERS:
        for form in ('full', 'symmetric', 'asymmetric'):
            den, kin, trans = reference(*CLUSTERS[cluster], form)
            print(f'{cluster:9s} {form:10s} den {den:.15g} kin {kin:.15g} trans {trans:.15g} '
                  f'energy {kin+trans:.12g}', flush=True)
