"""Finite-step many-body references for the slices of Z2_NH, without determinants.

One particle per spin, starting at site 0, with g=0.8, Dtau=Theta=0.25 and the
transverse fields (h>, h<) listed in FIELDS.
The state is stored as an N x N amplitude (up, down) for every configuration of
the 2 Nb link fields. Each slice acts as exp(-dt K) in one of three forms: the
full exponential, F_1 ... F_nb F_nb ... F_1 (Symm=T) or F_1 ... F_nb (Symm=F).
These numbers are the anchors in test_cycles.F90 (den, kin^>, kin^<, X^>, X^<)
and chains.py (kin, trans and their sum). chains.py also calls split_observables
for the values of each field. Usage: split_reference.py [triangle ring square]
"""
import sys
import numpy as np

g, dt = .8, .25
FIELDS = [(.55, .55), (.4, .9), (.9, .4)]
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


def amplitudes(sites, bonds, form, h, g=g, dt=dt):
    """Bra and ket at the midpoint for every configuration of the fields."""
    nf = 2*len(bonds)
    states = 2**nf
    signs = 1.-2*((np.arange(states)[:, None] >> np.arange(nf)) & 1)

    def hopping(which, fields=(0, 1)):
        k = np.zeros((states, sites, sites))
        for b in which:
            i, j = bonds[b]
            if 0 in fields:
                k[:, i, j] += g*signs[:, 2*b]
            if 1 in fields:
                k[:, j, i] += g*signs[:, 2*b+1]
        return k

    def field(a):               # 0 for >, 1 for <. np.flip axis 0 is the last field.
        return (nf-1-a) % 2

    def flip(state, a):
        return np.flip(state.reshape((2,)*nf+(sites, sites)), a).reshape(state.shape)

    def half_field(state):              # exp(dt h/2 sum X)
        for a in range(nf):
            x = dt*h[field(a)]/2
            state = np.cosh(x)*state+np.sinh(x)*flip(state, a)
        return state

    every = range(len(bonds))
    full = hopping(every)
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
    # Hopping energy of the terms with Z^> and with Z^<.
    parts = [hopping(every, [s]) for s in (0, 1)]
    kin = np.array([np.sum(left*(k@right+right@transpose(k))) for k in parts])/norm
    # Mean of X over the bonds, for > and for <.
    x = np.array([sum(np.sum(left*flip(right, a)) for a in range(nf) if field(a) == s) for s in (0, 1)])
    return norm/states, kin, x/norm/len(bonds), signs, np.sum(left*right, axis=(1, 2))/norm


def reference(sites, bonds, form, h):
    den, kin, x, _, _ = amplitudes(sites, bonds, form, h)
    return den, kin, -len(bonds)*np.dot(h, x), x


def split_observables(form, h, g, dt):
    """Energies, then Kin, X, W and RelativeZ on the 2x2 square, ordered as in ALF."""
    sites, bonds = CLUSTERS['square']
    _, kin, x, signs, probability = amplitudes(sites, bonds, form, h, g, dt)
    trans = -len(bonds)*np.dot(h, x)
    # Bonds of the plaquette with lower left corner i, for the field s. The table
    # lists the bonds by origin, but not in the order of the site numbers.
    first = {bonds[b][0]: b for b in range(0, len(bonds), 2)}

    def loop(i, s):
        a1, a2 = (first[bonds[first[i]+d][1]] for d in (0, 1))
        return np.prod(signs[:, [2*b+s for b in (first[i], a1+1, a2, first[i]+1)]], axis=1)
    w = np.array([[loop(i, s) for i in range(4)] for s in (0, 1)])
    relative = probability@np.mean(signs[:, ::2]*signs[:, 1::2], axis=1)
    return [sum(kin)+trans, sum(kin), trans], dict(Kin=kin, X=x, W=(w@probability).mean(axis=1), RelativeZ=np.array([relative]))


if __name__ == '__main__':
    for cluster in sys.argv[1:] or CLUSTERS:
        for form in ('full', 'symmetric', 'asymmetric'):
            results = []
            for h in FIELDS:
                den, kin, trans, x = reference(*CLUSTERS[cluster], form, h)
                results.append([den, trans, *kin, *x])
                print(f'{cluster:9s} {form:10s} h {h} den {den:.15g} kin> {kin[0]:.15g} kin< {kin[1]:.15g} trans {trans:.15g} '
                      f'energy {sum(kin)+trans:.12g} X> {x[0]:.15g} X< {x[1]:.15g}', flush=True)
            # Swapping the fields and reading the projection backwards exchanges
            # h> and h< and reverses the bond order. Only the last form changes.
            _, _, a, b, c, d = results[2]
            results[2][2:] = b, a, d, c
            assert np.allclose(*results[1:], atol=1e-11, rtol=0) == (form != 'asymmetric')
