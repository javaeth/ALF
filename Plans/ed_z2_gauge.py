#!/usr/bin/env python3
"""Exact diagonalization: Z2 gauge + spinless fermions on the 2x2 triangular torus (N_SUN=1).

Site I = x + 2*y. Bond (I,o) has index 3*I+o, o=0,1,2 <-> I->I+a1, I->I+a2, I->I+a2-a1 (ALF's list).
Basis state: bits 0..11 = bond Z-eigenbits (bit=1 <=> Z=-1, X_b flips bit b),
             bits 12..15 = fermion occupations n_i (Jordan-Wigner order i=0..3).
Q_i = (-1)^{n_i} prod_{b in star(i)} X_b is block-diagonalized together with the fermion number N_f
(H conserves both). Sector projectors P_s = prod_i (1+s_i Q_i)/2 are monomial, so each orbit gives one basis vector.
"""
import argparse
import itertools

import numpy as np
import scipy.sparse as sp

ap = argparse.ArgumentParser()
for name, val in [('beta', 1.0), ('g', 0.5), ('t', 1.0), ('K', 0.0), ('mu', 0.0), ('U', 0.0)]:
    ap.add_argument('--' + name, type=float, default=val)
A = ap.parse_args()

NB, NS = 12, 4
D = 1 << (NB + NS)
DIRS = [(1, 0), (0, 1), (-1, 1)]  # a1, a2, a2-a1


def site(I, dx, dy):
    return ((I % 2 + dx) % 2) + 2 * ((I // 2 + dy) % 2)


def bd(I, o):
    return 3 * I + o


up = [[bd(I, 0), bd(I, 1), bd(site(I, 1, 0), 2)] for I in range(4)]
down = [[bd(site(I, 1, 0), 1), bd(site(I, 0, 1), 0), bd(site(I, 1, 0), 2)] for I in range(4)]
star = [[bd(I, 0), bd(I, 1), bd(I, 2), bd(site(I, -1, 0), 0), bd(site(I, 0, -1), 1),
         bd(site(I, 1, -1), 2)] for I in range(4)]
plaq = up + down

x = np.arange(D)
z = [1 - 2 * ((x >> b) & 1) for b in range(NB)]
n = [(x >> (NB + i)) & 1 for i in range(NS)]
nf = sum(n)

# diagonal terms: K flux, -mu n, U/N_SUN (n-1/2)^2 with N_SUN=1
diag = np.zeros(D)
for pl in plaq:
    diag += A.K * np.prod([z[b] for b in pl], axis=0)
for i in range(NS):
    diag += -A.mu * n[i] + A.U * (n[i] - 0.5) ** 2


def fsign(f, k):  # (-1)^{sum_{l<k} n_l} for fermion occupation integer f
    return -1 if bin(f & ((1 << k) - 1)).count('1') % 2 else 1


# hopping -t Z_b (c^dag_i c_j + h.c.), with JW signs
hr, hc, hv = [], [], []
for I in range(4):
    for o in range(3):
        J = site(I, *DIRS[o])
        b = bd(I, o)
        for i, j in [(I, J), (J, I)]:
            for s in range(D):
                f = s >> NB
                if not (f >> j) & 1:
                    continue
                f1 = f ^ (1 << j)
                if (f1 >> i) & 1:
                    continue
                sign = fsign(f, j) * fsign(f1, i)
                y = ((f1 ^ (1 << i)) << NB) | (s & ((1 << NB) - 1))
                hr.append(y)
                hc.append(s)
                hv.append(-A.t * (1 - 2 * ((s >> b) & 1)) * sign)
Hop = sp.csr_matrix((hv, (hr, hc)), shape=(D, D))

Xsum = sum(sp.csr_matrix((np.ones(D), (x ^ (1 << b), x)), shape=(D, D)) for b in range(NB))
Q = []
for I in range(4):
    m = sum(1 << b for b in star[I])
    Q.append(sp.csr_matrix(((-1.0) ** n[I], (x ^ m, x)), shape=(D, D)))

H = (sp.diags(diag) + Hop - A.g * Xsum).tocsr()

# self-check: [H, Q_i] = 0
for I in range(4):
    print(f"max|[H,Q_{I}]| = {abs(H @ Q[I] - Q[I] @ H).max():.2e}")

# Q-sector x fermion-number blocks
Ieye = sp.identity(D, format='csr')
blocks = []
for s in itertools.product([1, -1], repeat=NS):
    P = Ieye
    for i in range(NS):
        P = P @ ((Ieye + s[i] * Q[i]) * 0.5)
    P = P.tocsc()
    P.eliminate_zeros()
    for f in range(NS + 1):
        Pf = (P @ sp.diags((nf == f).astype(float))).tocsc()
        Pf.eliminate_zeros()
        rl, cl, vl, seen = [], [], [], set()
        for c in range(D):
            a0, a1 = Pf.indptr[c], Pf.indptr[c + 1]
            r, v = Pf.indices[a0:a1], Pf.data[a0:a1]
            keep = np.abs(v) > 1e-12
            if not keep.any():
                continue
            r, v = r[keep], v[keep]
            key = r.min()
            if key in seen:
                continue
            seen.add(key)
            rl.append(r)
            vl.append(v / np.linalg.norm(v))
            cl.append(np.full(len(r), len(seen) - 1))
        if not seen:
            continue
        V = sp.csc_matrix((np.concatenate(vl), (np.concatenate(rl), np.concatenate(cl))),
                          shape=(D, len(seen)))
        blocks.append(((s, f), V))

dim_total = sum(V.shape[1] for _, V in blocks)
print(f"sectors (Q-signs, N_f): {len(blocks)} nonempty, total dim = {dim_total} (2^16 = {D})")
assert dim_total == D

ops = {
    'H': H,
    'X': Xsum / NB,                                      # per-bond average
    'Kin': Hop,                                          # -t sum Z (c^dag c + h.c.)
    'Fup': sp.diags(np.mean([np.prod([z[b] for b in tr], axis=0) for tr in up], axis=0)),
    'Q': sum(Q) / 4,                                     # site average
}

Es, vals = [], {k: [] for k in ops}
for _, V in blocks:
    Hs = (V.T @ H @ V).toarray()
    E, U = np.linalg.eigh(Hs)
    Es.append(E)
    for k, O in ops.items():
        Os = (V.T @ O @ V).toarray()
        vals[k].append(np.einsum('ik,ik->k', U, Os @ U))

Eall = np.concatenate(Es)
Emin = Eall.min()
w = [np.exp(-A.beta * (E - Emin)) for E in Es]
Z = sum(wi.sum() for wi in w)
res = {k: sum((wi * v).sum() for wi, v in zip(w, vals[k])) / Z for k in ops}

print(f"\nED 2x2 triangular, beta={A.beta} g={A.g} t={A.t} K={A.K} mu={A.mu} U={A.U}")
print(f"  <E>/N_sites     = {res['H'] / 4:.8f}")
print(f"  <X>  (per bond) = {res['X']:.8f}")
print(f"  <Kin>           = {res['Kin']:.8f}")
print(f"  <F_up>          = {res['Fup']:.8f}")
print(f"  <Q>  (per site) = {res['Q']:.8f}")
