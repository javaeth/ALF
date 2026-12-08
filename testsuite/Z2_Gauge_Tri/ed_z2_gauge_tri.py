#!/usr/bin/env python3
"""Exact diagonalization of the Z2 gauge theory on the 2x2 triangular cluster.

    H = Ham_t * sum_b Z_b * sum_sigma (c^dag_{i,sigma} c_{j,sigma} + h.c.) - Ham_h * sum_b X_b

Reference for the ALF model Z2_Gauge_Tri (Prog/Hamiltonians/Hamiltonian_Z2_Gauge_Tri_smod.F90).

Lattice: L1 = L2 = 2, sites i = x + 2y, three bonds per site (+a1, +a2, +a2-a1), periodic, 12 bonds.
Basis: X eigenbasis of the bonds (bit 1 <=> X_b = -1) times fermion occupation numbers
(Jordan-Wigner order: all spin-up modes, then all spin-down modes). X_b, p_i and the Gauss operators
Q_i = p_i prod_{b in star(i)} X_b are diagonal; Z_b flips bond bit b.

Conserved: N_up, N_dn, Q_1..Q_4. The constrained model keeps only Q_i = +1 for all i.

Output normalisation (identical to the ALF scalar observables):
    Energy, Kin           : total
    X                     : per bond
    Part, Parity, Gauss,
    Double                : per site
"""
import argparse
import itertools
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

L1 = L2 = 2
NS = L1 * L2


def site(x, y):
    return (x % L1) + L1 * (y % L2)


def build_bonds():
    bonds = []
    for y in range(L2):
        for x in range(L1):
            i = site(x, y)
            bonds.append((i, site(x + 1, y), 1))      # +a1
            bonds.append((i, site(x, y + 1), 2))      # +a2
            bonds.append((i, site(x - 1, y + 1), 3))  # +a2-a1
    return bonds


BONDS = build_bonds()
NB = len(BONDS)
STAR = [[b for b, (i, j, _) in enumerate(BONDS) if s in (i, j)] for s in range(NS)]
assert all(len(st) == 6 for st in STAR)


def popcount(a):
    a = np.asarray(a, dtype=np.int64)
    c = np.zeros_like(a)
    while np.any(a):
        c += a & 1
        a = a >> 1
    return c


class Model:
    def __init__(self, nsun, t, h):
        self.nsun = nsun
        self.t = t
        self.h = h
        self.nf = NS * nsun          # number of fermion modes
        self.nstates = 2 ** (NB + self.nf)

    # ---- decoding of global state indices -------------------------------------------------
    def split(self, g):
        return g >> self.nf, g & ((1 << self.nf) - 1)

    def occ(self, f, mode):
        return (f >> mode) & 1

    def n_site(self, f, i):
        return sum(self.occ(f, s * NS + i) for s in range(self.nsun))

    def xb(self, B, b):
        return 1 - 2 * ((B >> b) & 1)

    def qvals(self, g):
        B, f = self.split(g)
        q = []
        for i in range(NS):
            v = (-1) ** self.n_site(f, i)
            for b in STAR[i]:
                v = v * self.xb(B, b)
            q.append(v)
        return np.array(q)

    def nspin(self, f, s):
        return sum(self.occ(f, s * NS + i) for i in range(NS))

    # ---- sector enumeration --------------------------------------------------------------
    def sector_states(self, nup, ndn, q):
        """All global states with the given N_up, N_dn (ndn ignored for nsun=1) and Gauss vector q."""
        fs = []
        for f in range(2 ** self.nf):
            if self.nspin(f, 0) != nup:
                continue
            if self.nsun == 2 and self.nspin(f, 1) != ndn:
                continue
            fs.append(f)
        fs = np.array(fs, dtype=np.int64)
        Bs = np.arange(2 ** NB, dtype=np.int64)
        G = (Bs[:, None] << self.nf) | fs[None, :]
        G = G.ravel()
        Bv, fv = self.split(G)
        keep = np.ones(G.shape, dtype=bool)
        for i in range(NS):
            n_i = np.zeros_like(fv)
            for s in range(self.nsun):
                n_i += (fv >> (s * NS + i)) & 1
            v = 1 - 2 * (n_i & 1)
            for b in STAR[i]:
                v = v * (1 - 2 * ((Bv >> b) & 1))
            keep &= (v == q[i])
        return np.sort(G[keep])

    def all_states(self):
        return np.arange(self.nstates, dtype=np.int64)

    # ---- Hamiltonian on a closed set of states -------------------------------------------
    def hamiltonian(self, states):
        n = len(states)
        lookup = np.full(self.nstates, -1, dtype=np.int64)
        lookup[states] = np.arange(n)
        Bv, fv = self.split(states)
        rows, cols, vals = [], [], []
        # diagonal: -h sum_b X_b
        diag = np.zeros(n)
        for b in range(NB):
            diag -= self.h * (1 - 2 * ((Bv >> b) & 1))
        rows.append(np.arange(n)); cols.append(np.arange(n)); vals.append(diag)
        # hopping: t Z_b (c^dag_a c_c + h.c.)
        for b, (i, j, _) in enumerate(BONDS):
            for s in range(self.nsun):
                mi, mj = s * NS + i, s * NS + j
                for a, c in ((mi, mj), (mj, mi)):   # c^dag_a c_c
                    ok = (((fv >> c) & 1) == 1) & (((fv >> a) & 1) == 0)
                    if not np.any(ok):
                        continue
                    f_old = fv[ok]
                    lo, hi = min(a, c), max(a, c)
                    mask = ((1 << hi) - 1) & ~((1 << (lo + 1)) - 1)
                    sign = 1 - 2 * (popcount(f_old & mask) & 1)
                    f_new = f_old ^ (1 << a) ^ (1 << c)
                    B_new = Bv[ok] ^ (1 << b)
                    g_new = (B_new << self.nf) | f_new
                    tgt = lookup[g_new]
                    if np.any(tgt < 0):
                        raise RuntimeError("Hamiltonian leaves the sector: Gauss law / particle number broken")
                    rows.append(tgt); cols.append(np.nonzero(ok)[0]); vals.append(self.t * sign.astype(float))
        H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        herm = abs(H - H.T).max() if n > 0 else 0.0
        if herm > 1e-12:
            raise RuntimeError(f"Block not Hermitian: {herm}")
        return H

    # ---- diagonal observables -------------------------------------------------------------
    def diag_obs(self, states):
        Bv, fv = self.split(states)
        X = np.zeros(len(states))
        for b in range(NB):
            X += 1 - 2 * ((Bv >> b) & 1)
        part = np.zeros(len(states)); parity = np.zeros(len(states))
        gauss = np.zeros(len(states)); double = np.zeros(len(states))
        for i in range(NS):
            n_i = np.zeros_like(fv)
            for s in range(self.nsun):
                n_i += (fv >> (s * NS + i)) & 1
            p_i = 1 - 2 * (n_i & 1)
            part += n_i
            parity += p_i
            q = p_i.copy()
            for b in STAR[i]:
                q = q * (1 - 2 * ((Bv >> b) & 1))
            gauss += q
            if self.nsun == 2:
                double += ((fv >> i) & 1) * ((fv >> (NS + i)) & 1)
        return {"Xsum": X, "Part": part / NS, "Parity": parity / NS, "Gauss": gauss / NS,
                "Double": double / NS}


def finish(res, h):
    out = dict(res)
    out["X"] = res["Xsum"] / NB
    out["Kin"] = res["Energy"] + h * res["Xsum"]
    del out["Xsum"]
    return out


def sectors(model, constrained):
    nup_range = range(NS + 1)
    ndn_range = range(NS + 1) if model.nsun == 2 else [0]
    qs = [np.ones(NS, dtype=int)] if constrained else \
        [np.array(q) for q in itertools.product((1, -1), repeat=NS)]
    for nup in nup_range:
        for ndn in ndn_range:
            for q in qs:
                yield nup, ndn, q


def finite_t(model, beta, constrained, allow_big):
    acc = []   # (Emin, Z, {obs: sum})
    for nup, ndn, q in sectors(model, constrained):
        st = model.sector_states(nup, ndn, q)
        if len(st) == 0:
            continue
        if len(st) > 10000 and not allow_big:
            raise SystemExit(f"Block of size {len(st)} needs --allow-big")
        H = model.hamiltonian(st).toarray()
        E, V = np.linalg.eigh(H)
        W2 = V ** 2
        del V, H
        d = model.diag_obs(st)
        e0 = E[0]
        w = np.exp(-beta * (E - e0))
        sums = {k: float(w @ (W2.T @ v)) for k, v in d.items()}
        sums["Energy"] = float(w @ E)
        acc.append((e0, float(w.sum()), sums))
    emin = min(a[0] for a in acc)
    Z = 0.0
    tot = {}
    for e0, z, sums in acc:
        f = np.exp(-beta * (e0 - emin))
        Z += f * z
        for k, v in sums.items():
            tot[k] = tot.get(k, 0.0) + f * v
    return finish({k: v / Z for k, v in tot.items()}, model.h)


def ground_state(model, constrained):
    nup = ndn = NS // 2
    best = []
    qs = [np.ones(NS, dtype=int)] if constrained else \
        [np.array(q) for q in itertools.product((1, -1), repeat=NS)]
    for q in qs:
        st = model.sector_states(nup, ndn, q)
        if len(st) == 0:
            continue
        H = model.hamiltonian(st)
        E, V = spla.eigsh(H, k=2, which='SA')
        o = np.argsort(E)
        best.append((E[o[0]], E[o[1]], tuple(int(x) for x in q), st, V[:, o[0]]))
    best.sort(key=lambda a: a[0])
    e0, e1, q, st, v = best[0]
    gap_sector = best[1][0] - e0 if len(best) > 1 else float('nan')
    d = model.diag_obs(st)
    res = {k: float((v ** 2) @ val) for k, val in d.items()}
    res["Energy"] = float(e0)
    out = finish(res, model.h)
    info = {"Q_sector": q, "gap_in_sector": e1 - e0, "gap_to_next_Q_sector": gap_sector}
    return out, info


def self_checks():
    print("# self-checks")
    # [H, Q_i] = 0 on a random vector, full Hilbert space, n_sun = 1
    m = Model(1, 1.0, 0.7)
    st = m.all_states()
    H = m.hamiltonian(st)
    rng = np.random.default_rng(1)
    v = rng.standard_normal(len(st))
    Bv, fv = m.split(st)
    for i in range(NS):
        n_i = (fv >> i) & 1
        q = (1 - 2 * n_i).astype(float)
        for b in STAR[i]:
            q = q * (1 - 2 * ((Bv >> b) & 1))
        c = np.linalg.norm(H @ (q * v) - q * (H @ v))
        assert c < 1e-10, f"[H,Q_{i}] != 0: {c}"
    print("#   [H, Q_i] = 0 for all i: ok")
    # Large field: <X> -> 1
    r = finite_t(Model(1, 1.0, 50.0), 2.0, False, False)
    assert abs(r["X"] - 1.0) < 1e-3, r["X"]
    print(f"#   h = 50, beta = 2: <X> = {r['X']:.8f}: ok")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--finite-T", action="store_true", dest="finite_t")
    mode.add_argument("--ground-state", action="store_true", dest="ground_state")
    mode.add_argument("--self-check", action="store_true", dest="self_check")
    ap.add_argument("--nsun", type=int, choices=(1, 2), default=2)
    ap.add_argument("--beta", type=float, default=2.0)
    ap.add_argument("--h", type=float, default=0.5)
    ap.add_argument("--t", type=float, default=1.0)
    ap.add_argument("--constrained", action="store_true")
    ap.add_argument("--allow-big", action="store_true", dest="allow_big")
    a = ap.parse_args()

    print("# bonds (nb: I -> J, orientation), sites i = x + 2y, ALF bond index nb = 3*I + o (0-based I)")
    for b, (i, j, o) in enumerate(BONDS):
        print(f"#   {b:2d}: {i} -> {j}  o={o}")
    if a.self_check:
        self_checks()
        return
    t0 = time.time()
    if a.finite_t:
        r = finite_t(Model(a.nsun, a.t, a.h), a.beta, a.constrained, a.allow_big)
        print(f"# finite T: nsun={a.nsun} beta={a.beta} h={a.h} t={a.t} constrained={a.constrained}")
    else:
        if a.nsun != 2:
            sys.exit("--ground-state is implemented for nsun = 2 (half filling N_up = N_dn = 2)")
        r, info = ground_state(Model(a.nsun, a.t, a.h), a.constrained)
        print(f"# ground state: nsun={a.nsun} h={a.h} t={a.t} constrained={a.constrained}")
        print(f"# Q sector {info['Q_sector']}, gap in sector {info['gap_in_sector']:.6f}, "
              f"gap to next Q sector {info['gap_to_next_Q_sector']:.6f}")
    for k in ("Energy", "Kin", "X", "Part", "Parity", "Gauss", "Double"):
        print(f"{k:8s} {r[k]: .10f}")
    print(f"# time {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
