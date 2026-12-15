"""Exact ground state of the Hubbard model on the Sierpinski gasket in a
fixed (N_up, N_dn) sector, for comparison with projective ALF runs.

    python3 sierpinski_ed.py GEN U [N_UP N_DN]

Default sector: the Lieb sector N_up = N_A, N_dn = N_B used by ALF's
Sierpinski trial wave function. Only numpy is needed; gen 1 (9 sites) is
instantaneous, gen 2 (24 sites) is out of reach.
Prints E, Kin, Pot = U sum_i <n_up n_dn>, the double occupancy D = Pot/(U M)
and the local magnetization m_i = <n_up - n_dn>_i.
"""
import sys
from itertools import combinations
import numpy as np
from sierpinski import sierpinski, hopping_matrix


def basis(M, N):
    return [sum(1 << i for i in c) for c in combinations(range(M), N)]


def one_spin_hopping(H1, states):
    """Many-body matrix of sum_ij H1[i,j] c_i^dag c_j in a single-spin basis."""
    M = H1.shape[0]
    index = {s: k for k, s in enumerate(states)}
    T = np.zeros((len(states), len(states)))
    for k, s in enumerate(states):
        for i in range(M):
            for j in range(M):
                if H1[i, j] == 0.0 or not (s >> j) & 1:
                    continue
                if i == j:
                    T[k, k] += H1[i, i]
                    continue
                if (s >> i) & 1:
                    continue
                s2 = s ^ (1 << j)
                lo, hi = min(i, j), max(i, j)
                sign = (-1) ** bin(s2 & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))).count("1")
                T[index[s2 | (1 << i)], k] += sign * H1[i, j]
    return T


def occupations(states, M):
    return np.array([[(s >> i) & 1 for i in range(M)] for s in states], dtype=float)


def lanczos_ground_state(matvec, dim, n_iter=200, seed=1):
    rng = np.random.default_rng(seed)
    V = np.zeros((n_iter, dim))
    v = rng.standard_normal(dim)
    V[0] = v / np.linalg.norm(v)
    a, b = [], []
    for k in range(n_iter):
        w = matvec(V[k])
        a.append(V[k] @ w)
        w -= V[: k + 1].T @ (V[: k + 1] @ w)   # full reorthogonalisation
        w -= V[: k + 1].T @ (V[: k + 1] @ w)
        nb = np.linalg.norm(w)
        if k == n_iter - 1 or nb < 1e-12:
            break
        b.append(nb)
        V[k + 1] = w / nb
    m = len(a)
    Tm = np.diag(a) + np.diag(b[: m - 1], 1) + np.diag(b[: m - 1], -1)
    e, y = np.linalg.eigh(Tm)
    psi = V[:m].T @ y[:, 0]
    return e[0], psi / np.linalg.norm(psi)


def ground_state(gen, U, n_up=None, n_dn=None, t=1.0):
    pos, _, _, n_a = sierpinski(gen)
    M = len(pos)
    n_up = n_a if n_up is None else n_up
    n_dn = M - n_a if n_dn is None else n_dn
    H1 = hopping_matrix(gen, t)
    su, sd = basis(M, n_up), basis(M, n_dn)
    Tu, Td = one_spin_hopping(H1, su), one_spin_hopping(H1, sd)
    nu, nd = occupations(su, M), occupations(sd, M)
    docc = nu @ nd.T                      # sum_i n_up,i n_dn,i on the product basis
    shape = (len(su), len(sd))

    def matvec(x):
        X = x.reshape(shape)
        return (Tu @ X + X @ Td.T + U * docc * X).ravel()

    E, psi = lanczos_ground_state(matvec, shape[0] * shape[1])
    P = psi.reshape(shape) ** 2
    kin = np.sum(psi.reshape(shape) * (Tu @ psi.reshape(shape) + psi.reshape(shape) @ Td.T))
    pot = U * np.sum(P * docc)
    m = P.sum(1) @ nu - P.sum(0) @ nd
    return dict(E=E, Kin=kin, Pot=pot, D=np.sum(P * docc) / M, m=m, N_A=n_a, M=M)


if __name__ == "__main__":
    gen, U = int(sys.argv[1]), float(sys.argv[2])
    args = [int(a) for a in sys.argv[3:5]] or [None, None]
    r = ground_state(gen, U, *args)
    print(f"E = {r['E']:.8f}  Kin = {r['Kin']:.8f}  Pot = {r['Pot']:.8f}  D = {r['D']:.8f}")
    print("m_i (A sites first):", np.array2string(r["m"], precision=5))
    print(f"m_A = {r['m'][:r['N_A']].mean():.5f}  m_B = {r['m'][r['N_A']:].mean():.5f}")
