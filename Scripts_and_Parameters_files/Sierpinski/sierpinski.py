"""Decorated Sierpinski gasket of Conte et al., Quantum 8, 1469 (2024).

    python3 sierpinski.py            # sizes and zero modes, gen 1-5
    python3 sierpinski.py GEN BETA   # U=0 reference energies for ALF

Same site and bond numbering as Prog/Sierpinski_mod.F90 (0-based here):
sites 0..N_A-1 are the gasket vertices (sublattice A), N_A..M-1 the
triangle centres (sublattice B); bonds are (centre, vertex).
"""
import numpy as np


def sierpinski(n):
    """Return pos (M,2) with bond length 1, bonds (Nb,2), fam (Nb,) in 0..2, N_A."""
    s3 = np.sqrt(3.0)
    tris = [(0, 0)]
    for k in range(n - 1, -1, -1):
        h = 2**k
        tris = [t for (i, j) in tris for t in ((i, j), (i + h, j), (i, j + h))]
    e1, e2 = np.array([1.0, 0.0]), np.array([0.5, s3 / 2])
    vid, pos = {}, []
    for (i, j) in tris:
        for (a, b) in ((i, j), (i + 1, j), (i, j + 1)):
            if (a, b) not in vid:
                vid[(a, b)] = len(pos)
                pos.append(s3 * (a * e1 + b * e2))
    n_a = len(pos)
    bonds, fam = [], []
    for (i, j) in tris:
        c = len(pos)
        pos.append(s3 * ((i + 1 / 3) * e1 + (j + 1 / 3) * e2))
        for d, (a, b) in enumerate(((i, j), (i + 1, j), (i, j + 1))):
            bonds.append((c, vid[(a, b)]))
            fam.append(d)
    return np.array(pos), np.array(bonds), np.array(fam), n_a


def hopping_matrix(n, t=1.0):
    """Single-particle Hamiltonian -t on every bond."""
    pos, bonds, _, _ = sierpinski(n)
    H = np.zeros((len(pos), len(pos)))
    H[bonds[:, 0], bonds[:, 1]] = H[bonds[:, 1], bonds[:, 0]] = -t
    return H


def free_fermion_reference(n, beta, t=1.0):
    """U=0 references for ALF's Hubbard model at half filling (both spins):
    finite-T kinetic energy 2 sum_e e f(e), and the projective ground-state
    energy in the Lieb sector N_up = N_A, N_dn = N_B."""
    _, _, _, n_a = sierpinski(n)
    E = np.linalg.eigvalsh(hopping_matrix(n, t))
    kin_T = 2 * np.sum(E / (np.exp(beta * E) + 1))
    e0_lieb = E[:n_a].sum() + E[:len(E) - n_a].sum()
    return kin_T, e0_lieb


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 3:   # python3 sierpinski.py GEN BETA
        kin_T, e0 = free_fermion_reference(int(sys.argv[1]), float(sys.argv[2]))
        print(f"U=0: finite-T Kin = {kin_T:.8f}, projective Lieb-sector E0 = {e0:.8f}")
        sys.exit()
    for n in range(1, 6):
        pos, bonds, fam, n_a = sierpinski(n)
        E = np.linalg.eigvalsh(hopping_matrix(n))
        print(f"gen {n}: M={len(pos)} N_A={n_a} N_B={len(pos)-n_a} bonds={len(bonds)} "
              f"zero modes={np.sum(abs(E) < 1e-8)}")
