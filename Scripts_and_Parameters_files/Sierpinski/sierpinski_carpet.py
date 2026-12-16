"""Sierpinski carpet lattices: dual (site) carpet and vertex carpet.

    python3 sierpinski_carpet.py                    # sizes and zero modes, gen 1-4
    python3 sierpinski_carpet.py GEN BETA [vertex]  # U=0 reference energies for ALF

Same site and bond numbering as Make_Sierpinski_carpet in
Prog/Sierpinski_mod.F90 (0-based here): square (x,y), 0 <= x,y < 3**gen, is
removed if x and y have a base-3 digit 1 at the same position. Dual carpet:
the surviving sites. Vertex carpet: the corners of the surviving squares.
Sites of sublattice A ((x+y) even) first, then B, each row-major (y outer,
x inner). Bonds are (A site, B site); fam 0,1 = x-bonds at even/odd x,
fam 2,3 = y-bonds at even/odd y.
"""
import numpy as np


def keep(x, y, gen):
    for _ in range(gen):
        if x % 3 == 1 and y % 3 == 1:
            return False
        x //= 3
        y //= 3
    return True


def carpet(gen, vertex=False):
    """Return pos (M,2) with bond length 1, bonds (Nb,2), fam (Nb,) in 0..3, N_A."""
    n = 3**gen
    squares = [(x, y) for y in range(n) for x in range(n) if keep(x, y, gen)]
    if vertex:
        inside = {(x + dx, y + dy) for x, y in squares for dx in (0, 1) for dy in (0, 1)}
        L = n + 1
    else:
        inside = set(squares)
        L = n
    order = [(x, y) for s in (0, 1) for y in range(L) for x in range(L)
             if (x, y) in inside and (x + y) % 2 == s]
    sid = {p: i for i, p in enumerate(order)}
    n_a = sum((x + y) % 2 == 0 for x, y in order)
    bonds, fam = [], []
    for y in range(L):
        for x in range(L):
            if (x, y) not in sid:
                continue
            for (q, f) in (((x + 1, y), x % 2), ((x, y + 1), 2 + y % 2)):
                if q in sid:
                    i, j = sid[(x, y)], sid[q]
                    bonds.append((i, j) if i < n_a else (j, i))
                    fam.append(f)
    return np.array(order, float), np.array(bonds), np.array(fam), n_a


def hopping_matrix(gen, vertex=False, t=1.0):
    """Single-particle Hamiltonian -t on every bond."""
    pos, bonds, _, _ = carpet(gen, vertex)
    H = np.zeros((len(pos), len(pos)))
    H[bonds[:, 0], bonds[:, 1]] = H[bonds[:, 1], bonds[:, 0]] = -t
    return H


def free_fermion_reference(gen, beta, vertex=False, t=1.0):
    """U=0 references for ALF's Hubbard model at half filling (both spins):
    finite-T kinetic energy 2 sum_e e f(e), and the ground-state energy
    2 sum_{e<0} e (the zero modes do not contribute)."""
    E = np.linalg.eigvalsh(hopping_matrix(gen, vertex, t))
    kin_T = 2 * np.sum(E / (np.exp(beta * E) + 1))
    e0 = 2 * E[E < -1e-10].sum()
    return kin_T, e0


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 3:   # python3 sierpinski_carpet.py GEN BETA [vertex]
        vertex = len(sys.argv) > 3 and sys.argv[3] == "vertex"
        kin_T, e0 = free_fermion_reference(int(sys.argv[1]), float(sys.argv[2]), vertex)
        print(f"U=0: finite-T Kin = {kin_T:.8f}, ground-state E0 = {e0:.8f}")
        sys.exit()
    for vertex in (False, True):
        for gen in range(1, 5):
            pos, bonds, fam, n_a = carpet(gen, vertex)
            msg = (f"{'vertex' if vertex else 'dual  '} gen {gen}: M={len(pos)} N_A={n_a} "
                   f"bonds={len(bonds)} fam={np.bincount(fam).tolist()}")
            if gen <= 3:
                E = np.linalg.eigvalsh(hopping_matrix(gen, vertex))
                msg += f" zero modes={np.sum(abs(E) < 1e-8)}"
            print(msg)
