"""Post-process an ALF Hubbard run on a Sierpinski lattice (gasket or carpet).

    python3 sierpinski_analysis.py RUN_DIR

Reads the raw bins (SpinZ_eq, SpinT_eq, SpinZ_local, Den_local, Docc_local),
the generation from RUN_DIR/info and Lattice_type from RUN_DIR/parameters
("Sierpinski", "Sierpinski_carpet" or "Sierpinski_carpet_vertex"), and
prints jackknife estimates of

  m_A, m_B     sublattice averages of m_i = <n_up - n_dn>_i
  n_A, n_B     sublattice averages of n_i
  D            double occupancy (1/M) sum_i <n_up n_dn>_i
  S_tot^2      <S_tot^2> = 3/4 sum_ij <m_i . m_j>/3, Lieb: S(S+1), S = (N_A-N_B)/2
  S_AF         staggered structure factor (1/M^2) sum_ij e_i e_j <m^z_i m^z_j>,
               e = +1 on A, -1 on B

and writes RUN_DIR/cm_r.dat: radially averaged <m^z_i m^z_j> and its
staggered version e_i e_j <m^z_i m^z_j> against r = |r_i - r_j| (bond length 1),
columns: r  n_pairs  c_m  err  c_m_stag  err.
Correlations are the full ones (no <m_i><m_j> subtracted), as in the paper.
"""
import re
import sys
from pathlib import Path
import numpy as np
from sierpinski import sierpinski
from sierpinski_carpet import carpet


def lattice_type(run):
    """Lattice_type from RUN_DIR/parameters, upper case (default: the gasket)."""
    m = re.search(r"^\s*Lattice_type\s*=\s*[\"']([^\"']+)[\"']",
                  (Path(run) / "parameters").read_text(), re.I | re.M)
    return m.group(1).upper() if m else "SIERPINSKI"


def geometry(kind, gen):
    """pos (M,2) and N_A in ALF's site order."""
    if kind == "SIERPINSKI":
        pos, _, _, n_a = sierpinski(gen)
    elif kind in ("SIERPINSKI_CARPET", "SIERPINSKI_CARPET_VERTEX"):
        pos, _, _, n_a = carpet(gen, vertex=kind.endswith("VERTEX"))
    else:
        raise ValueError(f"not a Sierpinski lattice: {kind}")
    return pos, n_a


def _c(line):
    re_, im = line.strip().strip("()").split(",")
    return complex(float(re_), float(im))


def read_eq_bins(path):
    """Raw *_eq bins of a single-cell lattice -> sign (nb,), back (nb,M), C (nb,M,M)."""
    lines = Path(path).read_text().splitlines()
    signs, backs, corrs, k = [], [], [], 0
    while k < len(lines):
        head = lines[k].split()
        sign, norb, ncell = float(head[0]), int(head[1]), int(head[2])
        if ncell != 1:
            raise ValueError("expected a single unit cell")
        back = [_c(l) for l in lines[k + 1:k + 1 + norb]]
        vals = [_c(l) for l in lines[k + 2 + norb:k + 2 + norb + norb**2]]
        signs.append(sign)
        backs.append(back)
        corrs.append(np.reshape(vals, (norb, norb)))
        k += 2 + norb + norb**2
    return np.array(signs), np.real(backs), np.real(corrs)


def read_local_bins(path):
    """Raw *_local bins -> sign (nb,), O (nb,M)."""
    lines = Path(path).read_text().splitlines()
    signs, vals, k = [], [], 0
    while k < len(lines):
        head = lines[k].split()
        sign, norb = float(head[0]), int(head[1])
        signs.append(sign)
        vals.append([_c(l) for l in lines[k + 2:k + 2 + norb]])
        k += 2 + norb
    return np.array(signs), np.real(vals)


def jackknife(f, signs, *data):
    """f applied to sign-reweighted means; data arrays carry the bin index first."""
    nb = len(signs)
    mean = lambda idx: [d[idx].sum(0) / signs[idx].sum() for d in data]
    full = f(*mean(np.arange(nb)))
    jk = np.array([f(*mean(np.delete(np.arange(nb), b))) for b in range(nb)])
    err = np.sqrt((nb - 1) / nb * ((jk - jk.mean(0))**2).sum(0))
    return full, err


def main(run):
    run = Path(run)
    gen = int(re.search(r"Generation\s*:\s*(\d+)", (run / "info").read_text()).group(1))
    kind = lattice_type(run)
    pos, n_a = geometry(kind, gen)
    M = len(pos)
    eps = np.where(np.arange(M) < n_a, 1.0, -1.0)
    S = (2 * n_a - M) / 2
    print(f"{kind} generation {gen}: M = {M}, N_A = {n_a}, N_B = {M - n_a}, Lieb S(S+1) = {S*(S+1):g}")

    loc = {name: read_local_bins(run / f"{name}_local") for name in ("SpinZ", "Den", "Docc")}
    sgn = loc["SpinZ"][0]
    for name, f in [("m_A", lambda m: m[:n_a].mean()), ("m_B", lambda m: m[n_a:].mean())]:
        print(f"  {name:8s} = %.6f +/- %.6f" % jackknife(f, sgn, loc["SpinZ"][1]))
    for name, f in [("n_A", lambda n: n[:n_a].mean()), ("n_B", lambda n: n[n_a:].mean())]:
        print(f"  {name:8s} = %.6f +/- %.6f" % jackknife(f, sgn, loc["Den"][1]))
    print("  D        = %.6f +/- %.6f" % jackknife(lambda d: d.mean(), sgn, loc["Docc"][1]))

    sT, _, cT = read_eq_bins(run / "SpinT_eq")
    print("  S_tot^2  = %.6f +/- %.6f" % jackknife(lambda c: 0.75 * c.sum(), sT, cT))
    sZ, _, cZ = read_eq_bins(run / "SpinZ_eq")
    print("  S_AF     = %.6f +/- %.6f" % jackknife(lambda c: eps @ c @ eps / M**2, sZ, cZ))

    r = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
    shells, inv = np.unique(np.round(r, 6), return_inverse=True)
    inv = inv.reshape(M, M)
    count = np.bincount(inv.ravel())
    radial = lambda c: np.bincount(inv.ravel(), weights=c.ravel()) / count
    cm, cm_err = jackknife(radial, sZ, cZ)
    st, st_err = jackknife(lambda c: radial(np.outer(eps, eps) * c), sZ, cZ)
    np.savetxt(run / "cm_r.dat", np.column_stack([shells, count, cm, cm_err, st, st_err]),
               fmt=["%.6f", "%d", "%.6e", "%.6e", "%.6e", "%.6e"],
               header="r  n_pairs  c_m  err  c_m_stag  err")
    print(f"  wrote {run / 'cm_r.dat'} ({len(shells)} distances)")


if __name__ == "__main__":
    main(sys.argv[1])
