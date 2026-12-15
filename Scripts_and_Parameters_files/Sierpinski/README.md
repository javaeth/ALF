# Hubbard model on the Sierpinski gasket

The decorated Sierpinski gasket of M. Conte et al., *The Fractal-Lattice Hubbard Model*, Quantum **8**, 1469 (2024). It is available in the Hubbard model as `Lattice_type = "Sierpinski"`.

* `L1` is the generation; `L2` is ignored. The cluster has $M=(5\cdot3^n+3)/2$ sites: 9, 24, 69, 204, 609 for $n=1\dots5$.
* The whole cluster is one unit cell, with one orbital per site, so the boundaries are open. Sites `1..N_A` are the gasket vertices (sublattice A). Sites `N_A+1..M` are the triangle centres (sublattice B).
* `Checkerboard = .T.` uses three commuting families, one per bond direction.
* `ham_chem = 0` is half filling, which is sign-free at finite T.
* `Projector = .T.` uses the U=0 trial in the Lieb sector, $N_\uparrow=N_A$, $N_\downarrow=N_B$, i.e. $S_z=S=(N_A-N_B)/2$. Both shells are closed. This needs `Mz = .T.`.
* Local observables `SpinZ_local`, `Den_local` and `Docc_local` are always written. They contain $\langle n_\uparrow-n_\downarrow\rangle_i$, $\langle n\rangle_i$ and $\langle n_\uparrow n_\downarrow\rangle_i$. The equal-time correlations (`SpinZ_eq`, `SpinT_eq`, ...) are full $M\times M$ site matrices.

```
&VAR_lattice
L1 = 2, L2 = 1
Lattice_type = "Sierpinski"
Model = "Hubbard"
/
&VAR_Model_Generic
N_SUN = 2, N_FL = 2
Phi_X = 0.d0, Phi_Y = 0.d0, Bulk = .T., N_Phi = 0
Dtau = 0.05, Beta = 10.0
Checkerboard = .T., Symm = .T.
Projector = .F., Theta = 10.0
/
&VAR_Hubbard
ham_T = 1.0, ham_chem = 0.0, ham_U = 4.0
Mz = .T., Continuous = .F.
ham_h0 = 0.0
/
```

## Scripts

| Script | Purpose |
|---|---|
| `sierpinski.py` | Lattice generator with the same numbering as `Prog/Sierpinski_mod.F90`. `python3 sierpinski.py GEN BETA` prints the U=0 reference energies. |
| `sierpinski_ed.py` | Exact ground state in a fixed $(N_\uparrow,N_\downarrow)$ sector (gen 1). `python3 sierpinski_ed.py 1 4.0` |
| `sierpinski_analysis.py` | `python3 sierpinski_analysis.py RUN_DIR`: jackknife $m_A$, $m_B$, $n_A$, $n_B$, $D$, $\langle\mathbf S_{\rm tot}^2\rangle$ and the staggered structure factor. Also writes `cm_r.dat` with the radial $c_m(r)$. |

## Benchmark against the paper

`benchmark_gen2/REPORT.md` compares gen-2 ground-state runs with the paper's Figs. 22, 23 and 25: m_A, m_B, D and M_sg against U.

## Checks done

| Check | ALF | Reference |
|---|---|---|
| gen 2, U=0, β=2, finite T, no checkerboard: Kin | −27.6761 | −27.6761 (exact) |
| gen 2, U=0, projective: E | −29.9972 | −29.9972 (exact) |
| gen 1, U=4, projective, Δτ=0.05: E / Kin / Pot | −4.827(12) / −8.106(21) / 3.279(12) | −4.8277 / −8.1059 / 3.2782 (ED) |
| same run: $m_A$, $m_B$, $D$ | 0.656(4), −0.311(8), 0.0910(3) | 0.6545, −0.3090, 0.0911 (ED) |
| same run: $\langle\mathbf S_{\rm tot}^2\rangle$ | 3.73(4) | 3.75 (Lieb) |
| gen 2, U=4, projective: average sign | 1 | |

At finite T and large β, the total $S_z$ of the Lieb multiplet decorrelates slowly under local updates. Single-site $\langle m_i\rangle$, which is zero exactly, can then come out nonzero. Use rotation-invariant quantities such as `SpinT` and $\langle\mathbf S_{\rm tot}^2\rangle$, or long runs.
