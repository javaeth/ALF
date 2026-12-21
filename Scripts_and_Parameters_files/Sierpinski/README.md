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

## Site-diagonal Green functions

For the Hubbard model on the gasket or either carpet, set `Ltau = 1` in
`&VAR_QMC` and `Green_local_only = .true.` in `&VAR_Hubbard`. The default
is false. The flag has no effect with `Ltau = 0`. Use a fresh run directory
when switching modes so that the time-displaced files cover the same bins.

This mode accumulates only the flavor-averaged onsite forward propagators
`GT0(i,i,:)`. Each bin retains the sign and every site at every time point.
It leaves scalar, local equal-time and full equal-time measurements intact.
The propagator itself still uses full matrices. The time-displaced observable
storage and output scale as sites × time points.

In the legacy format, each `Green_localtau` bin starts with the sign, number
of sites, one unit cell, number of time points and time step. Skip the cell
coordinate line, then read one complex number per line with site varying
fastest, in the same site order as `SpinZ_local`. The first point is τ = 0.
For projective runs the measurement window is `Beta`, independent of `Theta`.

To compare two same-seed runs, use
`python3 compare_green_tau.py FULL_DIR LOCAL_DIR`. This checks the raw headers
and diagonal records without rounding them. Different MPI summation orders
can change low bits when message sizes change. Keep the executable, ranks,
seeds, and MPI reduction algorithm fixed for a bitwise test.

## Scripts

| Script | Purpose |
|---|---|
| `sierpinski.py` | Lattice generator with the same numbering as `Prog/Sierpinski_mod.F90`. `python3 sierpinski.py GEN BETA` prints the U=0 reference energies. |
| `sierpinski_carpet.py` | Carpet generator with the same numbering as `Make_Sierpinski_carpet`. `python3 sierpinski_carpet.py GEN BETA [vertex]` prints the U=0 reference energies. |
| `sierpinski_ed.py` | Exact ground state in a fixed $(N_\uparrow,N_\downarrow)$ sector (gen 1). `python3 sierpinski_ed.py 1 4.0 [--carpet]` |
| `sierpinski_analysis.py` | `python3 sierpinski_analysis.py RUN_DIR` (gasket or carpet, read from `RUN_DIR/parameters`): jackknife $m_A$, $m_B$, $n_A$, $n_B$, $D$, $\langle\mathbf S_{\rm tot}^2\rangle$ and the staggered structure factor. Also writes `cm_r.dat` with the radial $c_m(r)$. |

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

# Hubbard model on the Sierpinski carpet

Two lattice versions of the Sierpinski carpet (Hausdorff dimension $\ln 8/\ln 3\approx1.893$) are available in the Hubbard model. The plan and literature are in `SIERPINSKI_CARPET_PLAN.md`.

* `Lattice_type = "Sierpinski_carpet"`: the dual (site) carpet. It keeps the sites $(x,y)$ of a $3^n\times3^n$ square lattice for which no base-3 digit has $x_k=y_k=1$. $M=8^n$: 8, 64, 512, 4096.
* `Lattice_type = "Sierpinski_carpet_vertex"`: the corners of the kept squares. $M$ = 16, 96, 688, 5280.
* `L1` is the generation, and `L2` is ignored. As for the gasket, the whole cluster is one unit cell with open boundaries. Hopping is nearest-neighbour on the square lattice, with bond length 1.
* Sites `1..N_A` are sublattice A, $(x+y)$ even, and the rest are B. Each sublattice is in row-major order. Both versions have $N_A=N_B$, so there is no Lieb ferrimagnet, and $S=0$.
* `Checkerboard = .T.` uses four commuting families: x-bonds at even or odd $x$, and y-bonds at even or odd $y$.
* `ham_chem = 0` is half filling, which is sign-free.
* At half filling the free shell is open. The dual carpet has 2, 4 and 20 zero modes for generations 1–3 and the vertex carpet has 4, 8 and 16. For projector runs with `Mz = .T.` and `N_FL = 2`, select one of the following trial states.
  * For the Néel Hartree–Fock state use `ham_U_trial > 0` and leave `Carpet_trial_delta = 0` (default). Check restoration of spin symmetry as the projection length grows.
  * For a spin singlet use `ham_U_trial = 0.d0` and `Carpet_trial_delta = 0.01d0` in `&VAR_Hubbard`. Trial hopping on bond b (one-based graph order) is multiplied by `1 + Carpet_trial_delta * sin(b**2)`. The perturbation is deterministic, real, bipartite and applied only to the trial matrix. Both spins fill the same lowest half of its orbitals. Physical hopping and Monte Carlo random numbers are unchanged.
  * A nonzero amplitude must lie strictly between 0 and 1. Check the trial gap printed in `info`. The open-shell guard rejects gaps below 1e-6. A singlet can retain spatial bias from the trial bonds. Compare energies and spin correlations across projection lengths and trial states before inferring convergence.
* To test a serial build, run `python3 Scripts_and_Parameters_files/Sierpinski/check_carpet_singlet.py Prog/ALF.out` from the repository root. The test compares four free generation-2 runs to independent finite-projection calculations and checks local magnetization and total spin.
* The observables are the same as on the gasket: `SpinZ/Den/Docc_local`, full $M\times M$ `*_eq` matrices, and `Pair_eq`. `sierpinski_analysis.py` reads the lattice type from `RUN_DIR/parameters`.

```
&VAR_lattice
L1 = 2, L2 = 1
Lattice_type = "Sierpinski_carpet"     ! or "Sierpinski_carpet_vertex"
Model = "Hubbard"
/
&VAR_Hubbard
ham_T = 1.0, ham_chem = 0.0, ham_U = 4.0
Mz = .T., Continuous = .F.
ham_U_trial = 2.0                      ! projective runs only
/
```

## Carpet checks done

| Check | ALF | Reference |
|---|---|---|
| Sites, bonds, degrees and family sizes for $n=1..4$, both versions | identical | `sierpinski_carpet.py` |
| dual gen 2, U=0, β=2, finite T, no checkerboard: Kin | −80.887994 | −80.887994 (exact) |
| same, checkerboard, Δτ = 0.05 / 0.025: Kin − exact | −2.47e−3 / −0.62e−3 | ∝ Δτ² (ratio 3.98); vertex gen 2: ratio 3.97 |
| dual gen 2, U=0, projective, Θ=20, `ham_U_trial = 1`: E | −89.77553007 | −89.77553007 (exact) |
| dual gen 1 (8 sites), U=4, projective, Θ=20, Δτ=0.05: E / Kin / Pot | −4.584(21) / −7.626(28) / 3.042(12) | −4.6035 / −7.6412 / 3.0376 (ED) |
| same run: $D$ | 0.0951(4) | 0.0949 (ED) |
| same, Θ=10: Pot | 3.062(10) | 3.0376. Θ is too short for the spin gap 0.30, because the HF trial carries a triplet admixture. |
| HF trial: dual gen 3, vertex gen 2, `ham_U_trial = 1` | converges, $m_A=-m_B=0.110$ / $0.162$ | |
| gasket gen 1/2 rerun after the change | unchanged within errors | README table above |
