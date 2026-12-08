# `Z2_Gauge_Tri`: Z2 gauge theory with fermions on the triangular lattice

Source: `Prog/Hamiltonians/Hamiltonian_Z2_Gauge_Tri_smod.F90`.
Reference: W. Kennedy, J. C. Inácio, F. F. Assaad, *Unconstrained Z2 gauge theory on a triangular
lattice: deconfined fermions in a vison crystal and superfluidity*, arXiv:2611.16988 (App. B).

## Model

    H = t sum_b Z_b K_b - h sum_b X_b,     K_b = sum_sigma (c^dag_{i sigma} c_{j sigma} + h.c.)

Triangular lattice (`L1 x L2`, periodic), three bonds per site (`+a1`, `+a2`, `+a2-a1`), an Ising
spin on every bond. Spin is the color index (`N_SUN = 2`, `N_FL = 1`), so the weight is
`det(M)^2 >= 0`. The Gauss operators `Q_i = (-1)^{n_i} prod_{b in star(i)} X_b` (6 bonds) commute with `H`.

AFQMC (App. B): every bond on every time slice is a type-1 operator `exp(-Dtau t s_b K_b)`
(`Op_V(1:N_bonds,1)`). The transverse field gives the Ising coupling in imaginary time,
`J = -1/2 ln tanh(Dtau h)`, handled in `S0`. Periodic in tau at finite T; open in tau for projective
runs (the bosonic trial state is `X_b = +1`). The fermionic trial state is the half-filled ground
state of a staggered pi-flux hopping (flux pi through up triangles, 0 through down triangles), with
a weak deterministic perturbation (`Trial_eps`) if it is degenerate. `Ham_h > 0` is required, and
projective runs need even `L1`.

## Gauss-law constraint (`Constraint = .T.`)

`P = prod_i (1+Q_i)/2 = 2^{-N} sum_theta prod_i Q_i^{theta_i}`, `theta_i in {0,1}`. `P` commutes
with every Trotter factor, so it is inserted once, after time slice `Ltrot`.
`prod_i Q_i^{theta_i} = D_theta prod_b X_b^{m_b}`, with `D_theta = exp(i pi sum_i theta_i n_i)` and
`m_b = theta_i + theta_j`.

* Fermions: one type-3 operator per site, `O = n_i`, field `theta_i in {0.0, 1.0}`, time-dependent
  coupling `g_t(Ltrot) = i pi`, `g_t = 0` on all other slices. These are the last entries of `Op_V`
  (`N_bonds+1 .. N_bonds+N`), so they act last on slice `Ltrot`. `Nt_sequential_end = N_bonds`, and
  the theta fields are updated only by `Global_move_tau` (single theta flips, `N_theta_moves` per
  visit of slice `Ltrot`).
* Bosons, projective: `<+| X^m = <+|`, so a theta flip costs only the determinant ratio.
* Bosons, finite T: the link `(Ltrot -> 1)` of bond `b` is twisted. The effective spin is
  `s_eff_b(Ltrot) = (-1)^{theta_i+theta_j} s_b(Ltrot)`, and it is used in `S0`, in the theta-move
  ratio, and in all estimators (`Z_b`, `X_b`, kinetic energy, flux).

Required QMC flags for `Constraint = .T.`: `Global_tau_moves = .T.`. Also
`Global_moves = Langevin = HMC = Sequential_MALA = Global_tau_MALA_moves = Global_MALA_moves = .F.`
(the code aborts otherwise). The values of `Nt_sequential_start/end` and `N_Global_tau` in the
parameter file are overridden by the model.

### Caveats

* **Finite T, small `Dtau*h`.** A theta flip toggles the twisted links of all 6 bonds of a site.
  The acceptance therefore scales roughly like `20 (Dtau h)^3`, and mixing is slow for
  `Dtau*h < 0.05` (warning in `info`). Projective runs are not affected.
* **`N_SUN = 1` with the constraint has a sign problem.** `D_theta` is a single ±1 matrix and its
  determinant can be negative. At β = 2, h = 2 the sign is about 0.025, and ED confirms that this is
  intrinsic (see BENCHMARK.md). `N_SUN = 2` is sign-free.
* The scalar observables `Theta` and `Theta_flips` follow the ALF convention (reweighted with the
  sign). In runs with a sign problem they are therefore not a raw sampling diagnostic.

## Parameters

`&VAR_Z2_Gauge_Tri`: `Ham_t`, `Ham_h`, `Ham_chem`, `N_part`, `Trial_eps`, `Constraint`,
`N_theta_moves`. `&VAR_Model_Generic`: `N_SUN`, `N_FL`, `Dtau`, `Beta`, `Symm`, `Projector`,
`Theta`. There is no `Checkerboard` variable: all hopping sits in the bond operators.
Example: `Scripts_and_Parameters_files/Z2_Gauge_Tri/parameters` (6×6, projective, Θ = 12,
h = 0.3, constrained).

Observables: scalars `Kin, X, Energy, Part, Parity, Gauss, Flux, Double, Theta, Theta_flips`;
equal-time `Green, SpinZ, Den, Flux` (orbitals = up/down triangle), `Pair` (s-wave, `N_SUN = 2`);
time-displaced `Green, SpinZ, Den` (`Ltau = 1`).

## ED reference and benchmark

    python3 -m venv ~/.venvs/alf-ed && ~/.venvs/alf-ed/bin/pip install numpy scipy
    ~/.venvs/alf-ed/bin/python ed_z2_gauge_tri.py --self-check
    ~/.venvs/alf-ed/bin/python ed_z2_gauge_tri.py --finite-T --nsun 1 --beta 2 --h 2 [--constrained]
    ~/.venvs/alf-ed/bin/python ed_z2_gauge_tri.py --ground-state --h 0.5 [--constrained]

The ED script covers the 2×2 cluster (12 bonds). `--finite-T --nsun 2 --constrained` needs a dense
18432×18432 block (`--allow-big`, about 5 GB of RAM).

Benchmark: create the run directories from `runs/<ROW>_dt<010|075|005>/parameters` (copy
`Scripts_and_Parameters_files/Start/seeds` next to each), run `ALF.out` and `Analysis/ana.out *` in
each of them, then run `benchmark_analysis.py <dir containing the runs>`. Results: `BENCHMARK.md`.
