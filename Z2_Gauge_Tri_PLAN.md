# Implementation plan: `Z2_Gauge_Tri` — unconstrained Z2 gauge theory on the triangular lattice, with optional Gauss-law constraint

Target branch: `Z2_constraint` (remote `origin` = `git@github.com:javaeth/ALF.git`).
Reference paper: W. Kennedy, J. C. Inácio, F. F. Assaad, *Unconstrained Z2 gauge theory on a
triangular lattice: deconfined fermions in a vison crystal and superfluidity*, arXiv:2611.16988
(the AFQMC formulation is in its Appendix B).

This document is written for an agent that has **no other context**. Read it completely before
touching code. Every design decision below was already made with the user; do not re-open them
unless something in the code contradicts this plan, in which case stop and ask the user.

---

## 0. Physics and how it maps onto ALF

### 0.1 Model (Eq. (1) / (B1) of the paper)

    H = t * sum_b Z_b K_b  -  h * sum_b X_b ,      K_b = sum_sigma ( c^dag_{i,sigma} c_{j,sigma} + h.c. ),   b = <i,j>

* Triangular lattice, N = L1*L2 sites, periodic boundary conditions, 3N bonds. From every site `I`
  there are three bonds: `I -> I+a1`, `I -> I+a2`, `I -> I+a2-a1` (a1=(1,0), a2=(1/2, sqrt(3)/2)).
* Each bond carries an Ising two-level system; `Z_b`, `X_b` are Pauli matrices. t = 1 in the paper.
* Spin-1/2 fermions (paper: N_f = 2). Half filling is guaranteed at chemical potential 0 by the
  global symmetry `T = prod_b X_b * (particle-hole)`; no chemical-potential term is needed.
* Gauss operators (Eq. (3)-(6)): `Q_i = p_i * prod_{b ∋ i} X_b`, with `p_i = (-1)^{n_i}`,
  `n_i = sum_sigma n_{i,sigma}`, and the product over the **6** bonds touching site `i`.
  `[Q_i, H] = 0`, `Q_i^2 = 1`, and `prod_i Q_i = (-1)^{N_particles}`.

### 0.2 AFQMC formulation (Appendix B) — the unconstrained model

Work in the Z-eigenbasis of every bond, `Z_b |s_b> = s_b |s_b>`, `s_b = ±1`, on every time slice
(Δτ = β / L_τ). Then

    Z = sum_{s_b(τ)} C^{B L_τ} exp( J sum_τ sum_b s_b(τ+1) s_b(τ) ) * Tr_F prod_τ prod_b exp( -Δτ t s_b(τ) K_b ),
    J = -1/2 ln tanh(Δτ h),   C = e^{-J} cosh(Δτ h).

* Fermions: for fixed `{s}` both spins see the same real matrix, weight `det(M)^2 >= 0` → no sign
  problem. In ALF: `N_FL = 1`, `N_SUN = 2` (spin = color).
* Each bond on each time slice is one ALF operator `Op_V(nb,1)` of `type = 1` (Ising field ±1):
  `exp( -Δτ t φ K_b )`, built with
  `Predefined_Int_Ising_SUN(Op_V(nb,1), I, J, Dtau, Ham_t)` (`Prog/Predefined_Int_mod.F90:262`,
  it sets `g = -Dtau*Xi`, `O = [[0,1],[1,0]]` on sites `(I,J)`).
* Bosonic action: single-spin-flip ratio in `S0(n,nt)`. Flipping `s_b(nt)` multiplies the weight by
  `prod_{nt' = nt±1} DW(s_b(nt) * s_b(nt'))` with
  `DW(+1) = tanh(Δτ h)`, `DW(-1) = 1/tanh(Δτ h)` (= `exp(-2 J x)` for current product `x`).
  This is exactly `DW_Ising_tau` in `Prog/Hamiltonians/Hamiltonian_Z2_Matter_smod.F90:841-845`.
  * finite temperature: periodic in τ (`nt=Ltrot` couples to `nt=1`);
  * projective: open in τ (no link beyond `nt=1` / `nt=Ltrot`), because the bosonic trial state is
    `X_b = +1` for all bonds, i.e. uniform in the Z basis (paper, end of App. B).
* Require `Ham_h > 0` (at h = 0 the bond spins are frozen in τ and `J = ∞`); abort otherwise.
* Projective trial state (Eq. (B6)): ground state of `H_T = sum_<ij> η_ij c^dag_i c_j + h.c.` with a
  staggered π-flux: product of η around every **up** triangle = −1, around every **down** triangle = +1.
  A concrete gauge, using integer coordinates `(x,y) = (Latt%list(I,1), Latt%list(I,2))`:
  `η(I, a1) = +1`, `η(I, a2) = (-1)^x`, `η(I, a2-a1) = (-1)^x` (use `modulo(x,2)`; requires **L1 even**).
  Check: up triangle at `I` = bonds `a1(I), a2(I), (a2-a1)(I+a1)` → product `-1`;
  down triangle = bonds `(a2-a1)(I+a1), a1(I+a2), a2(I+a1)` → product `+1`.

### 0.3 The Gauss-law constraint `Q_i = +1`

    P = prod_i P_i,   P_i = (1+Q_i)/2 = 1/2 sum_{θ_i ∈ {0,1}} Q_i^{θ_i},
    Q_i^{θ} = e^{iπ θ n_i} * prod_{b ∋ i} X_b^{θ}   (since e^{iπ (1-X)/2} = X),
    prod_i Q_i^{θ_i} = D_θ * prod_b X_b^{m_b},   D_θ = exp(iπ sum_i θ_i n_i),   m_b = (θ_i + θ_j) mod 2 for b=<ij>.

Because `[P, H] = 0` (and `P` commutes with every Trotter factor `e^{-Δτ Z_b K_b}` and `e^{Δτ h X_b}`
individually), `P` is inserted **once**, and we insert it at the time-slice boundary **after slice
`Ltrot`** (τ0 = β). The θ_i become N new Monte Carlo variables that live only there.

* **Fermion part.** `D_θ = prod_i prod_sigma (−1)^{θ_i n_{i,sigma}}` is a real diagonal ±1 matrix,
  identical for both spins → the weight per θ is still `det(M_θ)^2 >= 0`. No sign problem.
  In ALF: one extra operator per site, `type = 3`, `O = n_i` (1×1), `alpha = 0`, field value
  `f = θ_i ∈ {0.0, 1.0}`, and a **time-dependent coupling** `g_t(nt) = iπ` for `nt = Ltrot`,
  `g_t(nt) = 0` otherwise, so `exp(g_t φ n) = (−1)^{θ n}` on slice `Ltrot` and the identity elsewhere.
  `g_t` is already supported everywhere it matters (`Prog/Operator_mod.F90` `Op_mmultL/R`,
  `Op_Wrapup/Wrapdo`, `Op_phase`; `Prog/upgrade_mod.F90:164-166`; `Prog/Global_mod.F90:723`).
* **Why the θ operators must be the LAST entries of `Op_V` and live on slice `Ltrot`:**
  * `B(nt) = e^{V_Nops} ... e^{V_1} e^{-Δτ T}` (see `Prog/wrapur_mod.F90:115-117`), so the last
    operators act last; on slice `Ltrot` that is the boundary between slice `Ltrot` and slice 1
    (finite T, by cyclicity of the trace) or the left trial state (projective).
  * The sequential-update loops in `Prog/Wrapgr_mod.F90` (`WRAPGRUP` line ~130, `WRAPGRDO` line ~297)
    wrap/update operators `Nt_sequential_start..Nt_sequential_end` and then hand over to the global-τ
    moves for the operators **after** `Nt_sequential_end`; operators before `Nt_sequential_start`
    are never wrapped. So: `Nt_sequential_start = 1`, `Nt_sequential_end = N_bonds`, θ operators at
    indices `N_bonds+1 .. N_bonds+N_sites`, updated only via `Global_move_tau`.
* **Boson part.**
  * Projective: the bosonic left trial state is `<+|` and `<+| X^m = <+|` → **no change at all**.
    θ flips cost only the fermion determinant ratio. This is the efficient case.
  * Finite T: the wrap-around link `(Ltrot → 1)` of bond `b` gets twisted:
    `exp( J (−1)^{m_b} s_b(1) s_b(Ltrot) )` — still positive. Define the effective spin on the
    boundary slice `s_eff_b(Ltrot) = (−1)^{θ_i+θ_j} s_b(Ltrot)`; every place that uses the link
    `(Ltrot,1)` (S0, X-estimator, θ moves) must use `s_eff`.
* **Overlap (projective).** For a real trial Slater determinant with identical up/down orbitals,
  `<Ψ_T| P |Ψ_T>` = sum over site configurations with every site empty or doubly occupied of
  `det(·)^2 > 0`, so the projected trial state never vanishes.
* **Known limitation (finite T only).** Flipping one θ_i toggles the alignment of the twisted link on
  all 6 bonds of site i. If k of those 6 links currently carry a kink the bosonic ratio is
  ≈ `tanh(Δτh)^(6−2k)`, so the θ acceptance per attempt scales roughly like `20 (Δτ h)^3`. This is
  correct but mixes slowly when `Δτ h ≲ 0.05`. The user chose to implement single θ flips now and
  leave smarter moves for later. Therefore: run the finite-T constrained benchmark at `Δτ h ≥ 0.1`,
  and implement the θ-mixing diagnostic observable described in Step 4. Projective runs are not
  affected.

### 0.4 Measurement conventions (read once, apply everywhere)

* `GR(i,j,1) = <c_i c^dag_j>`, `GRC(i,j,1) = <c^dag_i c_j> = δ_ij − GR(j,i,1)` (built at top of `Obser`).
* Equal-time measurement on slice `nt` happens right after `B(nt)`. The bosonic transfer
  `e^{Δτ h X}` between `s(nt)` and `s(nt+1)` sits at the same imaginary time.
* `Z_b` on slice nt: `s_eff_b(nt)` (= `s_b(nt)` unless finite T, `Constraint`, and `nt == Ltrot`).
* `X_b` estimator on slice nt: `x_b(nt) = DW( s_eff_b(nt) * s_b(nt+1) )` with `nt+1 → 1` for
  `nt = Ltrot` (finite T). For projective runs only slices inside the measurement window are used,
  so `nt+1 <= Ltrot` always holds; guard it anyway.
* Products of `x_b` over different bonds on the same link are valid estimators (bonds are independent
  in the transfer matrix). They are very noisy when `Δτ h` is small (`1/tanh` factors).
* Every accumulated value is multiplied by `ZP*ZS` (see existing models).

---

## 1. Ground rules for the implementing agent

1. Work on branch `Z2_constraint`. Before starting: `git checkout Z2_constraint && git pull origin Z2_constraint`.
2. **Commit and push after every milestone below, with exactly the given commit message**
   (append whatever attribution trailer your harness requires after a blank line). Push with
   `git push origin Z2_constraint`. Never push to `upstream`, never force-push, never touch `master`.
3. Do not commit build products (`*.o`, `*.mod`, `*.smod`, `ALF.out`, generated
   `Hamiltonian_*_read_write_parameters.F90` — all already ignored) or run directories / bin files.
4. Build from the repository root, in **one** shell invocation (zsh/bash):
   `source configure.sh GNU noMPI && make program` (gfortran is at `/opt/homebrew/bin/gfortran`).
   Build once **before** any change to make sure the tree compiles.
5. Fortran pitfalls in ALF:
   * Names passed to `Obser_Vec_make` / `Obser_Latt_make` must be `Character(len=64)` variables,
     never string literals (crash in `Print_bin_vec` otherwise).
   * Fortran is case-insensitive: no variable may share a name with a procedure
     (e.g. no parameter called `ham_V` while `Ham_V` exists).
   * Parameters that live in `Hamiltonian_main` (`N_SUN`, `N_FL`, `Symm`, `Projector`) appear
     **commented out** inside `!#PARAMETERS START# ...` blocks; never re-declare them.
   * Call `Op_set` exactly once per operator, after all of `P`, `O`, `g`, `alpha`, `type`, `g_t` are set.
     `g_t` must be allocated **before** `Op_set` (`Prog/Operator_mod.F90:334`).
6. Files to read before coding (in this order):
   `Prog/Hamiltonians/Hamiltonian_##NAME##_smod.F90` (template),
   `Prog/Hamiltonians/Hamiltonian_Hubbard_smod.F90` (modern parameter blocks, observables),
   `Prog/Hamiltonians/Hamiltonian_Z2_Matter_smod.F90` (bond Ising fields: `S0`, `Global_move_tau`,
   `Hamiltonian_set_nsigma`, `Overide_global_tau_sampling_parameters`, `DW_Ising_tau`),
   `Prog/Hamiltonian_main_mod.F90` (signatures of all overridable procedures),
   `Prog/Wrapgr_mod.F90` (update loop), `Prog/Operator_mod.F90` (`Op_make`, `Op_set`, `g_t`),
   `Prog/Predefined_Latt_mod.F90` (`TRIANGULAR`: `Norb=1`, `N_coord=3`),
   `Prog/Predefined_Hop_mod.F90` (`Set_Default_hopping_parameters_triangular`),
   `Prog/Predefined_Obs_mod.F90`, `Prog/observables_mod.F90`.

---

## 2. Step-by-step implementation

### Step 1 — Scaffold the new model

1. `cp Prog/Hamiltonians/Hamiltonian_##NAME##_smod.F90 Prog/Hamiltonians/Hamiltonian_Z2_Gauge_Tri_smod.F90`
   and replace every `##NAME##` by `Z2_Gauge_Tri`.
2. Append the line `Z2_Gauge_Tri` to `Prog/Hamiltonians.list`.
3. Build. It must compile (the template is a working model).

**Commit + push:** `Z2_Gauge_Tri: scaffold new Hamiltonian submodule from template`

### Step 2 — Unconstrained model (Appendix B): parameters, lattice, bonds, operators, action

All edits in `Prog/Hamiltonians/Hamiltonian_Z2_Gauge_Tri_smod.F90`.

**2a. Parameter blocks** (follow the Hubbard style):

```fortran
!#PARAMETERS START# VAR_lattice
Character (len=64) :: Model = 'Z2_Gauge_Tri'   ! Value not relevant
Character (len=64) :: Lattice_type = 'Triangular'
Integer            :: L1 = 4   ! Length in direction a_1 (must be even for the pi-flux trial state)
Integer            :: L2 = 4   ! Length in direction a_2
!#PARAMETERS END#

!#PARAMETERS START# VAR_Model_Generic
!Integer              :: N_SUN        = 2        ! Number of colors
!Integer              :: N_FL         = 1        ! Number of flavors
real(Kind=Kind(0.d0)) :: Dtau         = 0.1d0    ! Thereby Ltrot=Beta/dtau
real(Kind=Kind(0.d0)) :: Beta         = 5.d0     ! Inverse temperature
!logical              :: Symm         = .false.  ! Whether symmetrization takes place
!logical              :: Projector    = .false.  ! Whether the projective algorithm is used
real(Kind=Kind(0.d0)) :: Theta        = 10.d0    ! Projection parameter
!#PARAMETERS END#

!#PARAMETERS START# VAR_Z2_Gauge_Tri
real(Kind=Kind(0.d0)) :: Ham_t         = 1.d0    ! Fermion hopping amplitude t in t*Z_b*K_b
real(Kind=Kind(0.d0)) :: Ham_h         = 0.5d0   ! Transverse field h (must be > 0)
real(Kind=Kind(0.d0)) :: Ham_chem      = 0.d0    ! Chemical potential (0 = half filling by symmetry)
Integer               :: N_part        = -1      ! Particles per flavor in trial state; <0 -> Ndim/2
real(Kind=Kind(0.d0)) :: Trial_eps     = 1.d-4   ! Weak perturbation if the pi-flux trial state is degenerate
logical               :: Constraint    = .false. ! Impose Gauss law Q_i = +1 via projector
Integer               :: N_theta_moves = -1      ! theta-flip attempts per visit of slice Ltrot; <0 -> 10*N_sites
!#PARAMETERS END#
```

If a variable from the generic list is not in the template's generic block, check how
`Hamiltonian_Hubbard_smod.F90:163-176` does it and mirror that. The runtime `parameters` file then
needs namelists `&VAR_lattice`, `&VAR_Model_Generic`, `&VAR_Z2_Gauge_Tri`, `&VAR_QMC`, `&VAR_errors`
(and whatever else `Scripts_and_Parameters_files/Start/parameters` contains), with
`ham_name = "Z2_Gauge_Tri"` in `&VAR_ham_name`.

**2b. `Ham_Set`:**
1. `call read_parameters()`; `call Ham_Latt`.
2. Checks (abort with `Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)` and a clear message):
   `str_to_upper(Lattice_type) == "TRIANGULAR"`; `N_FL == 1`; `Ham_h > 0`;
   if `Projector`: `mod(L1,2) == 0`.
3. `Ltrot = nint(Beta/Dtau)`; `Thtrot = 0`; if `Projector`: `Thtrot = nint(Theta/Dtau)`;
   `Ltrot = Ltrot + 2*Thtrot`. (Must be set before `Ham_V`, because `g_t` needs `Ltrot`.)
4. `call Setup_bonds` (2c), `call Ham_Hop` (2d), `call Ham_V` (2e), if `Projector`: `call Ham_Trial` (2g).
5. Fill `DW_Ising_tau(-1:1)`: `DW_Ising_tau(1) = tanh(Dtau*Ham_h)`, `DW_Ising_tau(-1) = 1/DW_Ising_tau(1)`.
6. Write an `info` block like Z2_Matter (`Hamiltonian_Z2_Matter_smod.F90:189-239`) including
   `Ham_t, Ham_h, Ham_chem, J = -0.5*log(tanh(Dtau*Ham_h)), N_bonds, Constraint, N_theta_moves`,
   and the trial-state degeneracy in projective mode.

**2c. `Setup_bonds`** (new private subroutine; module-level allocatable arrays):
* `N_bonds = 3*Latt%N`. `Bond_list(nb, 1:3) = (I, J, orientation)` for `nb = 1..N_bonds`, filled as
  `nb = 3*(I-1) + o` with `o=1: J=Latt%nnlist(I,1,0)`, `o=2: J=Latt%nnlist(I,0,1)`,
  `o=3: J=Latt%nnlist(I,-1,1)`. Also `Bond_of(I,o) = nb`.
* `Star(I, 1:6)`: loop over bonds, append `nb` to `Star(Bond_list(nb,1),:)` and
  `Star(Bond_list(nb,2),:)`. Assert every site ends with exactly 6 entries. (Build it this way,
  not via neighbour look-ups: on a 2×2 lattice `I+a1 = I-a1`, so pairs of sites are connected by
  two *different* bonds.)
* `Tri_up(I,1:3) = (Bond_of(I,1), Bond_of(I,2), Bond_of(Latt%nnlist(I,1,0),3))`,
  `Tri_dn(I,1:3) = (Bond_of(Latt%nnlist(I,1,0),3), Bond_of(Latt%nnlist(I,0,1),1), Bond_of(Latt%nnlist(I,1,0),2))`.
  Verify with a small debug loop (then delete it) that each triangle's 3 bonds connect exactly 3 sites
  pairwise.
* Operator indices: bond `nb` is `Op_V(nb,1)`; θ of site `I` (only if `Constraint`) is
  `Op_V(N_bonds + I, 1)`. `N_ops = N_bonds + merge(Latt%N, 0, Constraint)`.

**2d. `Ham_Hop`:** no hopping in `Op_T` (all hopping is in the bond operators). Mirror
`Hamiltonian_Z2_Matter_smod.F90:271-305` but with `Set_Default_hopping_parameters_triangular`,
`Ham_T_vec = 0`, `Ham_Chem_vec = Ham_chem`, `Checkerboard = .false.`, `Bulk = .false.`,
no fluxes. This gives a diagonal `Op_T` (chemical potential only).

**2e. `Ham_V`:** `allocate(Op_V(N_ops, N_FL))`; for `nb = 1..N_bonds`:
`call Predefined_Int_Ising_SUN(Op_V(nb,1), Bond_list(nb,1), Bond_list(nb,2), Dtau, Ham_t)`.
(θ operators are added in Step 5.)

**2f. `S0(n, nt, Hs_new)`:** return `1.d0` if `n > N_bonds`. Otherwise, with `s(nt') = nsigma%i(n,nt')`:
* finite T: `nt_p = nt+1` (`Ltrot → 1`), `nt_m = nt-1` (`1 → Ltrot`);
  `S0 = DW_Ising_tau(sx(nt,nt_p)) * DW_Ising_tau(sx(nt_m,nt))` where `sx(a,b)` is the product of the
  two spins on the link, using `s_eff` for the slice `Ltrot` side of the wrap link
  (in Step 2 `s_eff = s`; the twist is added in Step 5).
* projective: like Z2_Matter (`Hamiltonian_Z2_Matter_smod.F90:465-472`): only the links that exist
  (`nt == 1`: only `(1,2)`; `nt == Ltrot`: only `(Ltrot-1,Ltrot)`).
* No twist is ever applied in projective mode.

**2g. `Ham_Trial`:** build the real `Ndim×Ndim` matrix `H0` from the η's in §0.2 (bond entries
`H0(I,J) = H0(J,I) = η`, accumulate with `+=` because of double bonds on 2×2), diagonalize with
`Diag(H0,U0,E0)`, fill `WF_L(1)%P(:,1:N_part)`, `WF_R(1)%P(:,1:N_part)` with the lowest
`N_part` eigenvectors, `Degen = E0(N_part+1) - E0(N_part)`. Add a programmatic check that the
η-product is −1 on all up and +1 on all down triangles (abort otherwise). If `Degen < 1.d-6`, add
`Trial_eps * (deterministic perturbation)` to `H0` — e.g. multiply `η(I,a1)` by `(1 + Trial_eps*cos(π x))`
— rediagonalize, and print the new `Degen` to `info`. Use `N_part = Ndim/2` when `N_part < 0`.

**2h. `Hamiltonian_set_nsigma(Initial_field)`:** allocate `Initial_field(N_ops, Ltrot)`. Bond
operators: draw one random ±1 per bond (`ranf_wrap()`) and use it on all time slices (no initial
kinks). θ operators (Step 5): `0.d0` on all slices.

**2i.** Leave `Global_move_tau`/`Overide_global_tau_sampling_parameters` at their base versions for
now (Step 5 overrides them).

Build. Run a smoke test (4×4, β=2, h=0.5, NSweep=50, NBin=5, Ltau=0) and check `info`:
precision of Green function ≲ 1e-8 (otherwise lower `Nwrap`), average sign = 1 for `N_SUN=2`.

**Commit + push:** `Z2_Gauge_Tri: unconstrained model following Appendix B (bond Ising fields, Ising time action)`

### Step 3 — Observables

Use a module-level helper `real(dp) function s_eff(nb, nt)` (Step 5 adds the twist; for now
`s_eff = nsigma%i(nb,nt)`) and `real(dp) function x_est(nb, nt)` implementing §0.4.

**3a. Scalars** (`Obs_scal`, one `Obser_Vec` each, filled in `Obser` on every measured slice; follow
the Hubbard model's pattern; all are per-measurement sums times `ZP*ZS`):

| name | estimator |
|---|---|
| `Kin` | `Ham_t * sum_b s_eff_b(nt) * N_SUN * (GRC(I,J,1) + GRC(J,I,1))` with `(I,J) = Bond_list(b,1:2)`, total (not per site) |
| `X` | `(1/N_bonds) * sum_b x_est(b,nt)` |
| `Energy` | `Kin − Ham_h * sum_b x_est(b,nt)`, total |
| `Part` | `(N_SUN/N) * sum_i GRC(i,i,1)` |
| `Parity` | `(1/N) * sum_i (1 − 2 GRC(i,i,1))^N_SUN` |
| `Gauss` | `(1/N) * sum_i (1 − 2 GRC(i,i,1))^N_SUN * prod_{b in Star(i)} x_est(b,nt)` (noisy, diagnostic) |
| `Flux` | `(1/(2N)) * sum_I [prod_{b in Tri_up(I)} s_eff_b + prod_{b in Tri_dn(I)} s_eff_b]` (should be 0 by the global Z2) |
| `Double` | `(1/N) * sum_i GRC(i,i,1)^2` if `N_SUN == 2`, else 0 |
| `Theta` | `(1/N) * sum_I real(nsigma%f(N_bonds+I, Ltrot))` if `Constraint`, else 0 |
| `Theta_flips` | number of θ_I that changed since the previous call of `Obser` (keep a saved copy), divided by N; 0 if not `Constraint` |

`Theta` and `Theta_flips` also follow the ALF convention (multiply by `ZP*ZS`) so the analysis code
treats them like all other scalars.

**Commit + push:** `Z2_Gauge_Tri: scalar observables (energy, X, parity, Gauss, flux)`

**3b. Correlation functions** (`Obs_eq`, `Obs_tau` with `Ltau=1`):
* `Green`, `SpinZ`, `Den` via `Predefined_Obs_eq_Green_measure`, `Predefined_Obs_eq_SpinSUN_measure`,
  `Predefined_Obs_eq_Den_measure` and the `Predefined_Obs_tau_*` counterparts. Check inside
  `Prog/Predefined_Obs_mod.F90` which file names these routines expect and use exactly those.
* `Flux` (equal time): paper Eq. (18). Create a second `Unit_cell` variable `Latt_unit_flux` with
  `Norb = 2` (orbital 1 = up triangle, 2 = down triangle; `Orb_pos_p` = triangle centres
  `(a1+a2)/3` and `2(a1+a2)/3`, `N_coord`=0) and use it in `Obser_Latt_make`. Accumulate
  `Obs_Latt(Latt%imj(I,J), 1, α, β) += F_α(I) F_β(J) * ZP*ZS` and `Obs_Latt0(α) += F_α(I) * ZP*ZS`
  (the analysis subtracts the background). Use `s_eff` (it does not change triangle products, but
  stay consistent).
* `Pair` (s-wave, only if `N_SUN == 2`, paper Eq. (17)): with colors = spins,
  `<Δ^dag_I Δ_J> = GRC(I,J,1)^2` and `<Δ_J Δ^dag_I> = GR(J,I,1)^2` (both valid also for I = J), so
  `Obs_Latt(imj,1,1,1) += (GRC(I,J,1)**2 + GR(J,I,1)**2) * ZP*ZS`.
* For projective runs use `Channel = 'T0'` for tau observables, as Z2_Matter does.

**Commit + push:** `Z2_Gauge_Tri: equal-time and time-displaced correlation functions (Green, spin, density, flux, s-wave pairing)`

### Step 4 — Exact-diagonalization reference script

Create `testsuite/Z2_Gauge_Tri/ed_z2_gauge_tri.py` (Python 3, numpy + scipy; create a venv outside
the repo, e.g. `python3 -m venv ~/.venvs/alf-ed && ~/.venvs/alf-ed/bin/pip install numpy scipy`;
do not commit the venv). Specification:

* Lattice: L1 = L2 = 2, sites `i = x + 2y`, `x,y ∈ {0,1}`, 12 bonds built exactly as in §2c
  (three per site, `+a1 = (1,0)`, `+a2 = (0,1)`, `+a2−a1 = (−1,1)`, coordinates mod 2). Print the
  bond list.
* Basis: **X-eigenbasis for bonds** (bit 1 ⇔ `X_b = −1`) and fermion occupation numbers
  (`n_sun ∈ {1,2}` spin species; Jordan–Wigner order: all spin-up modes, then all spin-down modes).
  In this basis `X_b`, `p_i`, `Q_i` are diagonal and `Z_b` flips bit `b` without sign.
* `H = Ham_t * sum_b Z_b * sum_σ (c^dag_iσ c_jσ + h.c.) − Ham_h * sum_b X_b`, JW sign
  `(−1)^{# occupied modes strictly between the two modes}`.
* Sectors: `(N_up, N_dn, Q_1..Q_4)`; all of them are conserved. Constrained = only `Q_i = +1 ∀ i`.
* Modes:
  * `--finite-T`: dense `numpy.linalg.eigh` per block; thermal averages
    `<O> = sum_n e^{-β E_n} <n|O|n> / Z` for the diagonal observables `X`, `Parity`, `Gauss`, `Part`,
    `Double` (via `|v|^2` weights), plus `Energy = <H>` and `Kin = Energy + Ham_h * <sum_b X_b>`.
    Grand canonical, no chemical potential (all particle-number sectors).
  * `--ground-state`: `scipy.sparse.linalg.eigsh(H, k=1, which='SA')` in the sector
    `N_up = N_dn = 2` (half filling, `n_sun=2`), either over all Q-sectors (unconstrained) or only
    `Q = +1` (constrained); report the same observables from the ground-state vector.
  * Flags: `--nsun {1,2} --beta --h --t --constrained`.
* Output normalisations must match §3a exactly (`Kin`, `Energy` total; `X`, `Parity`, `Gauss`,
  `Part`, `Double` per bond/site).
* Self-checks inside the script: Hermiticity of every block; `[H, Q_i] = 0` on a random vector for
  the full Hamiltonian at n_sun = 1; for `h → large` (`h = 50`, β = 2) `<X> → 1`.
* Runtime target: all `n_sun = 1` finite-T runs and the `n_sun = 2` ground-state runs together
  in < 5 minutes. The `n_sun = 2` **finite-T** constrained run needs one 18432×18432 block
  (≈ 3 GB RAM, several minutes); implement it but keep it optional (`--allow-big`).

**Commit + push:** `Z2_Gauge_Tri: exact-diagonalization reference script for the 2x2 triangular cluster`

### Step 5 — Gauss-law constraint (projector at slice Ltrot)

All edits in `Hamiltonian_Z2_Gauge_Tri_smod.F90` unless stated.

1. **Checks in `Ham_Set`** when `Constraint = .true.` (use
   `Use QMC_runtime_var, only: get_Global_tau_moves, get_Global_moves, get_Langevin, get_HMC, get_Sequential_MALA, get_Global_tau_MALA_moves, get_Global_MALA_moves`):
   abort unless `get_Global_tau_moves()` is `.true.`; abort if any of
   Global_moves / Langevin / HMC / Sequential_MALA / Global_tau_MALA / Global_MALA is on
   (they would treat the type-3 θ fields as continuous fields). If `N_theta_moves < 0` set it to
   `10*Latt%N`. If `Constraint = .false.` and `get_Global_tau_moves()` is `.true.`, just let
   `Overide_global_tau_sampling_parameters` set `N_Global_tau = 0`.
2. **θ operators in `Ham_V`** (for `I = 1..Latt%N`, `nc = N_bonds + I`, `nf = 1`):
   ```fortran
   Call Op_make(Op_V(nc,nf), 1)
   Op_V(nc,nf)%P(1)   = I
   Op_V(nc,nf)%O(1,1) = cmplx(1.d0, 0.d0, kind(0.d0))
   Op_V(nc,nf)%alpha  = cmplx(0.d0, 0.d0, kind(0.d0))
   Op_V(nc,nf)%g      = cmplx(0.d0, 0.d0, kind(0.d0))
   Op_V(nc,nf)%type   = 3
   allocate(Op_V(nc,nf)%g_t(Ltrot))
   Op_V(nc,nf)%g_t        = cmplx(0.d0, 0.d0, kind(0.d0))
   Op_V(nc,nf)%g_t(Ltrot) = cmplx(0.d0, pi,   kind(0.d0))     ! pi from Natural_Constants
   Call Op_set(Op_V(nc,nf))
   ```
3. **`Hamiltonian_set_nsigma`:** θ fields `= cmplx(0.d0,0.d0)` on all slices (they are never changed
   on slices `≠ Ltrot`; their value there is irrelevant because `g_t = 0`).
4. **`Overide_global_tau_sampling_parameters(Nt_sequential_start, Nt_sequential_end, N_Global_tau, N_Global_tau_MALA)`:**
   `Nt_sequential_start = 1`, `Nt_sequential_end = N_bonds`,
   `N_Global_tau = merge(N_theta_moves, 0, Constraint)`, `N_Global_tau_MALA = 0`.
5. **Twist helpers.** `theta(I) = nint(real(nsigma%f(N_bonds+I, Ltrot)))` and
   `s_eff(nb, nt) = nsigma%i(nb,nt) * (−1)^(theta(I1)+theta(I2))` **iff**
   `Constraint .and. .not. Projector .and. nt == Ltrot`, else `nsigma%i(nb,nt)`.
   Use `s_eff` in `S0` for every link that involves slice `Ltrot` on its lower side, i.e. the wrap
   link `(Ltrot,1)` in finite T: flipping `s_b(Ltrot)` changes the product `s_eff_b(Ltrot)*s_b(1)`
   and the product `s_b(Ltrot−1)*s_b(Ltrot)` (the latter **without** twist); flipping `s_b(1)` changes
   `s_eff_b(Ltrot)*s_b(1)` and `s_b(1)*s_b(2)`. `x_est` and the `Kin`/`Flux` observables already go
   through `s_eff` (Step 3).
6. **`Global_move_tau(T0_Proposal_ratio, S0_ratio, Flip_list, Flip_length, Flip_value, ntau)`:**
   * If `.not. Constraint .or. ntau /= Ltrot`: `Flip_length = 0`, `T0_Proposal_ratio = 0`,
     `S0_ratio = 1`, return (the core then skips the move; see `Wrapgr_mod.F90:531`).
   * Else pick `I = nranf(Latt%N)`, `n = N_bonds + I`, `Flip_length = 1`, `Flip_list(1) = n`,
     `Flip_value(1) = cmplx(1.d0 − real(nsigma%f(n,ntau)), 0.d0, kind(0.d0))`,
     `T0_Proposal_ratio = 1` (symmetric proposal).
   * `S0_ratio`: projective → `1`. Finite T → `prod_{nb in Star(I)} DW_Ising_tau( s_eff_b(Ltrot) * s_b(1) )`
     evaluated with the **current** (pre-flip) θ (flipping θ_I negates every one of those six products,
     ratio `exp(−2 J x) = DW(x)`).
7. Print in `info`: `Constraint`, insertion slice `Ltrot`, `N_theta_moves`, and in finite T the
   warning "theta moves mix slowly when Dtau*Ham_h < 0.05".

**Debug checks before committing** (do them, do not commit their outputs):
* `Constraint = .true.` with `N_theta_moves = 0` must reproduce the unconstrained results within errors
  (θ ≡ 0 ⇒ projector term with θ = 0 only, i.e. the unconstrained weight).
* `Theta` should fluctuate (`Theta_flips > 0`) in projective runs at any h and in finite-T runs with
  `Dtau*Ham_h ≥ 0.1`.

**Commit + push:** `Z2_Gauge_Tri: Gauss-law projector Q_i=+1 via theta fields on time slice Ltrot`

### Step 6 — Benchmark against ED (see §3 for the exact protocol)

Run the benchmark in §3, write the results into `testsuite/Z2_Gauge_Tri/BENCHMARK.md` (tables: ED
value, QMC value ± error for each Δτ, Δτ→0 extrapolation, deviation in σ), and commit the
`parameters` files used (one directory per run under `testsuite/Z2_Gauge_Tri/runs/<name>/parameters`,
**no** bin files).

**Commit + push:** `Z2_Gauge_Tri: ED benchmark of unconstrained and constrained model on 2x2 cluster`

If anything fails, debug (see §4), fix, and commit each fix separately with a message of the form
`Z2_Gauge_Tri: fix <what>` before re-running the benchmark.

### Step 7 — Example input and short documentation

1. `Scripts_and_Parameters_files/Z2_Gauge_Tri/parameters`: production-style example (6×6, projective,
   Θ = 2L as in the paper, Dtau = 0.1, h = 0.3, `Constraint = .true.`, `Global_tau_moves = .T.`,
   `Symm = .F.`, `Checkerboard = .F.`, `Ltau = 1`) — copy `Scripts_and_Parameters_files/Start/parameters`
   and adapt; also copy `Scripts_and_Parameters_files/Start/seeds` if the run needs it.
2. `testsuite/Z2_Gauge_Tri/README.md`: what the model is, how θ / the constraint is implemented
   (copy §0.3 in condensed form), required QMC flags, the finite-T mixing caveat, how to run the ED
   script and the benchmark.

**Commit + push:** `Z2_Gauge_Tri: example parameters and documentation`

---

## 3. Benchmark protocol (the concrete test)

Cluster: triangular 2×2 (`L1 = L2 = 2`, 4 sites, 12 bonds, PBC), `Ham_t = 1`, `Ham_chem = 0`.
Common QMC settings: `Symm = .F.`, `Checkerboard = .F.`, `Nwrap = 10`, `Ltau = 0`,
`NSweep = 2000`, `NBin = 50` (increase if error bars are larger than 0.5 % of the value),
`Global_tau_moves = .T.` for constrained runs (`.F.` otherwise). Each QMC run on this cluster takes
seconds to a few minutes; the whole benchmark must fit in ~20 minutes of wall time.

Run every QMC parameter set at `Dtau ∈ {0.1, 0.075, 0.05}` and extrapolate
`O(Δτ) = O_0 + a Δτ + b Δτ²` (weighted least squares; also report the fit `O_0 + b Δτ²` — they must
agree). Analyse bins with `$ALF_DIR/Analysis/ana.out *` in the run directory; scalars are in
`*_scalJ`.

| ID | mode | N_SUN | β / Θ | h | Constraint | ED call |
|---|---|---|---|---|---|---|
| A1 | finite T | 1 | β = 2 | 2.0 | .F. | `--finite-T --nsun 1 --beta 2 --h 2` |
| A2 | finite T | 1 | β = 2 | 2.0 | .T. | `--finite-T --nsun 1 --beta 2 --h 2 --constrained` |
| B1 | projective | 2 | Θ = 10 | 0.5 | .F. | `--ground-state --h 0.5` |
| B2 | projective | 2 | Θ = 10 | 0.5 | .T. | `--ground-state --h 0.5 --constrained` |
| B3 | projective | 2 | Θ = 10 | 2.0 | .T. | `--ground-state --h 2 --constrained` |
| C1 (optional, `--allow-big`) | finite T | 2 | β = 2 | 2.0 | .T. | `--finite-T --nsun 2 --beta 2 --h 2 --constrained --allow-big` |

(For projective runs `Beta` is the measurement window length; use `Beta = 1`, so `Ltrot = (1+2*10)/Dtau`.)
N_SUN = 1 runs have a sign problem; ALF reweights it — report the average sign. They are used
because their finite-T ED is cheap and they exercise exactly the same code paths.

Quantities compared: `Energy`, `Kin`, `X`, `Parity`, `Part` (and `Double` for N_SUN = 2; `Gauss` is
reported but only required to agree within its — possibly large — error bar).

**Pass criteria:**
1. For every row and quantity: `|O_0(QMC) − O(ED)| ≤ 3σ` of the extrapolated value.
2. Constrained rows: `Gauss` consistent with 1; `Parity` clearly different from the corresponding
   unconstrained row (A1 vs A2, B1 vs B2) — otherwise the projector is not acting.
3. Constrained rows: `Theta_flips > 0` (θ actually sampled). In A2 at Dtau = 0.05 (`Δτ h = 0.1`) the
   flip rate may be low; if fewer than ~100 θ flips occur in the whole run, increase `NSweep` and
   say so in BENCHMARK.md.
4. `info`: Green/phase precision ≲ 1e-8; N_SUN = 2 runs have average sign exactly 1.
5. Projective: rerun B2 at Θ = 5 to show Θ-convergence (energies equal within errors).

---

## 4. Debugging hints (if the benchmark fails)

* Unconstrained wrong → compare `X` first (pure bosonic estimator + S0), then `Kin`. Check bond
  list against the ED script's printed list, the sign of the hopping (`exp(−Δτ t s K)`), and that
  `S0` uses `DW(+1)=tanh` for aligned spins.
* Constrained wrong but `N_theta_moves = 0` matches unconstrained → error in θ handling:
  (i) θ operators not last / `Nt_sequential_end` wrong; (ii) `g_t` allocated after `Op_set`;
  (iii) twist sign missing in `S0` or in `Global_move_tau`'s `S0_ratio` (finite T only);
  (iv) `s_eff` not used in `Kin` on slice `Ltrot` (finite T only); (v) in projective mode a twist was
  applied although it must not be.
* Precision of Green function bad only with constraint → `Nwrap` too large is unlikely to be the
  cause; check that `g_t(Ltrot) = iπ` exactly (not `π`), so that `exp(iπ) = −1`.

---

## 5. Out of scope / follow-ups (do not implement now)

* Better θ moves for finite T at small `Δτ h` (e.g. combining a θ flip with moving existing kinks of
  the six star bonds into the twisted link; a whole-configuration `Global_move` with full
  determinant recomputation would be needed).
* Global world-line flips of single bonds in finite T.
* Larger-scale physics runs reproducing the paper's figures.
