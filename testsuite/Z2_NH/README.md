# Z2_NH projector runs and verification

`Z2_NH` implements two independent Pauli spins on each nearest-neighbor bond of the periodic square or triangular lattice. The [model and derivation](../../Z2_non_hermitian_PLAN.md#physics-contract) specify the field order, open-time weights and midpoint insertions. The [ALF submodule](../../Prog/Hamiltonians/Hamiltonian_Z2_NH_smod.F90) selects a real dense projector. Ordinary ALF operators keep their Hermiticity checks.

## Run on a compute host

Use a space-free working path for the ALF build, such as a symbolic link. In Bash from the repository root, choose `Square` or `Triangular` and use a fresh output directory.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
source ./configure.sh GNU noMPI
make -j6 all
lattice=Triangular
run=$(mktemp -d)
cp "Scripts_and_Parameters_files/Z2_NH/$lattice/parameters" Scripts_and_Parameters_files/Start/seeds "$run/"
(cd "$run" && "$ALF_DIR/Prog/ALF.out" && "$ALF_DIR/Analysis/ana.out" Ener_scal Kin_scal X_scal Density_scal)
```

The two-bin examples check the installation. For estimates, increase NBin and NSweep, discard warm-up with N_skip, and choose N_rebin from the autocorrelation time. In MPI mode use independent chains and a seed per rank. To resume, run ALF's `out_to_in.sh` in the directory of the run and start ALF again, as for every other model. The run stops if geometry, filling or slice count differ from the record in `confout_z2.meta`, which stays in place. To continue in a new directory copy this file together with the `confin_<rank>` files. Without it the run starts, but the dimensions are not checked and `info` says so. For an in-place continuation, keep `Z2_NH_run.meta` with the bins. It checks geometry, filling, both fields, hopping, time step, projection and window lengths, splitting and Ltau before appending. Run the restart script once before each continuation. The text output file set must be complete. Check bin counts separately after any interruption. A pre-existing data.h5 is treated as existing output even if startup was interrupted. If the bins predate this record, start in a fresh directory. A compatible configuration can still be used to initialize a new directory, with a new warm-up if parameters change.

To run several parameter sets in one job, for example a scan in h, configure ALF with `PARALLEL_PARAMS`. The run directory holds `seeds`, a `parameters` file with `mpi_per_parameter_set` in `&VAR_TEMP`, and one directory `Temp_<n>` with a complete `parameters` file for each set. The number of MPI ranks is the number of sets times `mpi_per_parameter_set`. Each set writes its output and its `confout_z2.meta` to `Temp_<n>`. Restart with `out_to_in_temper.sh` from `Scripts_and_Parameters_files/Start_Tempering`. All parameter sets must start fresh together or restart together because the seed distribution spans all ranks. Parallel tempering is not supported.

| Setting | Meaning |
|---|---|
| GaugeScreen | In `&VAR_Z2_NH`, the default `.true.` tests the local gauge factor before computing the fermion determinant. Use `.false.` to reproduce the original joint Metropolis rule. |
| Symm | In `&VAR_Z2_NH`, as in ALF's Trotter decomposition. The default `.true.` builds each hopping slice as the symmetric product of bond exponentials, `.false.` as the asymmetric one. See [bond splitting](#bond-splitting-of-the-hopping-slice). Files written before this option existed contain `Symm=.false.`, which was then mandatory. Change them to `.true.`, or they now select the asymmetric product. |
| FullExponential | In `&VAR_Z2_NH`. The default `.false.` uses the bond product. `.true.` exponentiates the whole hopping and ignores Symm. Use it as a reference and to continue data taken before the bond splitting. Its cost per sweep grows as N⁴ instead of N³. |
| Ham_g | Hopping amplitude. Omit it for unit hopping. |
| Ham_h_gt, Ham_h_lt | Positive transverse fields h^> and h^< in hopping units, default 1. See [separate transverse fields](#separate-transverse-fields). They replace the former single `Ham_h`. Set both to the old value to reproduce earlier runs. |
| L1, L2 | Both ≥2. Length-two directions retain parallel links, each with its own pair of fields. |
| N_part | Required particle count per spin between zero and N. The first N_part sites are doubly occupied in both trial states, with each link spin in +X. This fixes every Gauss eigenvalue to +1. |
| Nwrap | In `&VAR_QMC`, number of slices after which the propagated W is rebuilt from scratch, default 10. See [orbital stabilization](#orbital-stabilization). |
| Dtau, Theta | Positive step and projection length per side. Theta/Dtau must be integral. The total evolution is 2 Theta + Beta, with one midpoint measurement per sweep. |
| Beta | Measurement window between the two projections, default 0. Beta/Dtau must be an even integer. It is the longest time of the [time-displaced observables](#time-displaced-observables). Equal-time observables stay at the midpoint and are then projected by Theta + Beta/2. |
| Projector, N_SUN | Use T, 2. Keep Sequential enabled and generic update schemes disabled. |
| Ltau | In `&VAR_QMC`. 1 measures the time-displaced observables once per sweep and requires Beta > 0 and `FullExponential=.false.`. 0 switches them off. |
| Ener, Density | Total energy and density per site. The sign is +1. |
| Kin | Total hopping energies of the terms with Z^> and with Z^<, in this order. |
| X | Means of X^> and of X^< over the bonds, in this order. |
| Spin, Pair, DensityDensity | Equal-time spin, on-site pair and full density correlations at every real-space displacement. |
| W, Gauss, RelativeZ | Elementary loops of Z^> and of Z^<, local Gauss insertion and the mean product of the two bond fields. |
| GreenGtTau, GreenLtTau, PairTau | Time-displaced nearest-neighbor propagators, only for Ltau=1. |
| SpinLocTau | Time-displaced local spin correlation, only for Ltau=1. |
| WW | Triangular lattice only. Full equal-time real-space correlations of the loops in W. See [component order and normalization](../Z2/README.md#bond-and-plaquette-products). |

See the [shared midpoint measurements](../Z2/README.md#midpoint-observables) for definitions, component order and exact finite-step checks. For text output, run `"$ALF_DIR/Analysis/ana.out" Spin_scal Pair_scal DensityDensity_scal W_scal Gauss_scal RelativeZ_scal` in the output directory, plus `WW_scal` on the triangular lattice.

Each sweep visits every directed field at each time slice in sequence. It proposes a single sign flip with probability 1/2 at each visit. Sampling requires **h^> > 0 and h^< > 0** because a single flip cannot connect the allowed static histories at h=0. At small positive h, track midpoint signs and compare independent starts to detect freezing. The exact fixed-history evaluator still accepts h=0.

For positive h each sweep stores QR-stabilized left suffixes and advances a rolling right prefix. A local proposal that passes the gauge test obtains the determinant ratio from a [low-rank update](#local-updates-with-the-bond-product), or with `FullExponential` from one new exponential and the small overlap determinant. Common triangular factors cancel in the ratio. The midpoint is rebuilt from the accepted slices after the scan. Check equilibration independently, especially for small h and long projections. Localized trial states can break translation symmetry at finite Theta. Check trial overlap, convergence with Theta and the Dtau extrapolation before making ground-state claims.

## Separate transverse fields

Every bond b = (i,j), with j the neighbor of i along a1, a2 or a2−a1, carries two independent Pauli fields, each with its own dynamics:

    H = g Σ_b,σ ( Z_b^> c†_iσ c_jσ + Z_b^< c†_jσ c_iσ ) − h^> Σ_b X_b^> − h^< Σ_b X_b^<

* `Ham_h_gt` is h^>. It flips Z^>, the odd rows of the field array. `Ham_h_lt` is h^< and flips Z^<, the even rows.
* The Gauss law, the trial state and the positive weight det² do not depend on the two values. Both must be positive, because a single flip cannot change a field that is constant in time.
* Exchanging the two fields on every bond gives S H(h^>,h^<) S⁻¹ = H(h^<,h^>)†. An inversion of the lattice also exchanges them. Hence (h^>,h^<) and (h^<,h^>) have the same energy and exchanged components in `Kin`, `X` and `W`, up to the bond-order error of `Symm=.false.`. For h^> ≠ h^< inversion is broken, and quantities odd under the exchange, such as the difference of the two directed hops on a bond, can be nonzero.

### Observables of each field

| File | Components |
|---|---|
| Kin_scal | Kin^> = g Σ_b,σ ⟨Z_b^> c†_iσ c_jσ⟩ and Kin^< = g Σ_b,σ ⟨Z_b^< c†_jσ c_iσ⟩, totals over the lattice |
| X_scal | ⟨X^>⟩ and ⟨X^<⟩, each (1/Nb) Σ_b ⟨X_b⟩ |
| W_scal, square | W^>, W^< |
| W_scal, triangular | up W^>, up W^<, down W^>, down W^< |
| WW_scal, triangular only | (1/N) Σ_i ⟨W_a(i) W_b(i+r)⟩ for all pairs a, b of these loops |

* W^s is the product of Z^s over the bonds of an elementary loop, the same field s on every bond. It is gauge invariant because a gauge transformation at a site flips Z^> and Z^< on all its bonds. Use the up and down triangles separately: a pattern with opposite signs on them cancels in their mean.
* The square lattice has no WW. Its π-flux state has W = −1 on every plaquette and breaks no symmetry, so ⟨W⟩ shows it. On the triangular lattice the up and down triangles have opposite signs. At half filling the two such patterns are degenerate and average to zero in ⟨W⟩, so only WW can show this order.
* The energy is `Ener` = Kin^> + Kin^< − Nb (h^> ⟨X^>⟩ + h^< ⟨X^<⟩).
* With `Symm=.false.` the bond order makes Kin^> and Kin^< differ at order Dtau even for h^> = h^<. `Symm=.true.` keeps them equal.
* Earlier versions wrote one component in `Kin_scal`, the sum of the two, and also `Bond_scal` and `BondBond_scal`. Start in a new directory instead of continuing such output. The files above also replace `Trans_scal`, `Flux_scal` and `FluxFlux_scal` of earlier versions. `Flux` contained the loops of the hopping signs in one direction of circulation, which mix Z^> and Z^<. The new loops cannot be computed from it. The mean `Trans` equals −Nb (h^> ⟨X^>⟩ + h^< ⟨X^<⟩).

## Time-displaced observables

With `Ltau=1` and a window `Beta`, every sweep measures for each bond (i,j), with j the neighbor of i along a1, a2 or a2−a1, and τ = 0, Δτ, …, Beta

| File | Forward, i → j | Backward, j → i |
|---|---|---|
| GreenGtTau_scal | ⟨c_j(τ) Z^>_ij(0) c†_i(0)⟩ | ⟨c_i(τ) Z^>_ij(0) c†_j(0)⟩ |
| GreenLtTau_scal | ⟨c_j(τ) Z^<_ij(0) c†_i(0)⟩ | ⟨c_i(τ) Z^<_ij(0) c†_j(0)⟩ |
| PairTau_scal | ⟨b_j(τ) b†_i(0)⟩ | ⟨b_i(τ) b†_j(0)⟩ |

with b_i the on-site pair of both spins. Fermion propagators are per spin. These three are averaged over the bonds of one direction. Forward and backward use the same field on the bond.

The same sweep also measures the local spin correlation

    SpinLocTau_scal:  S_loc(τ) = (1/N) Σ_i ⟨S^z_i(τ) S^z_i(0)⟩,   S^z_i = (n_i↑ − n_i↓)/2


* **Order of the components.** `SpinLocTau_scal` has the Beta/Dtau + 1 times τ = 0, Δτ, …, Beta. The other files have blocks of Beta/Dtau + 1 times: a1 forward, a1 backward, a2 forward, and so on. The `_scal_info` file lists them. For Nτ = Beta/Dtau and direction d = 1, 2, 3 the component is 1 + τ/Δτ + (Nτ+1)(2(d−1) + u) with u = 0 forward, 1 backward.
* **Time origin.** Time zero lies at Theta, in the middle of the transverse transfer between two slices, and the last time at Theta + Beta. Both are at least Theta away from the trial states. The window lengthens the history, so the sweep costs more by the factor 1 + Beta/(2 Theta).
* **Estimator.** The bond field at time zero enters through its conditional mean, as in the equal-time observables. The propagator is the time-displaced Green function G(τ,0) of the fixed history, and the pair propagator is its square. Both spins see the same history, so ⟨S^z⟩ vanishes in each one and Wick's theorem gives S_loc(τ) = (1/2N) Σ_i ⟨c_i(τ) c†_i(0)⟩ ⟨c†_i(τ) c_i(0)⟩, with one spin in each factor. No disconnected part has to be subtracted.
* **Gauge charges.** Z_ij c†_i creates a state with Gauss eigenvalue −1 at site j until c_j(τ) removes it. The decay therefore gives the lowest energy with one more fermion and a static charge at j, relative to the ground state. The pair and the spin are gauge neutral. For long τ, S_loc decays with the lowest triplet excitation that S^z_i creates, of any momentum.
* **Check at τ = 0.** In the ground state −2 (GreenGtTau forward + GreenLtTau backward) equals the mean hop of one direction, (1/N) Σ_i Σ_σ ⟨Z^> c†_iσ c_jσ + Z^< c†_jσ c_iσ⟩. `Pair` at the displacement +a equals PairTau backward, at −a forward. The two differ when h^> ≠ h^<. SpinLocTau equals `Spin` at zero displacement.
* **Symmetry.** Inversion exchanges the fields and the orientations. GreenGtTau forward at (h^>,h^<) equals GreenLtTau backward at (h^<,h^>), up to the error of the bond order. SpinLocTau is the same for both.
* **Heavy tails.** PairTau and SpinLocTau are quadratic in the Green function and have the same rare large values as `Pair` and `Spin`. The fermion propagators are linear in it.

G(τ,0) = B(τ) ⋯ B(1) G(0) would collect growing occupied components from rounding. Every equal-time G(t) is a projector with G(t) G(t,0) = G(t,0), so the code multiplies by G(t), built from freshly orthogonalized orbitals, every `Nwrap` slices. This removes the components without an approximation. The second factor of S_loc, (1 − G(0)) B(1)⁻¹ ⋯ B(τ)⁻¹, collects growing empty components instead and is multiplied by 1 − G(t). `info` reports the size of both corrections as Precision tau.

`test_displaced` enumerates all four-slice histories on a chain and on a loop with a flux, against `displaced_reference.py`, which evolves the many-body state without determinants. It also compares 70 slices with quadruple precision. `chains.py` repeats the comparison for complete Monte Carlo runs on the 2×2 square.

## Orbital stabilization

With the bond product the sampler propagates W = R (Lᵀ B R)⁻¹ Lᵀ through the
slices, like ALF wraps its Green function. L and R are the occupied orbitals
from later and earlier slices. Moving on by one slice gives

    W(t+1) = B(t) W(t) B(t+1)⁻¹

because R(t+1) = B(t) R(t) and L(t)ᵀ = L(t+1)ᵀ B(t+1). B and its inverse act
through their bond factors, so this costs O(N Nb). Every `Nwrap` slices the
sampler orthogonalizes L and R by QR and rebuilds W from them. No term is
dropped, so `Nwrap` affects rounding only. W does not depend on the scale of L
and R, and only changes of log|det| enter the acceptance.

`info` lists the deviation of the propagated W from each rebuilt one as
Precision Green, including a final check after the last slice. Check it when
changing Dtau, the lattice or the couplings, and reduce `Nwrap` if the maximum
is not small. As a guide keep Nwrap·Dtau at about one or below. For Δτ = 0.1 and
g = h = 1 at half filling the maximum was below 1e-10 with `Nwrap=10` and below
1e-9 with `Nwrap=20` on square and triangular lattices up to L = 12.

`FullExponential` does not propagate W. It orthogonalizes after every slice and
ignores `Nwrap`. The setting `OrbitalQRInterval` no longer exists. Delete it from
existing parameter files, otherwise the run stops at start-up.

See [initial gauge histories](../Z2/README.md#initial-gauge-histories) for
seed handling and restarts. The [square](../../Scripts_and_Parameters_files/Z2_NH/Square/parameters)
and [triangular](../../Scripts_and_Parameters_files/Z2_NH/Triangular/parameters)
examples are installation checks. For half-filled size scans use square
L = 8, 12, 16 (optionally 20) and triangular L = 6, 12, 18. Verify Θ per
side separately for each field and size. Initializing successfully at
Θ = 20, 30 or 40 does not establish convergence.

### Local acceptance

Let Δk be the change in the number of mismatched open-time links. For a flip at (a,t), add +1 for each equal neighbor and −1 for each opposite neighbor on the same line. Endpoints have just one neighbor. Set b = tanh(h Dtau)^Δk with the h of the flipped field and f = Wf_new/Wf_old.

* With screening, draw one uniform u. Reject immediately if u ≥ min(1,b). Otherwise compute f and accept if u/min(1,b) < min(1,f). The code uses logarithms throughout.
* Without screening, accept with probability min(1,b f).

The screened probability is min(1,b) min(1,f). Each factor divided by its reverse gives its own weight ratio, so each local move satisfies detailed balance with the original weight. Zero fermion weight always rejects. A sequence of stationary moves preserves this distribution. Opposing factors can reduce acceptance and change autocorrelations and fixed-seed trajectories. Keep `GaugeScreen` fixed across restarts for trajectory comparisons.

## Reproduce the checks

After building as above, use CMake and Python with NumPy and SciPy on the compute host. The last command requires a new directory and launches up to eight processes.

```bash
build=$(mktemp -d)
cmake -S testsuite -B "$build"
cmake --build "$build" -j6
ctest --test-dir "$build" --output-on-failure
python3 testsuite/Z2_NH/reference.py --all --driver "$build/Z2_NH/history_driver"
python3 testsuite/Z2_NH/pair_reference.py --free-check
python3 testsuite/Z2_NH/split_reference.py
python3 testsuite/Z2_NH/displaced_reference.py
python3 testsuite/Z2_NH/chains.py "$build/chains"
```

The deterministic tests cover isolated cycles, square and triangular geometries, full midpoint Green functions, the open-time transfer, detailed balance of each local kernel, stationarity of the ordered sweep, random draw counts and restarts. The independent reference also enumerates static histories on a periodic 2×2 square. The chain comparison uses h=0.55 on both lattices and checks the decoupled limit on the triangular lattice. See the [midpoint tests](../Z2/README.md#reproducing-the-checks) for the shared correlation functions.

## Slice exponential

This section applies to `FullExponential=.true.`. Each Taylor product uses nonzero entries in each column of the scaled kinetic generator after summing parallel bonds. The dense fallback handles columns with more than six entries. The calculation retains the full exponential and dense squaring. See [CPU settings](../Z2/README.md#cpu-workers-for-both-projector-models) for OpenMP and BLAS options.

## Bond splitting of the hopping slice

The slice exp(−Δτ K) is replaced by an ordered product over the bonds b = 1…Nb, in the order of the bond table (site by site, then by direction):

    Symm=.true.    B = F_1 F_2 ... F_Nb F_Nb ... F_2 F_1,   F_b = exp(-Dtau K_b / 2)
    Symm=.false.   B = F_1 F_2 ... F_Nb,                    F_b = exp(-Dtau K_b)

K_b holds both directed hops of bond b and couples only its two sites. Its square is g² z_> z_< times the identity, so F_b is a 2×2 block in closed form. With θ = Δτ g/2 or Δτ g it is

    equal signs      [ cosh θ, -z_> sinh θ ; -z_< sinh θ, cosh θ ]
    opposite signs   [ cos θ,  -z_> sin θ  ; -z_< sin θ,  cos θ  ]

The product with the transverse field is the same symmetric step for both settings.

### Discretization error

| | Symm=.true. | Symm=.false. |
|---|---|---|
| Error per slice | Δτ³ | Δτ² |
| Energy, kinetic energy, density correlations at fixed Θ | Δτ² | Δτ² for h^> = h^<, otherwise Δτ |
| Quantities odd under exchange of the two fields, such as the difference of the two directed hops on a bond | Δτ² | Δτ |
| Rank of a single flip | ≤ 4 | ≤ 2 |

* The error of the symmetric product has the order of the transverse-field splitting. The argument only uses that the product is a palindrome, not that H is Hermitian.
* Let c be the coefficient of Δτ in an observable for the asymmetric product. Reversing the bond order changes the sign of c. Exchanging the two fields on every bond while reading the projection backwards also reverses the bond order. Hence c vanishes for observables even under this exchange and survives for odd ones. For those, the asymmetric product needs an extrapolation linear in Δτ. The exchange also swaps h^> and h^<. For different values it only relates c at (h^>,h^<) to −c at (h^<,h^>), so even observables have an error of order Δτ too. Use `Symm=.true.` there.
* The coefficients differ between the two products and the full exponential. Extrapolate each setting separately and never combine their data at finite Δτ.
* Both products preserve the Gauss sector and the positive weight det² exactly, because conjugation by a star flip acts on every factor separately.
* The order of the bonds breaks lattice symmetries at the order of the discretization error.

### Local updates with the bond product

A field enters the slice once (asymmetric) or twice (symmetric). A flip changes B by U D Vᵀ of rank r = 2 or 4. The sampler keeps W = R (Lᵀ B R)⁻¹ Lᵀ for the current slice, where L and R are the orthonormal bases from later and earlier slices. The determinant ratio is det(1 + D Vᵀ W U), an r×r determinant. After acceptance the Woodbury formula updates W. Both steps cost of order N², and no term is truncated. Building U and V costs O(r Nb).

W is carried to the next slice and rebuilt every `Nwrap` slices, see [orbital stabilization](#orbital-stabilization).

### Checks

* `test_split` compares both products with separately exponentiated bonds, verifies the order of the error per slice, and compares ratios, the updated W and the wrapped W with direct evaluation at zero, half and full filling.
* `test_cycles` enumerates all two-slice histories. Its anchors, with the hopping energy and X of each field, come from `split_reference.py`, which evolves the many-body state on the full gauge-field space without determinants.
* `test_balance` replays a cached sweep against full rebuilds for every splitting, screening mode and `Nwrap` from 1 to 5.
* `smoke.py` checks the default, the restarts and that the three settings differ.
* `chains.py` compares Monte Carlo runs on a 2×2 square with `split_reference.py` for both products, including `Kin`, `X`, `W` and `RelativeZ` at h^> ≠ h^<. `../Z2/measure_chains.py` checks `WW` on a 2×2 triangular lattice at h^> = h^<.

### Why the fixed-rank exponential update was excluded

For a fixed degree-m polynomial, telescoping powers across a rank-one change gives a difference of rank at most m. The current exponential chooses its degree separately for each generator and then squares as needed. A single sign flip can change the degree, leaving a term outside the telescoping identity.

One 6×6 triangular example gave degree 12 before the flip and 11 after, each followed by one squaring. The resulting difference of the two squared polynomials had rank 36 in exact arithmetic. To reproduce, fill the signed adjacency A using NumPy default_rng(172), visiting sites x+6y in increasing order and directions (1,0), (0,1), (−1,1) in order with periodic boundaries. For each bond (i,j), assign A[i,j], A[j,i] from one choice([-1,1],size=2). Flip A[0,1] to obtain A'. Use generators A/10 and A'/10. Reducing the rational matrix p₁₂(A/20)² − p₁₁(A'/20)² modulo 1009 gives 36 pivots, proving full rank over the rationals. Here p is the Taylor polynomial of exp. This concerns exact rank, even when some singular values are numerically tiny.
