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
(cd "$run" && "$ALF_DIR/Prog/ALF.out" && "$ALF_DIR/Analysis/ana.out" Ener_scal Kin_scal Trans_scal Density_scal)
```

The two-bin examples check the installation. For estimates, increase NBin and NSweep, discard warm-up with N_skip, and choose N_rebin from the autocorrelation time. In MPI mode use independent chains and a seed per rank. To resume, copy each `confout_<rank>` to `confin_<rank>`, keeping the .h5 suffix when present. Also copy `confout_z2.meta` to `confin_z2.meta`. Use a fresh directory, matching geometry, filling and slice count. Keep couplings and time step identical for a continuation.

| Setting | Meaning |
|---|---|
| Worldline | In `&VAR_Z2_NH`, use `.false.` for sequential flips only at positive h. The default `.true.` also enables whole-line flips and the full refresh. At h=0 only the nonlocal moves run and `.false.` is rejected. |
| GaugeScreen | In `&VAR_Z2_NH`, the default `.true.` tests the local gauge factor before computing the fermion determinant. Use `.false.` to reproduce the original joint Metropolis rule. Independent of Worldline. |
| Ham_g, Ham_h | Omit `Ham_g` for unit hopping. Set `Ham_h` to the nonnegative transverse field in hopping units. |
| L1, L2 | Both ≥2. Length-two directions retain parallel links, each with its own pair of fields. |
| N_part | Required particle count per spin between zero and N. The first N_part sites are doubly occupied in both trial states, with each link spin in +X. This fixes every Gauss eigenvalue to +1. |
| Dtau, Theta | Positive step and projection length per side. Theta/Dtau must be integral. The total evolution is 2 Theta, with one midpoint measurement per sweep. |
| Projector, Symm, N_SUN, Nwrap, Ltau | Use T, F, 2, 1, 0. Keep Sequential enabled and generic update schemes disabled. No additional Beta window. |
| Ener, Kin, Trans, Density | Total energy, total hopping energy, total transverse energy and density per site. The sign is +1. |
| Spin, Pair, DensityDensity | Equal-time spin, on-site pair and full density correlations at every real-space displacement. |
| Flux, Gauss, RelativeZ | Oriented elementary fluxes, local Gauss insertion and the mean product of the two bond fields. |
| Bond, BondBond, FluxFlux | Directional hopping means and full equal-time real-space correlations of ordered bonds and oriented loops. See [component order and normalization](../Z2/README.md#bond-and-plaquette-products). |

See the [shared midpoint measurements](../Z2/README.md#midpoint-observables) for definitions, component order and exact finite-step checks. For text output, run `"$ALF_DIR/Analysis/ana.out" Spin_scal Pair_scal DensityDensity_scal Flux_scal Gauss_scal RelativeZ_scal Bond_scal BondBond_scal FluxFlux_scal` in the output directory.

With `Worldline=.true.` the model runs its own nonlocal proposals even with Global_moves and Global_tau_moves disabled. After the sequential scan, each directed field has a 50% chance of a proposed sign flip across all slices. Its opposite direction stays fixed. Once per sweep there is also a 50% chance of proposing a completely random history (constant in time at h=0). Each proposal undergoes a separate Metropolis test.

For positive h each sweep caches slice exponentials, QR-stabilized left suffixes and a rolling right prefix. A local proposal that passes the gauge test evaluates one new exponential and the small overlap determinant. Common triangular factors cancel in the ratio. The midpoint is rebuilt from the accepted slices before global moves. Whole-line proposals and the independent refresh use the complete reference calculation. Check equilibration independently, especially for small h and long projections. Localized trial states can break translation symmetry at finite Theta. Check trial overlap, convergence with Theta and the Dtau extrapolation before making ground-state claims.

### Whole-line acceptance

A sign reversal at every time slice of one directed bond preserves all adjacent-time products. The +X trial boundaries give equal amplitudes to either sign. For this Hamiltonian the log weight ratio is twice the difference in log absolute Slater determinants. The line scan still tests one proposal at a time against the last accepted configuration, including at h=0. No proposal is skipped based on a surrogate ratio.

For every attempted line, [the sampler](../../Prog/Z2_NH_sampling_mod.F90) calls `evaluate_history` on the entire proposed history. It assembles all kinetic matrices, computes the same full `slice_exp` as the local sweep, and calls `project` with QR after every slice by default. The current determinant comes from the same projector, either after the local sweep or from the last accepted history. The calculation uses every occupied orbital and retains every triangular determinant scale. The full midpoint Green function and weight are installed together on acceptance.

Set `LineQR=4` in `&VAR_Z2_NH` to request four-slice blocks for lines. The default is 1. Both sides of the Metropolis ratio use the same interval. After any accepted grouped lines the sampler rebuilds the measurement and refresh weight with per-slice QR. Local sweeps retain `Nwrap=1`. See [the condition bound and CPU settings](../Z2/README.md#worldline-qr-interval) and the effective interval in `info`.

For a symmetric proposal from x to y, write D for the one-color determinant. Both the proposal probability and the gauge factor cancel. Use

    log(u) < min(0, 2 (log |D(y)| − log |D(x)|)).

Thus the forward and reverse fluxes for this individual move both equal the proposal probability times min(W(x), W(y)). The ordered composition preserves W. Subtracting the fermion logs directly avoids subtracting two potentially large identical gauge contributions. The independent refresh can change kinks and retains the gauge term. A zero determinant rejects, while a numerical failure stops the sweep.

This is Metropolis sampling of the specified finite-step projector weight. The common full matrix exponential uses a converged double-precision Taylor series with scaling and squaring. Its numerical precision and the underlying time discretization still apply. There is no separate line polynomial, approximate screening, acceptance tolerance or conditional change of evaluator.

### Local acceptance

Let Δk be the change in the number of mismatched open-time links. For a flip at (a,t), add +1 for each equal neighbor and −1 for each opposite neighbor on the same line. Endpoints have just one neighbor. Set b = tanh(h Dtau)^Δk and f = Wf_new/Wf_old.

* With screening, draw one uniform u. Reject immediately if u ≥ min(1,b). Otherwise compute f and accept if u/min(1,b) < min(1,f). The code uses logarithms throughout.
* Without screening, accept with probability min(1,b f).

The screened probability is min(1,b) min(1,f). Each factor divided by its reverse gives its own weight ratio, so each local move satisfies detailed balance with the original weight. Zero fermion weight always rejects. A sequence of stationary moves preserves this distribution. Opposing factors can reduce acceptance and change autocorrelations and fixed-seed trajectories. Keep both switches fixed across restarts for trajectory comparisons.

## Reproduce the checks

After building as above, use CMake and Python with NumPy and SciPy on the compute host. The last command requires a new directory and launches up to eight processes.

```bash
build=$(mktemp -d)
cmake -S testsuite -B "$build"
cmake --build "$build" -j6
ctest --test-dir "$build" --output-on-failure
python3 testsuite/Z2_NH/reference.py --all --driver "$build/Z2_NH/history_driver"
python3 testsuite/Z2_NH/pair_reference.py --free-check
python3 testsuite/Z2_NH/chains.py "$build/chains"
```

## Validation record

Melmac ran GNU Fortran 14.2.0, system LAPACK and BLAS, CMake 3.31.6, NumPy 2.2.4 and SciPy 1.15.3. Production code at `69ca2235` and analysis examples at `53a738a0` were tested against base `224d0aa1`. The development build used `GNU devel noMPI` with `-fno-fast-math` appended to ALF_FLAGS_PROG. A stock GNU build initially exposed an optimized-away NaN check. The Makefile now excludes `-ffast-math` for the four new numerical and Hamiltonian objects. Both builds passed after the fix.

| Check | Result |
|---|---|
| Base tests | 39/39 passed. Seeded Hubbard scalar files and checkpoints matched byte-for-byte in thermal and projector runs. |
| Serial development and stock builds | 45/45 each, including geometry, dense linear algebra, balance, cycle sums and integration. The updated serial example passes the analysis and restart check. |
| GNU MPI build | 43/43 and two-rank runs on both lattices. |
| GNU serial HDF5 1.14.6 build | 44/44 and matching uninterrupted versus restarted checkpoint datasets on both lattices using h5diff. |
| Independent fixed histories | 24/24 compared full G, log weight, density and energy components, including signed g, h=0, p=0 and p=N. |
| Longer projection smoke runs | Both 3×3 examples completed 60 slices with density 2/3. Two sweeps only. |

The serial-only tests account for the different test totals. For the isolated triangle and square, all 4,096 and 65,536 two-slice histories respectively agreed with many-body split propagation within 1e-10. Halving Dtau at fixed Theta reduced the error against continuous propagation by factors 3.995–4.000. The independent physical-sector triangle diagonalization gave a leading energy of −4.7041465563 and a real-part gap of 1.660016694. Two physical trial choices converged to the same leading-state energy components within 2e-6.

### Periodic 2×2 total energies

Each row uses four chains with 20 warm-up bins followed by 240 bins of 20 sweeps per chain. Errors use 96 independent-chain blocks of ten consecutive bins each. Estimated energy autocorrelation times used the initial positive lag sequence. The predeclared tolerance was five blocked standard errors for each of total, kinetic and transverse energies. All passed.

| Case | Exact finite-step value | Sample mean ± one standard error | Autocorrelation in bins |
|---|---:|---:|---:|
| Square, g=0.8, h=0.55 | −9.172941 | −9.242305 ± 0.044097 | 0.50 |
| Triangular, g=0.8, h=0.55 | −13.793973 | −13.744496 ± 0.054553 | 0.50 |
| Square, g=0.8, h=0 | −0.536488 | −0.536613 ± 0.014084 | 0.56 |
| Triangular, g=0, h=0.55 | −13.200000 | −13.144539 ± 0.054492 | 0.50 |

All rows use Theta=0.25. Positive-h cases use Dtau=0.25 and one particle per spin. The static square uses Dtau=0.125 and two particles per spin. Its reference sums all 65,536 static histories. The interacting positive-h references contract the symmetric basis of the two parallel spins entering each directed matrix element, keeping 6,561 square and 531,441 triangular gauge configurations. The production sampler keeps the spins independent. These checks validate finite projectors. Larger lattices, the strong-field limit and throughput scaling remain separate studies.

## Phase 1 cache verification and profile

On Melmac, the optimized serial build at `c378fd77` was compared with the pre-cache executable (production sources identical to `501c7663`). All 14 fixed-seed cases matched byte for byte in the four scalar output files, final field/RNG checkpoint and metadata. This checks sampled trajectories at output boundaries. The local log ratios are mathematically equivalent but evaluated in a different floating-point order, so equality for every possible seed is not guaranteed.

Each geometry used the following cases with g=0.8, Dtau=0.125 and seeds indexed from zero in Start/seeds. Times are single-thread elapsed seconds reported by ALF, with multiple independent runs on the host. The short runs check outputs, not equilibrium statistics.

| L | slices | p | h | sweeps × bins | seed index |
|---|---:|---:|---:|---|---:|
| 6 | 32 | 18 | .55 | 2 × 1 | 0 |
| 4 | 32 | 8 | .55 | 5 × 1 | 0 |
| 3 | 8 | 3 | 1.2 | 5 × 12 | 1 |
| 3 | 8 | 0 | .55 | 3 × 4 | 0 |
| 3 | 8 | 9 | .55 | 3 × 4 | 1 |
| 3 | 8 | 4 | 0 | 4 × 5 | 2 |
| 3 | 4 | 3 | .55 | 3 × 10 | 3 |

| 32-slice case | Original | Cached | Factor |
|---|---:|---:|---:|
| Triangular 6×6 | 33.057 | 2.087 | 15.84× |
| Square 6×6 | 22.397 | 1.408 | 15.90× |
| Triangular 4×4 | 5.883 | 0.378 | 15.58× |
| Square 4×4 | 4.007 | 0.253 | 15.84× |

Short histories gave noisy results (0.58–4.26× on 3×3). The h=0 path has no local proposals and receives no algorithmic acceleration.

Separate SYSTEM_CLOCK measurements on six 6×6 sweeps gave the following percentages of sweep time. Each row includes its callees. Minor variation comes from timing overhead and including the initial history evaluation. The triangular run matched its uninstrumented control in all four scalar files and the final checkpoint.

| Routine | Triangular | Square |
|---|---:|---:|
| slice_exp, local and full histories | 87.95 | 88.29 |
| project, full midpoint | 6.11 | 6.41 |
| slice_logdet | 3.75 | 3.63 |
| gauge_log_weight | 1.05 | 0.72 |
| assemble_kinetic | 0.70 | 0.59 |
| prefix and suffix updates | 0.10 | 0.15 |
| local candidate copy | 0.18 | 0.12 |
| RNG, local acceptance and counters combined | 0.06 | 0.06 |
| measurement and bin/checkpoint output | 0.08 | 0.09 |

On the triangle the Taylor multiply/divide alone used 63.83%, summation, finiteness and norm checks 14.36%, squaring 5.17% and exponential setup 3.51%. Full midpoint QR used 3.10% and propagation 2.53%. Whole-worldline attempts accounted for 49.89% of sweep time across routines. Their 624 proposals required 19,968 exponentials compared with 20,818 for local proposals.

## Phase 2 sparse multiplication

At `2af0b4f2` each Taylor product uses the nonzero entries in each column of the scaled kinetic generator, after summing parallel bonds. The dense fallback handles columns with more than six entries. The full exponential, dense squaring and proposal schedule are unchanged.

On Melmac both serial builds passed 45 tests and the independent reference matched 24 fixed histories. Against Phase 1, all 14 cases above matched final field/RNG checkpoints and metadata byte for byte. All four scalar files matched in 12 cases. In both 6×6 cases scalar differences reached at most 1.43e-14 in absolute value, consistent with floating-point rounding.

Repeating the 6×6 cases with six sweeps per bin gave byte-identical scalar files and checkpoints for both geometries. These are short single-thread timings, one run per executable per geometry, with the two geometries running concurrently.

| Geometry | Phase 1 seconds | Phase 2 seconds | Speed-up |
|---|---:|---:|---:|
| Triangular | 5.868 | 3.568 | 1.64× |
| Square | 4.053 | 2.115 | 1.92× |

## Worldline flag and sparse projector profile

Melmac, serial GNU optimized build at `5c2241aa`, one thread per run, both geometries run concurrently. Use the 6×6 Phase 1 settings above with six sweeps in one bin. Times in seconds are from uninstrumented runs. Separate SYSTEM_CLOCK runs reproduced the four scalar outputs and field/RNG and metadata checkpoints byte for byte in all eight cases. With Worldline on at h=0.55 both geometries also matched Phase 2.

| Lattice | h | Worldline on | Sequential only |
|---|---:|---:|---:|
| Triangular | 1.5 | 3.481 | 1.806 |
| Square | 1.5 | 2.069 | 1.036 |
| Triangular | 0.55 | 3.614 | 1.892 |
| Square | 0.55 | 2.090 | 1.058 |

Percent of sweep time at h=1.5, including callees and a small startup contribution. The Taylor and squaring rows are parts of slice_exp. The last two rows cut across routines.

| Scope | Triangle off | Square off | Triangle on | Square on |
|---|---:|---:|---:|---:|
| slice_exp | 82.30 | 79.82 | 79.72 | 77.30 |
| ↳ Taylor products and division | 41.23 | 38.97 | 39.67 | 37.55 |
| ↳ Taylor accumulation, checks and norms | 24.51 | 31.08 | 23.51 | 29.85 |
| ↳ Squaring | 8.38 | 0.03 | 8.31 | 0.03 |
| ↳ Setup and sparse indexing | 6.33 | 7.54 | 6.42 | 7.70 |
| slice_logdet | 11.62 | 14.00 | 6.30 | 7.11 |
| project | 0.41 | 0.71 | 10.32 | 12.27 |
| gauge_log_weight | 3.27 | 2.98 | 1.74 | 1.38 |
| assemble_kinetic | 1.17 | 1.16 | 1.16 | 1.13 |
| Whole lines | 0 | 0 | 49.36 | 50.71 |
| Refresh | 0 | 0 | 0.31 | 0.33 |

A separate exploratory executable on Melmac tested factorized Metropolis acceptance for local moves before its inclusion in the production build.

At h=1.5 for ten bins of six sweeps starting from the default configuration, 28.0% of triangular and 28.3% of square proposals reached the exponential. Triangular elapsed time fell from 16.839 to 4.959 s and square from 9.844 to 3.005 s. The six-sweep startup runs overestimated the benefit. The filter cannot screen whole-line proposals because Δk=0. These timings do not establish equilibrium, statistical agreement or effective samples per second.

## Production gauge screening on Melmac

At `75effd39` with tests at `0c04fdab`, both serial GNU builds passed 45/45 tests. The one-bond test enumerates every two-slice history, brackets the screened acceptance thresholds with injected draws, checks detailed balance of individual moves and verifies stationarity of the ordered sweep. A four-slice replay compares both local rules with full midpoint rebuilds.

The 24 fixed-seed cases comprise the 14 Phase 1 cases, eight Worldline cases and two 60-sweep runs below. Each comparison covered Ener, Kin, Trans and Density scalar files plus confout_0 and confout_z2.meta. With screening off all 24 matched the previous executable byte for byte. With screening on all 24 matched a separate reference executable that always computed the exponential, determinant and full gauge weights before applying the factorized rule. Across the two different acceptance rules, 10 of 24 cases matched byte for byte.

Single-thread CPU seconds for 6×6, h=1.5, g=0.8, Dtau=0.125, 32 slices, p=18, Worldline off, seed index 0, ten bins of six sweeps from the default state. Up to four cases ran concurrently. These measure sweep throughput. Effective sample rates require longer equilibrated runs.

| Geometry | Previous | Screened | Speed-up | Acceptance before → after |
|---|---:|---:|---:|---:|
| Triangular | 17.036 | 4.825 | 3.53× | 26.81% → 26.66% |
| Square | 9.802 | 3.001 | 3.27× | 27.29% → 27.15% |

With Worldline on, the shorter six-sweep h=1.5 cases improved by 1.70× and 1.65× respectively. Repeating the periodic 2×2 chain checks above with screening gave total energy −9.23662 ± 0.04398 on square and −13.77130 ± 0.05705 on triangular at g=0.8, h=0.55. All three energy components across all four cases were within 1.5 blocked standard errors of their finite-step references.

### Why the fixed-rank exponential update was excluded

For a fixed degree-m polynomial, telescoping powers across a rank-one change gives a difference of rank at most m. The current exponential chooses its degree separately for each generator and then squares as needed. A single sign flip can change the degree, leaving a term outside the telescoping identity.

One 6×6 triangular example gave degree 12 before the flip and 11 after, each followed by one squaring. The resulting difference of the two squared polynomials had rank 36 in exact arithmetic. To reproduce, fill the signed adjacency A using NumPy default_rng(172), visiting sites x+6y in increasing order and directions (1,0), (0,1), (−1,1) in order with periodic boundaries. For each bond (i,j), assign A[i,j], A[j,i] from one choice([-1,1],size=2). Flip A[0,1] to obtain A'. Use generators A/10 and A'/10. Reducing the rational matrix p₁₂(A/20)² − p₁₁(A'/20)² modulo 1009 gives 36 pivots, proving full rank over the rationals. Here p is the Taylor polynomial of exp. This concerns exact rank, even when some singular values are numerically tiny.

## Historical whole-line timings on Melmac

The following data describe the retired sparse line evaluator. Commit `2e63d2c2` removed it. Use the full-history comparisons in the [current validation notes](../Z2/README.md#whole-line-replay) for single-thread reference costs.

Baseline 0c04fdab, sparse scan b85a83b2, tests 7dd50187. Both GNU serial builds passed 45/45 tests. The new tests compare both orientations of every bond on periodic 2×2 square and triangular lattices with independent parallel links over 34 slices, then bracket a static whole-line threshold with injected draws.

Single-thread CPU seconds per sweep, Worldline and GaugeScreen enabled, h=0.05, g=0.8, Dtau=0.125, Theta=2 per side, 32 slices, half filling. Matched initial histories used independent random first-slice signs followed by gauge-only temporal transitions. Short throughput runs without warm-up, up to four chains per executable concurrently. These runs do not establish equilibrium or effective sample rates.

| Lattice | Sweeps | Old stock | New stock | Stock speedup | Old MKL | New MKL + native |
|---|---:|---:|---:|---:|---:|---:|
| Square 8×8 | 6 | 1.079 | 0.135 | 7.98× | 0.999 | 0.099 |
| Square 12×12 | 2 | 16.452 | 1.863 | 8.83× | 13.963 | 1.021 |
| Square 16×16 | 1 | 123.607 | 14.178 | 8.72× | 90.865 | 7.034 |
| Triangular 6×6 | 10 | 0.315 | 0.049 | 6.47× | 0.307 | 0.040 |
| Triangular 12×12 | 2 | 30.532 | 3.574 | 8.54× | 26.720 | 2.137 |
| Triangular 12×15 | 2 | 67.284 | 7.740 | 8.69× | 56.491 | 4.175 |

Stock uses the system LAPACK and BLAS. The last column uses sequential oneMKL 2026.1 and GNU flags `-march=native -mprefer-vector-width=512 -ffp-contract=off` only for Z2_NH_worldline_mod.F90 on the EPYC 9745. These host-specific options are optional. With MKL alone the new 16×16 square and 12×15 triangular cases took 7.879 and 5.055 seconds per sweep.

Within each library all six old/new pairs matched the four scalar files and both output checkpoints byte for byte. Across libraries the checkpoints matched and the largest absolute scalar difference was 8.53e-14. Six additional stock comparisons at h=0, 0.01 and 0.05 on square 8×8 (60 sweeps each) and triangular 6×6 (100 sweeps each) matched all six files byte for byte.

Separate instrumented runs matched their corresponding uninstrumented outputs. On square 16×16 the complete line scan (including setup and midpoint restoration) used 85.05% of stock sweep time and 74.81% with MKL and native vectorization. The latter spent 32.29% of sweep time on line QR and 30.44% on sparse exponential actions. On triangular 12×15 the line scan used 86.94% and 78.37% respectively. With MKL and vectorization, sparse actions took 39.21% and line QR 31.83%. Whole-line flips cannot change temporal kink counts, so monitor temporal relaxation separately from spatial mixing.

For parallel slice construction and left/right propagation see [CPU workers](../Z2/README.md#cpu-workers-for-both-projector-models). The complete history is assembled before the Metropolis test for each proposal.
