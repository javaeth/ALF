# Hermitian Z2 projector

Select `ham_name='Z2'` and `Model='Z2'`. The [square](../../Scripts_and_Parameters_files/Z2/Square/parameters) and [triangular](../../Scripts_and_Parameters_files/Z2/Triangular/parameters) examples are small installation checks. The independent two-field model remains available as [Z2_NH](../Z2_NH/README.md).

The Hamiltonian is

\[
 H=g\sum_{b=(ij),\sigma}Z_b(c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma})
 -h\sum_b X_b .
\]

One independent Ising spin per undirected nearest-neighbor bond gives 2N fields per slice on square and 3N on triangular. Parallel bonds at periodic length two remain distinct. The paired Slater trial state occupies the first N_part sites for each spin. With the gauge state |+X⟩ on every link, all local Gauss eigenvalues are +1. Each bond and transverse-field factor preserves this sector. The two identical real fermion determinants enter as a square.

## Running

Build in a space-free path on a compute host. Use a fresh directory per run.

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
source ./configure.sh GNU noMPI
make -j6 all
run=$(mktemp -d)
cp Scripts_and_Parameters_files/Z2/Square/parameters Scripts_and_Parameters_files/Start/seeds "$run/"
(cd "$run" && "$ALF_DIR/Prog/ALF.out")
```

- In `&VAR_Z2`, omit `Ham_g` for unit hopping. Set `Ham_h` to a nonnegative field and `N_part` to 1 through N per spin. Use `Projector=.true.`, `Symm=.false.`, `N_SUN=2` and integral positive `Theta/Dtau`. The two sides have Theta/Dtau slices each.
- `Worldline=.true.` (default) visits each bond once before the local sweeps, proposing a complete line reversal with probability 1/2. With `.false.` only sequential flips run. At h=0 only constant histories are allowed, so worldlines are required. No independent full-history refresh is used in this Hamiltonian.
- In `&VAR_QMC`, use `Sequential=.true.`, `Ltau=0`, `LOBS_ST=LOBS_EN=0` and disable the generic global moves, MALA, HMC and Langevin. `Propose_S0=.true.` uses the bare gauge heat bath to propose local flips. With `.false.` ALF tests the joint Metropolis ratio. Choose positive Nwrap for the ALF sequential passes. Set `LineQR` in `&VAR_Z2` to control worldline stabilization independently.
- ALF measures at the midpoint on both passes. Ener, Kin and Trans are total energies, Density is per site. The info file reports effective local acceptance and global acceptance for attempted lines with accepted moves. Resume with confout_0 renamed to confin_0 and confout_z2.meta renamed to confin_z2.meta, preserving any .h5 extension and all MPI ranks.

## Midpoint observables

Both projectors write the following measurements automatically. Use ALF's vector
files (`*_scal`) to retain real-space components without a Fourier transform.
The component labels are in `*_scal_info`. HDF5 builds use the corresponding
groups in `data.h5`. The existing `Density_scal` is still the mean filling.

| Output | Measurement |
|---|---|
| `Spin_scal` | ⟨Sᶻᵢ Sᶻⱼ⟩ with Sᶻ = (n↑ − n↓)/2 |
| `Pair_scal` | ⟨Δᵢ† Δⱼ⟩ with Δᵢ = cᵢ↓ cᵢ↑. The on-site value is double occupancy. |
| `DensityDensity_scal` | Full ⟨nᵢ nⱼ⟩ for n = n↑ + n↓. Includes the on-site contact term and retains the disconnected part. |
| `Flux_scal` | Mean product of Z along elementary loops. Square components are clockwise and counterclockwise. Triangular components give that pair for up triangles, then down triangles. For Z2 both orientations coincide. |
| `Gauss_scal` | Local Gauss operator, cycling through one site per measurement without random draws. |
| `RelativeZ_scal` | Z2_NH only. Mean product of the two opposite hopping signs on each bond. Z2 has only one field. |
| `Bond_scal` | Translation-averaged hopping operator for each bond direction, with unit coefficient. |
| `BondBond_scal` | Full ordered equal-time bond products for all direction pairs and cell displacements. |
| `FluxFlux_scal` | Full equal-time plaquette products for all loop pairs and cell displacements. |

For the first three rows, average over translations at fixed displacement
rᵢ − rⱼ = dx a₁ + dy a₂. Wrap dx and dy into [0,L1) and [0,L2).
The zero-based component is dx + L1 dy. Opposite displacements remain distinct.
With Dᵢⱼ = δᵢⱼ − Gⱼᵢ for one spin, the respective contractions are
Dᵢⱼ Gᵢⱼ / 2, Dᵢⱼ² and 4 Dᵢᵢ Dⱼⱼ + 2 Dᵢⱼ Gᵢⱼ.
In particular, the first density component equals the filling plus twice the
first pair component. For each distinct Z in a product use the midpoint
insertion (zₘ + zₘ₊₁)/(2 cosh(h Dtau)).

For the Gauss numerator, relabel all incident fields on the ket half, including
both directions in Z2_NH. The inserted X star cancels the resulting change at
the cut and the +X boundary is invariant, so the original gauge weight applies
even at h=0. Negate the probed orbital row at the cut for fermion parity and
divide the resulting squared determinant by the original squared determinant.
The paired trial fixes Gᵢ = +1 and each transfer preserves it. This estimator
checks consistency in that sector. It cannot establish which sector an
unconstrained calculation would favor.

### Bond and plaquette products

For the bond from site i to its positive neighbor j in direction μ, use

\[
B_{i,\mu}=\sum_\sigma (Z^>_{ij}c^\dagger_{i\sigma}c_{j\sigma}
                     +Z^<_{ij}c^\dagger_{j\sigma}c_{i\sigma}).
\]

In Z2 both terms use the same field. The directional means obey
`Kin = Ham_g * N * sum(Bond)`. For either O = B or O = W, each block stores

\[
C_{ab}(r)=\frac1N\sum_i\langle O_{i,a} O_{i+r,b}\rangle.
\]

The displacement runs from the **first** cell to the **second**. The first
operator is on the left. Overlapping bonds can fail to commute, so both orders
are retained. For the spin-summed hops (i,j) and (k,l), the ordered contraction
is 4 Dᵢⱼ Dₖₗ + 2 Dᵢₗ Gⱼₖ. In both products, cancel repeated Pauli factors by
field identity before applying the midpoint insertion. Parallel bonds at length
two remain distinct. Every identical-loop component at zero displacement is 1.

| Output | Channels in order for square | Channels in order for triangular |
|---|---|---|
| Bond | a₁, a₂ | a₁, a₂, a₂−a₁ |
| Flux | CW, CCW | up CW, up CCW, down CW, down CCW |

Both triangle types use the same rhombus origin i. The up triangle contains
i, i+a₁ and i+a₂. The down triangle uses i+a₁+a₂ in place of i.
For K channels, the zero-based index is
`((a*K + b)*L2 + dy)*L1 + dx`. The info file lists one-based ranges for
each block. A flat real bin of either product reshapes in NumPy as
`values.reshape(K, K, L2, L1)`. For connected correlations subtract the product
of the two corresponding ensemble means from `Bond_scal` or `Flux_scal` in
postprocessing, resampling all three quantities together for errors.

## Transfer and updates

ALF applies the two-site Ising operators in increasing bond order in the ket. Each factor in the endpoint subspace has diagonal cosh(g Dtau) and off-diagonal −Z sinh(g Dtau). The ordered product introduces bond splitting error at finite Dtau. The bra reverses the order of factors and slices when propagating stored columns. The transverse transfer uses open time and half steps at the boundaries and the measurement cut. A temporal mismatch costs a factor tanh(h Dtau). At the midpoint the Z insertion is the average of adjacent signs divided by cosh(h Dtau). The X insertion is tanh(h Dtau) for equal signs and its reciprocal for opposite signs.

A whole line preserves all temporal products. The [line calculation](../../Prog/Z2_bond_mod.F90) applies the two-row transformations directly to occupied orbitals, saves triangular determinant scales at QR factorizations and evaluates the midpoint overlap by LU. Each decision uses twice the change of log absolute determinant and updates the history immediately. ALF rebuilds its left stack and time-zero Green function once if any lines changed, then performs both standard sequential passes with rank-two updates.

On the two endpoints the hopping matrix J exchanges the sites, so J²=I. Hence exp(−a Z J)=cosh(a)I−Z sinh(a)J for a=g Dtau. This identity includes every power of the hopping. The line evaluator retains every orbital, stabilizes both sides at the configured interval and midpoint and accumulates every log |det R|. It uses no acceptance cutoff or separate expansion. The ordered bond splitting, finite projection length and floating-point precision still apply.

For a symmetric line reversal x → y the Metropolis test is log(u) < min(0, 2(log |D(y)| − log |D(x)|)), where D is the full one-color overlap determinant. With equal proposal probabilities in either direction and identical gauge weights, the forward and reverse probability fluxes agree. Each accepted configuration supplies the current determinant for the next decision.

## Reproducing the checks

After a serial text build with the same environment, use Python 3.10+ with NumPy and SciPy.

```bash
build=$(mktemp -d)
cmake -S testsuite -B "$build"
cmake --build "$build" -j6
ctest --test-dir "$build" --output-on-failure
python3 testsuite/Z2/check_chains.py short-results
python3 testsuite/Z2/check_chains.py long-results --long
python3 testsuite/Z2/measure_chains.py midpoint-results
python3 testsuite/Z2/products_ed.py products-ed-results
```

The [midpoint comparison](measure_chains.py) runs eight independent seeds per
case, using a fresh directory, a serial text executable and SciPy with batched
`expm` support. It writes `comparison.csv`. The [reference](measure_exact.py)
acts on the full two-spin fixed-particle Fock space for each gauge state. It
uses the ordered bond transfer for Z2 and the full hopping exponential for
Z2_NH, keeping independent bra and ket amplitudes. Parallel directed signs
entering the same hopping matrix element in Z2_NH admit an exact symmetric
three-state representation on these 2×2 clusters.

On Melmac with unit hopping at half filling, both models and both lattices
were checked at h=0 and 0.55 with Theta=Dtau=0.25 and worldlines enabled.
Each chain discarded 20 bins and retained 200 bins of 20 sweeps. Across 680
comparisons, the maximum discrepancies using blocks of ten bins were 3.59
standard errors for the 208 bond products and 2.40 for the 320 flux products.
The largest bond discrepancy fell to 0.44 standard errors in a separate
32-seed check at h=0 on the triangular Z2_NH cluster.
The [unit test](test_measure.F90) also checks a trial outside the
physical sector with Gauss expectation 1/4. These are finite-projection tests.

The [product ED check](products_ed.py) diagonalizes the 1,152-state physical
X-basis square Z2 Hamiltonian at h=0.55 and Theta=0.25. It reports the
continuous-time projection, the ordered transfer at Dtau=1/32 and the sampled
values in `ed.csv`. The largest discrepancy from the matched transfer was
0.84 blocked standard errors. Halving Dtau reduced the maximum difference
from the continuous-time projection for both products.

[Exact diagonalization](exact.py) uses the physical X basis on periodic 2×2 clusters at half filling. In this basis a hop exchanges a fermion and reverses the link X bit. The code includes fermionic permutation signs. It computes the lowest energy, the exact finite-Theta projection, and the corresponding ordered many-body transfer at Dtau and Dtau/2. The last two calculations distinguish projection and time-step errors. Compare QMC to the ordered transfer at the same Dtau.

On Melmac, the optimized and debug serial suites passed 47/47 each, MPI 44/44 and HDF5 45/45. Both geometries also ran with two MPI ranks and with serial HDF5. Four chains per case used 20 warm-up and 200 measured bins of 20 sweeps. At g=0.8, Theta=0.5, Dtau=0.125 and h=0, 0.05, 0.55 with lines, plus h=0.55 without, every energy component agreed within 1.65 blocked standard errors. At Theta=4, Dtau=0.0625 and h=0.55, use the larger of the 20-bin blocked and between-chain errors.

| Geometry | ED ground | Exact finite step | QMC |
|---|---:|---:|---:|
| Square | −10.28155 | −10.28297 | −10.35 ± 0.13 |
| Triangular | −13.45031 | −13.45496 | −13.36 ± 0.11 |

At h=0.01, Theta=2 and Dtau=0.125, two 600-sweep runs per geometry and mode started from random static histories. Over the last 500 sweeps, 89.8% of midpoint signs stayed fixed on square 8×8 and 89.8–95.4% on triangular 6×6 with local updates alone. With lines the frozen fraction was zero in all four runs. Acceptance was 51–52% and 45% respectively. Whole lines conserve kink count, and some runs retained substantial temporal autocorrelation. Check multiple starts, autocorrelations, trial-state overlap, Theta and Dtau before production estimates.

## Historical short Melmac profiles

These timings predate the change to QR after every worldline slice in `95ca49bf`. The previous Nwrap speedups included changes to worldline stabilization. Nwrap now controls only the local sweep. See [whole-line replay](#whole-line-replay) for the single-thread reference costs.

Single-threaded GNU with sequential MKL, g=0.8, h=0.05, Dtau=0.125, Theta=2, half filling, Propose_S0 enabled. CPU seconds per sweep for matched gauge-only initial histories. The timings cover 1–10 sweeps without warm-up. QR percentages are fractions of the entire Nwrap=4 sweep with lines, included in the line percentage.

| Geometry | Local only | With lines | Line % | Line QR % | With lines, Nwrap=8 |
|---|---:|---:|---:|---:|---:|
| Square 8×8 | 0.011 | 0.030 | 58.4 | 36.8 | 0.022 |
| Square 12×12 | 0.059 | 0.367 | 82.1 | 61.1 | 0.237 |
| Square 16×16 | 0.412 | 2.535 | 82.2 | 60.1 | 1.656 |
| Triangular 6×6 | 0.0055 | 0.014 | 55.4 | 17.3 | 0.012 |
| Triangular 12×12 | 0.075 | 0.573 | 85.1 | 59.0 | 0.379 |
| Triangular 12×15 | 0.119 | 1.044 | 87.0 | 61.5 | 0.681 |

All 48 instrumented runs across h=0.05 and 1.5, two libraries and both switch settings reproduced their controls' scalar files and checkpoints byte for byte. At h=0.05 changing Nwrap from 4 to 8 retained all six final field/RNG checkpoints and changed the scalar files by at most 8.53e-13 in absolute value. These tests measure throughput. Effective sample rates require equilibrated chains.

## Whole-line replay

At `95ca49bf` both models stabilize whole-line determinants after every slice. Z2 uses the analytic ordered bond factors. [Z2_NH](../Z2_NH/README.md#whole-line-acceptance) rebuilds the full history with the reference exponential. Neither model uses a line-specific truncation or switches acceptance rules near a threshold.

The following numbers are CPU seconds per sweep on Melmac with sequential MKL, g=0.8, h=0.05, Dtau=0.125, Theta=2 per side and half filling. Local Nwrap was 4 on Z2 and 1 on Z2_NH. Previous measurements used the same library, seeds and initial fields within each model. These 1–10 sweep replays measure the cost of the update and do not estimate equilibration.

| Lattice | Sweeps | Previous Z2 | Current Z2 | Previous Z2_NH | Current Z2_NH |
|---|---:|---:|---:|---:|---:|
| Square 8×8 | 6 | 0.030 | 0.065 | 0.119 | 1.005 |
| Square 12×12 | 2 | 0.367 | 1.068 | 1.290 | 13.966 |
| Square 16×16 | 1 | 2.535 | 7.585 | 7.879 | 90.292 |
| Triangular 6×6 | 10 | 0.014 | 0.022 | 0.046 | 0.306 |
| Triangular 12×12 | 2 | 0.573 | 1.626 | 2.606 | 26.708 |
| Triangular 12×15 | 2 | 1.044 | 3.074 | 5.055 | 56.039 |

All 12 pairs matched in all four scalar files and both output checkpoints byte for byte. All six Z2_NH cases also matched the earlier full-history reference. In separate validation runs all 40 Z2 chains reproduced the same files as before. The largest energy-component differences from independent finite-step results were 1.65 standard errors for Z2 and 1.48 for Z2_NH (rounded up). These checks give evidence for the implementation on the tested histories. Detailed balance follows from the symmetric proposal and full weight ratio above.

## CPU workers for both projector models

With an OpenMP build, set `OMP_NUM_THREADS` per MPI rank. Z2 uses up to two workers to propagate the ket and bra independently. Z2_NH additionally builds independent slice exponentials on up to one worker per slice. The two propagations reuse that team. Set `OMP_WAIT_POLICY=PASSIVE` so idle workers can sleep and use single-threaded BLAS (for example `MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`). Use `OMP_NUM_THREADS=1` for serial replay. The proposal order, random draws, accept/reject decisions and ordered products stay sequential within each chain and projector half. The Z2_threads test compares all scalar files and both checkpoints at one and three workers.

### BLAS and CPU instructions

After `source ./configure.sh GNU noMPI`, GNU Fortran routes large real matrix products in the dense projector and bond kernels to the configured BLAS. The compiler retains its normal small-matrix path. Choose optimized BLAS at link or run time. Native instructions are opt-in because a binary built on a newer CPU may fail on older nodes.

```bash
make -j6 all Z2_ARCH_FLAGS="-march=native -mprefer-vector-width=512"
```

The example targets Melmac's x86 CPU. Omit `Z2_ARCH_FLAGS` for a portable build. For a GNU reference build using the original compiler matrix products, use `make -j6 all ALF_Z2_BLAS_FLAGS=`. Changing either option rebuilds both kernels. Use the same options on subsequent make invocations. Avoid unsafe floating-point flags. BLAS can change summation order and the last digits of an observable.

### Worldline QR interval

`LineQR` is a positive integer in `&VAR_Z2` or `&VAR_Z2_NH`. Its default of 1 keeps per-slice stabilization. For the 32-slice Melmac replays we used `Worldline=.true., LineQR=8` for Z2 and `Worldline=.true., LineQR=4` for Z2_NH. Set `OMP_NUM_THREADS=2` or `32` respectively, subject to your CPU allocation. Keep BLAS single-threaded. Check `LineQR requested and effective` in `info`.

All ordered factors act on every occupied column. Each half ends with QR even if the last block is short. For a block acting on Q, the product of the triangular factors from per-slice QR has the same absolute determinant as the triangular factor from a single QR at the block end. Each block contributes its entire log absolute determinant. The proposal sequence, temporal weights, and local stabilization schedule are unchanged.

At setup, [line_qr_interval](../../Prog/Z2_NH_model_mod.F90) caps the interval at the half-length and bounds the condition number of each multi-slice product by 100,000 in exact arithmetic. For Z2_NH a single-slice bound is exp(2 d |g Dtau|), where d is the maximum degree counting parallel edges. For Z2 the ordered product M of entrywise absolute bond factors bounds the absolute forward propagator, and its transpose bounds the absolute inverse. The product of its maximum row and column sums bounds the 2-norm condition number. The k-slice bound is the single-slice bound raised to k. If two slices exceed the limit, use one. The cap is a numerical precaution chosen before sampling. It does not bound the conditioning of the midpoint overlap, and floating-point differences can affect decisions near a threshold.

### Melmac validation of the CPU changes

Each step was compared to its predecessor on six geometries per model with fixed inputs and sequential MKL. The parallel step matched the four scalar and two checkpoint files byte for byte. GNU BLAS lowering with native vectorization preserved both checkpoints and changed scalar values by at most 8.53e-14. The grouped QR runs and separately the default interval matched the BLAS step byte for byte. Two-sweep checks at Theta=8 on both 6×6 lattices also matched between intervals.

For square 16×16, half filling, g=0.8, h=0.05, Dtau=0.125 and Theta=2 per side, the grouped runs took 1.15 seconds per sweep for Z2 and 8.48 for Z2_NH. These are single-sweep wall times with the thread counts above. The corresponding historical serial times were 7.59 and 90.29 seconds. They measure latency, not CPU cost or independent samples per second.

To repeat the small-system comparisons with a serial text build and single-threaded BLAS, use fresh directories.

```bash
export OMP_NUM_THREADS=1
python3 testsuite/Z2/check_chains.py short-qr --line-qr 8
python3 testsuite/Z2/check_chains.py long-qr --line-qr 8 --long
python3 testsuite/Z2_NH/chains.py nh-qr --line-qr 4
```

All 56 chains reproduced the earlier scalars and checkpoints. The largest energy-component discrepancies from the finite-step references were 1.65 standard errors for Z2 and 1.48 for Z2_NH, rounded up. CTest also checks intervals 1 through 8 against ordered determinants and acceptance thresholds, including partial blocks, plus a separate nearly singular overlap test.
