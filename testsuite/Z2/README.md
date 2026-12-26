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

- In `&VAR_Z2`, omit `Ham_g` for unit hopping. Set `Ham_h` to a positive field and `N_part` to 1 through N per spin. Use `Projector=.true.`, `Symm=.false.`, `N_SUN=2` and integral positive `Theta/Dtau`. The two sides have Theta/Dtau slices each.
- In `&VAR_QMC`, use `Sequential=.true.`, `Ltau=0`, `LOBS_ST=LOBS_EN=0` and disable the generic global moves, MALA, HMC and Langevin. `Propose_S0=.true.` uses the bare gauge heat bath to propose local flips. With `.false.` ALF tests the joint Metropolis ratio. Use `Nwrap=10` for the standard ALF Green-function rebuild interval. This is the Z2 default when the setting is omitted or zero. A positive override remains available. Check `Precision Green Mean, Max` in `info` when changing the time step or system size. The two-field projector uses `Nwrap` in the same way, see [orbital stabilization](../Z2_NH/README.md#orbital-stabilization).
- ALF measures at the midpoint on both passes. Ener, Kin and Trans are total energies, Density is per site. The info file reports effective local acceptance. Resume with ALF's `out_to_in.sh`, see the [restart notes](../Z2_NH/README.md). `confout_z2.meta` stays in place.

## Initial gauge histories

For fresh `Z2` and `Z2_NH` runs ALF draws a separate fair sign at every
bond and imaginary-time slice. The two directions on each non-Hermitian
bond are independent too. This distribution is independent of h and Dtau.
The initial probability of a sign change between adjacent slices is 1/2.
At small h such histories can have many more changes than equilibrium
histories. Discard warm-up and check mixing from independent seeds.

ALF draws these signs after seeding the rank's RNG in `Fields_in`. Checkpoints
restore the saved history and RNG directly, including those from previous
versions. A fresh run with an old seed now follows a different trajectory.
The paired Slater trial, the +X gauge boundaries and the Gauss sector are
unchanged. The sign of a sampled Z field is distinct from its X boundary state.

A spatially uniform positive field can make the projected orbital bases
poorly conditioned on long projections, particularly on the square lattice.
Randomization avoids imposing that symmetry at initialization. It cannot
guarantee numerical stability or resolve freezing at small h.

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
| `Flux_scal` | Z2 only. Mean product of Z along elementary loops. Square components are clockwise and counterclockwise. Triangular components give that pair for up triangles, then down triangles. Both orientations coincide. |
| `W_scal`, `WW_scal`, `X_scal` | Z2_NH only. Loops of Z^> and of Z^<, their products (triangular lattice only), and the bond means of X^> and X^<. They take the place of `Flux`, `FluxFlux` and `Trans`. `Kin` has one component for each field. See [observables of each field](../Z2_NH/README.md#observables-of-each-field). |
| `Gauss_scal` | Local Gauss operator, cycling through one site per measurement without random draws. |
| `RelativeZ_scal` | Z2_NH only. Mean product of the two opposite hopping signs on each bond. Z2 has only one field. |
| `Bond_scal` | Z2 only. Translation-averaged hopping operator for each bond direction, with unit coefficient. |
| `BondBond_scal` | Z2 only. Full ordered equal-time bond products for all direction pairs and cell displacements. |
| `FluxFlux_scal` | Z2 only. Full equal-time plaquette products for all loop pairs and cell displacements. |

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
B_{i,\mu}=\sum_\sigma Z_{ij}(c^\dagger_{i\sigma}c_{j\sigma}
                     +c^\dagger_{j\sigma}c_{i\sigma}).
\]

Bond and BondBond exist only for Z2. The directional means obey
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
| Bond (Z2) | a₁, a₂ | a₁, a₂, a₂−a₁ |
| Flux (Z2) | CW, CCW | up CW, up CCW, down CW, down CCW |
| W (Z2_NH) | W^>, W^<, no WW | up W^>, up W^<, down W^>, down W^< |

Both triangle types use the same rhombus origin i. The up triangle contains
i, i+a₁ and i+a₂. The down triangle uses i+a₁+a₂ in place of i.
For K channels, the zero-based index is
`((a*K + b)*L2 + dy)*L1 + dx`. The info file lists one-based ranges for
each block. A flat real bin of either product reshapes in NumPy as
`values.reshape(K, K, L2, L1)`. For connected correlations subtract the product
of the two corresponding ensemble means from `Bond_scal`, `Flux_scal` or `W_scal` in
postprocessing, resampling all three quantities together for errors.

## Transfer and updates

ALF applies the two-site Ising operators in increasing bond order in the ket. Each factor in the endpoint subspace has diagonal cosh(g Dtau) and off-diagonal −Z sinh(g Dtau). The ordered product introduces bond splitting error at finite Dtau. The bra reverses the order of factors and slices when propagating stored columns. The transverse transfer uses open time and half steps at the boundaries and the measurement cut. A temporal mismatch costs a factor tanh(h Dtau). At the midpoint the Z insertion is the average of adjacent signs divided by cosh(h Dtau). The X insertion is tanh(h Dtau) for equal signs and its reciprocal for opposite signs.

ALF makes two sequential passes with rank-two updates. Each proposal changes one bond at one time slice. The [Gauss estimator](../../Prog/Z2_bond_mod.F90) uses the same ordered two-site factors and stabilizes each half with QR at every slice.

Both projector models require **h > 0** for sampling. At zero field a local flip necessarily creates a forbidden mismatch in a static history. At small positive h an interior flip of an aligned field carries a gauge factor of tanh²(h Dtau). Check equilibration from different initial configurations and monitor midpoint fields and autocorrelations before trusting results. A small error bar within a frozen chain can be misleading.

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
Z2_NH (run with `FullExponential=.true.`), keeping independent bra and ket amplitudes. Parallel directed signs
entering the same hopping matrix element in Z2_NH admit an exact symmetric
three-state representation on these 2×2 clusters.

The midpoint check uses unit hopping at half filling, h=0.55 and Theta=Dtau=0.25
on both lattices for each model. Each chain discards 20 bins and retains 200
bins of 20 sweeps. The analysis uses blocks of ten bins.
The [unit test](test_measure.F90) also checks a trial outside the
physical sector with Gauss expectation 1/4. These are finite-projection tests.

The [product ED check](products_ed.py) diagonalizes the 1,152-state physical
X-basis square Z2 Hamiltonian at h=0.55 and Theta=0.25. It reports the
continuous-time projection, the ordered transfer at Dtau=1/32 and the sampled
values in `ed.csv`.

[Exact diagonalization](exact.py) uses the physical X basis on periodic 2×2 clusters at half filling. In this basis a hop exchanges a fermion and reverses the link X bit. The code includes fermionic permutation signs. It computes the lowest energy, the exact finite-Theta projection, and the corresponding ordered many-body transfer at Dtau and Dtau/2. The last two calculations distinguish projection and time-step errors. Compare QMC to the ordered transfer at the same Dtau.

## CPU workers for both projector models

With an OpenMP build, set `OMP_NUM_THREADS` per MPI rank. Z2 uses up to two workers to propagate the ket and bra independently. Z2_NH does the same for its midpoint projections. With `FullExponential` it also builds independent slice exponentials on up to one worker per slice, and the two propagations reuse that team. Set `OMP_WAIT_POLICY=PASSIVE` so idle workers can sleep and use single-threaded BLAS (for example `MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`). Use `OMP_NUM_THREADS=1` for serial replay. The proposal order, random draws, accept/reject decisions and ordered products stay sequential within each chain and projector half. The Z2_threads test compares all scalar files and both checkpoints at one and three workers.

### BLAS and CPU instructions

After `source ./configure.sh GNU noMPI`, GNU Fortran routes large real matrix products in the dense projector and bond kernels to the configured BLAS. The compiler retains its normal small-matrix path. Use an optimized BLAS. The generic `-lblas` of many Linux systems is the slow reference implementation, check with `ldd Prog/ALF.out`. To link Intel MKL set `MKLROOT` and pass `MKL`:

```bash
source /opt/intel/oneapi/setvars.sh
source ./configure.sh GNU noMPI MKL
make -j6 all
```

On Helma use `source ./configure.sh HELMA noMPI` or `HELMA MPI`. It takes BLAS from AMD BLIS and LAPACK from MKL, because MKL is slower on AMD CPUs. BLIS runs on one thread per process. Job scripts need no extra module.

The GNU option links the sequential MKL, so OpenMP threads stay under the control of ALF. Native instructions are opt-in because a binary built on a newer CPU may fail on older nodes.

```bash
make -j6 all Z2_ARCH_FLAGS="-march=native -mprefer-vector-width=512"
```

The example targets Melmac's x86 CPU. Omit `Z2_ARCH_FLAGS` for a portable build. For a GNU reference build using the original compiler matrix products, use `make -j6 all ALF_Z2_BLAS_FLAGS=`. `Z2_ARCH_FLAGS` also applies to the flip updates of the two-field projector, whose product of a few rows with the update matrix is a small loop of its own because `dgemm` is slow for that shape. Changing either option rebuilds these files. Use the same options on subsequent make invocations. Avoid unsafe floating-point flags. BLAS can change summation order and the last digits of an observable.
