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
| Ham_g, Ham_h | Signed coefficient of each directed hop and nonnegative strength of the negative X term. |
| L1, L2 | Both ≥2. Length-two directions retain parallel links, each with its own pair of fields. |
| N_part | Required particle count per spin between zero and N. The first N_part sites are doubly occupied in both trial states, with each link spin in +X. This fixes every Gauss eigenvalue to +1. |
| Dtau, Theta | Positive step and projection length per side. Theta/Dtau must be integral. The total evolution is 2 Theta, with one midpoint measurement per sweep. |
| Projector, Symm, N_SUN, Nwrap, Ltau | Use T, F, 2, 1, 0. Keep Sequential enabled and generic update schemes disabled. No additional Beta window. |
| Ener, Kin, Trans, Density | Total energy, total hopping energy, total transverse energy and density per site. The sign is +1. |

Every proposal rebuilds all slice exponentials and both QR-stabilized projector halves. Use small systems. At h=0 updates flip entire worldlines. At positive h the sampler also attempts single-slice flips. Both regimes include a full refresh proposal. Check equilibration independently, especially for small h and long projections. Localized trial states can break translation symmetry at finite Theta. Check trial overlap, convergence with Theta and the Dtau extrapolation before making ground-state claims.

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
