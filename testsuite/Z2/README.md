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

- In `&VAR_Z2`, set `Ham_g` to the signed hopping coefficient, `Ham_h` to a nonnegative field, and `N_part` to 1 through N per spin. Use `Projector=.true.`, `Symm=.false.`, `N_SUN=2` and integral positive `Theta/Dtau`. The two sides have Theta/Dtau slices each.
- `Worldline=.true.` (default) visits each bond once before the local sweeps, proposing a complete line reversal with probability 1/2. With `.false.` only sequential flips run. At h=0 only constant histories are allowed, so worldlines are required. No independent full-history refresh is used in this Hamiltonian.
- In `&VAR_QMC`, use `Sequential=.true.`, `Ltau=0`, `LOBS_ST=LOBS_EN=0` and disable the generic global moves, MALA, HMC and Langevin. `Propose_S0=.true.` uses the bare gauge heat bath to propose local flips. With `.false.` ALF tests the joint Metropolis ratio. Choose positive Nwrap for both ALF stabilization and line QR. Check precision when increasing it.
- ALF measures at the midpoint on both passes. Ener, Kin and Trans are total energies, Density is per site. The info file reports effective local acceptance and global acceptance for attempted lines with accepted moves. Resume with confout_0 renamed to confin_0 and confout_z2.meta renamed to confin_z2.meta, preserving any .h5 extension and all MPI ranks.

## Transfer and updates

ALF applies the two-site Ising operators in increasing bond order in the ket. Each factor in the endpoint subspace has diagonal cosh(g Dtau) and off-diagonal −Z sinh(g Dtau). The ordered product introduces bond splitting error at finite Dtau. The bra reverses the order of factors and slices when propagating stored columns. The transverse transfer uses open time and half steps at the boundaries and the measurement cut. A temporal mismatch costs a factor tanh(h Dtau). At the midpoint the Z insertion is the average of adjacent signs divided by cosh(h Dtau). The X insertion is tanh(h Dtau) for equal signs and its reciprocal for opposite signs.

A whole line preserves all temporal products. The [line calculation](../../Prog/Z2_bond_mod.F90) applies the two-row transformations directly to occupied orbitals, saves triangular determinant scales at QR factorizations and evaluates the midpoint overlap by LU. Each decision uses twice the change of log absolute determinant and updates the history immediately. ALF rebuilds its left stack and time-zero Green function once if any lines changed, then performs both standard sequential passes with rank-two updates.

## Reproducing the checks

After a serial text build with the same environment, use Python 3.10+ with NumPy and SciPy.

```bash
build=$(mktemp -d)
cmake -S testsuite -B "$build"
cmake --build "$build" -j6
ctest --test-dir "$build" --output-on-failure
python3 testsuite/Z2/check_chains.py short-results
python3 testsuite/Z2/check_chains.py long-results --long
```

[Exact diagonalization](exact.py) uses the physical X basis on periodic 2×2 clusters at half filling. In this basis a hop exchanges a fermion and reverses the link X bit. The code includes fermionic permutation signs. It computes the lowest energy, the exact finite-Theta projection, and the corresponding ordered many-body transfer at Dtau and Dtau/2. The last two calculations distinguish projection and time-step errors. Compare QMC to the ordered transfer at the same Dtau.

On Melmac, the optimized and debug serial suites passed 47/47 each, MPI 44/44 and HDF5 45/45. Both geometries also ran with two MPI ranks and with serial HDF5. Four chains per case used 20 warm-up and 200 measured bins of 20 sweeps. At g=0.8, Theta=0.5, Dtau=0.125 and h=0, 0.05, 0.55 with lines, plus h=0.55 without, every energy component agreed within 1.65 blocked standard errors. At Theta=4, Dtau=0.0625 and h=0.55, use the larger of the 20-bin blocked and between-chain errors.

| Geometry | ED ground | Exact finite step | QMC |
|---|---:|---:|---:|
| Square | −10.28155 | −10.28297 | −10.35 ± 0.13 |
| Triangular | −13.45031 | −13.45496 | −13.36 ± 0.11 |

At h=0.01, Theta=2 and Dtau=0.125, two 600-sweep runs per geometry and mode started from random static histories. Over the last 500 sweeps, 89.8% of midpoint signs stayed fixed on square 8×8 and 89.8–95.4% on triangular 6×6 with local updates alone. With lines the frozen fraction was zero in all four runs. Acceptance was 51–52% and 45% respectively. Whole lines conserve kink count, and some runs retained substantial temporal autocorrelation. Check multiple starts, autocorrelations, trial-state overlap, Theta and Dtau before production estimates.

## Short Melmac profiles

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
