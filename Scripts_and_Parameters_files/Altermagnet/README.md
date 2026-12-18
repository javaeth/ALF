# Square-lattice altermagnets

The two parameter files run short finite-temperature examples. From the
repository root, after building ALF, run each model in a fresh directory.

```sh
for model in moritz t3; do
    mkdir "run-$model" || exit 1
    cp "Scripts_and_Parameters_files/Altermagnet/parameters.$model" "run-$model/parameters"
    cp Scripts_and_Parameters_files/Start/seeds "run-$model/"
    (cd "run-$model" && ../Prog/ALF.out) || exit 1
done
```

Set `ham_name` in `VAR_ham_name`. The table gives hopping amplitudes before
the overall minus sign and Peierls phase, with s = +1 for up and −1 for down.

| Model | x | y | 2x | 2y |
| --- | --- | --- | --- | --- |
| altermagnet-moritz | t + s t_AM | t − s t_AM | 0 | 0 |
| altermagnet-t3 | t | t | s t3 | −s t3 |

Use `Ham_T`, `Ham_U` and either `Ham_T_AM` or `Ham_T3` in `VAR_Altermagnet`.
Both extra hoppings default to zero. Both models use zero chemical potential
and a discrete spin decoupling. Both `Pot` and `Ener` include the shift in
U (n_up − 1/2)(n_down − 1/2).

Set `L1 = L2 = L` with even L and `N_Phi = L*L/2` (enter the integer).
Omitting `N_Phi` selects this value automatically. Each site contributes
one forward path per axis and range, plus its Hermitian conjugate. On a
4×4 torus both distance-two paths reach the same site and their amplitudes
add. Use L ≥ 6 for distinct third neighbors in opposite directions.

For projector runs set `Projector = .true.` and specify `Theta` in
`VAR_Model_Generic`. ALF's standard square-lattice trial state has L²/2
particles per spin and a small boundary twist. The propagation uses π flux.

## Real arithmetic

Both models default to `Real_Arithmetic = .true.` in `VAR_Model_Generic`.
At π flux the hopping phases are real up to roundoff. Sequential
finite-temperature sweeps use double-precision real hopping, field
updates, pivoted QR stabilization and measurements, including `Ltau = 1`.
ALF keeps the existing field and observable file formats. Check
`Real arithmetic active` in `info` to see which solver ran.

Projector calculations retain the complex trial-state twist. Global
updates, Langevin, HMC, MALA and replica exchange also use the complex
solver. Set `Real_Arithmetic = .false.` to select it explicitly, for
example when reproducing an earlier run with the same build and seeds.

Changing solvers changes floating-point rounding. Real measurements
have exactly zero imaginary part. Compare observables numerically even
when `confout_0` matches byte for byte. A proposal very close to the
acceptance threshold can eventually produce different trajectories.

## Propagation options

For T3, `Reconstruct = .true.` in `VAR_Altermagnet` is the default.
ALF propagates spin up and reconstructs spin down for determinant weights
and equal- and unequal-time measurements. This uses the opposite sign of
the same-sublattice hopping for the two spins. On 2×2 projector runs,
ALF propagates both spins because the standard trial state is degenerate.
Set `Reconstruct = .false.` to reproduce the original two-spin algorithm.
Moritz always propagates both spins.

Both models default to `Checkerboard = .false.` in `VAR_Model_Generic`.
Set it to `.true.` to split the kinetic propagator into a symmetric
sequence of four-site plaquettes and, for T3, two-site axial bonds.
On 2×2 the full lattice is one plaquette. The kinetic energy estimator
uses the original hopping matrix in every mode.

Reconstruction can change roundoff. Checkerboarding changes the finite
time-step approximation at order Dtau², so compare observables at
decreasing Dtau and expect different Monte Carlo histories. Benchmark
the options separately for your lattice size.

Run the fixed-seed checks from the repository root with a serial
text-output build. An optional argument selects another ALF executable.

```sh
python3 Scripts_and_Parameters_files/Altermagnet/check_optimizations.py
```

## Delayed updates

For either model, add these settings to the existing `VAR_QMC` group.

```fortran
Delayed = .true.
N_delayed = 8
```

The default is immediate updates (`Delayed = .false.`). With delayed
updates, ALF applies accepted single-site changes in batches, flushing
after `N_delayed` acceptances (default 32) or at the end of each time
slice. The batch cannot exceed the number of operators being swept.
This works with both propagation modes and with T3 reconstruction.
It requires discrete single-site operators and is incompatible with
sequential MALA. Compare ranks on the target machine because the extra
work to maintain a batch can outweigh the savings on small lattices.
