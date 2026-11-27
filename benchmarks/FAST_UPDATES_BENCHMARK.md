# Normal vs. submatrix vs. delayed fast updates — benchmark

Branch `jakob-claude` (commit `f797cb0d`). Three ways of doing the sequential single-field updates:

| Scheme | Parameters | What happens after an accepted flip |
|---|---|---|
| **Normal** fast updates | `Submatrix = .F.`, `Delayed = .F.` | `Upgrade2`: full N×N rank-1 update of G (`ZGERU`) |
| **Submatrix** updates | `Submatrix = .T.`, `N_submatrix = k` | update only the k×k block G(S,S) of the current block of sites; one rank-m update of G (`ZGEMM`) per block |
| **Delayed** updates | `Delayed = .T.`, `N_delayed = k` | store the rank-1 correction (G = G⁰ + U·Vᵀ); one `ZGEMM` flush after k accepted flips and at the end of each time slice |

All three make identical Metropolis decisions (same formulas, same random numbers); only the order of
floating-point operations differs.

![Speedup of submatrix and delayed updates relative to the normal fast updates](fast_updates_speedup.png)

*(a) Speedup at the best k for each scheme; (b), (c) speedup for every k. Speedup = t_normal / t_scheme;
dashed line = 1 (no speedup).*

## Setup

- Model: `ham_name = "Hubbard"`, `Mz = .T.`, discrete HS fields, `ham_U = 4`, `ham_T = 1`, square `L × L` lattice (N = L² sites).
- `Beta = 2`, `Dtau = 0.1` (Ltrot = 20), `Nwrap = 10`, `Checkerboard = .T.`, `Ltau = 0`.
- Very short runs: `NSweep = 2`, `NBin = 1`, same `seeds` file for all runs.
- `Symm = .F.`. At the time of these runs, the startup check `Op_V_is_symmetric` used for `Symm = .T.`
  did dense N×N products (O(N⁴), 1509 s measured at L = 32). It runs before the MC loop and does not affect
  the timings below. It has since been rewritten to update only the columns each operator touches
  (≈ O(N²) for Hubbard); with `Symm = .T.` the whole startup at L = 32 now takes ≈ 5.6 s.
- Build: `. ./configure.sh GNU noMPI; make program` (gfortran, `-O3 -ffast-math`, system `-llapack -lblas`).
- Machine: Apple M1, 8 GB RAM, `OMP_NUM_THREADS = 1`. All 54 runs (6 sizes × {normal, 4 submatrix, 4 delayed})
  executed one after another in one session.
- Time = "CPU Time" from the `info` file (wall time of the whole MC loop, including stabilisation and
  measurements). Peak memory = maximum resident set size from `/usr/bin/time -l`.

## Results

### Overview (best k per scheme)

| L | N | normal | submatrix, best k | delayed, best k | identical configs |
|---|---|---|---|---|---|
| 16 | 256 | 2.04 s | 1.33 s — **1.54×** (k=64) | 1.37 s — **1.49×** (k=32) | yes |
| 20 | 400 | 4.38 s | 2.65 s — **1.65×** (k=64) | 2.72 s — **1.61×** (k=32) | yes |
| 24 | 576 | 11.33 s | 6.96 s — **1.63×** (k=64) | 7.40 s — **1.53×** (k=32) | yes |
| 28 | 784 | 30.00 s | 15.50 s — **1.94×** (k=128) | 15.67 s — **1.91×** (k=64) | yes |
| 32 | 1024 | 95.84 s | 44.77 s — **2.14×** (k=128) | 47.97 s — **2.00×** (k=64) | yes |
| 36 | 1296 | 191.23 s | 70.56 s — **2.71×** (k=128) | 71.43 s — **2.68×** (k=128) | yes |

### Submatrix updates, all k (k = N_submatrix)

Speedup = t_normal / t_submatrix (MC-loop time in parentheses).

| L | N | normal | k = 32 | k = 64 | k = 128 | k = 256 | peak RSS |
|---|---|---|---|---|---|---|---|
| 16 | 256 | 2.04 s | 1.51× (1.36 s) | 1.54× (1.33 s) | 1.28× (1.59 s) | 0.89× (2.29 s) | 75 MB |
| 20 | 400 | 4.38 s | 1.39× (3.14 s) | 1.65× (2.65 s) | 1.49× (2.94 s) | 1.23× (3.56 s) | 136 MB |
| 24 | 576 | 11.33 s | 1.43× (7.93 s) | 1.63× (6.96 s) | 1.58× (7.19 s) | 1.35× (8.39 s) | 215 MB |
| 28 | 784 | 30.00 s | 1.62× (18.52 s) | 1.88× (15.93 s) | 1.94× (15.50 s) | 1.80× (16.68 s) | 439 MB |
| 32 | 1024 | 95.84 s | 1.77× (54.03 s) | 2.03× (47.15 s) | 2.14× (44.77 s) | 2.08× (46.01 s) | 541 MB |
| 36 | 1296 | 191.23 s | 2.03× (94.24 s) | 2.50× (76.58 s) | 2.71× (70.56 s) | 2.68× (71.25 s) | 812 MB |

### Delayed updates, all k (k = N_delayed)

Speedup = t_normal / t_delayed (MC-loop time in parentheses).

| L | N | normal | k = 32 | k = 64 | k = 128 | k = 256 | peak RSS |
|---|---|---|---|---|---|---|---|
| 16 | 256 | 2.04 s | 1.49× (1.37 s) | 1.44× (1.42 s) | 1.18× (1.73 s) | 1.18× (1.73 s) | 70 MB |
| 20 | 400 | 4.38 s | 1.61× (2.72 s) | 1.55× (2.84 s) | 1.38× (3.19 s) | 1.24× (3.53 s) | 136 MB |
| 24 | 576 | 11.33 s | 1.53× (7.40 s) | 1.51× (7.48 s) | 1.40× (8.07 s) | 1.20× (9.42 s) | 234 MB |
| 28 | 784 | 30.00 s | 1.89× (15.91 s) | 1.91× (15.67 s) | 1.84× (16.33 s) | 1.66× (18.13 s) | 383 MB |
| 32 | 1024 | 95.84 s | 1.96× (48.78 s) | 2.00× (47.97 s) | 1.97× (48.77 s) | 1.79× (53.62 s) | 554 MB |
| 36 | 1296 | 191.23 s | 2.40× (79.59 s) | 2.67× (71.74 s) | 2.68× (71.43 s) | 2.43× (78.68 s) | 862 MB |

Peak RSS = maximum over the normal run and the four runs of the respective scheme; the normal run alone
needs 64, 135, 206, 343, 511 and 801 MB for L = 16 … 36.

"identical configs" = for **every** k of both schemes the acceptance rate is identical **and** the final
field configuration `confout_0` is byte-for-byte identical to the normal run. All Metropolis decisions are
therefore the same; observables differ only at round-off (≈ 1e-13 relative, checked on 4×4).

## Observations

- Both schemes are faster than the normal fast updates for all tested sizes, and the gain grows with N:
  from ≈ 1.5× at L = 16 to ≈ 2.7× at L = 36.
- At their best k the two schemes are within ≈ 1–7 % of each other. Submatrix is slightly ahead at every L
  (largest gap at L = 24 and L = 32); at L = 36 they are practically equal (2.71× vs. 2.68×).
  Runs are short, and repeated runs varied by ≈ 2 %, so differences of a few percent are at the edge of the noise.
- Optimal k: delayed updates prefer a smaller k (32 up to L = 24, 64 at L = 28–32, 64–128 at L = 36) than
  submatrix updates (64 up to L = 24, 128 above). For delayed updates the cost of computing the current
  G(p,p), column and row grows with the number L ≤ k of stored corrections (O(N·L) per accepted flip),
  so large k pays off only for large N.
- Delayed updates are less sensitive to a too-large k on small systems: at L = 16, k = 256 still gives 1.18×,
  whereas submatrix with k = 256 is slower than the normal update (0.89×). With 256 operators per slice,
  a delayed window of 256 is never filled before the end-of-slice flush, so k = 128 and k = 256 behave the same there.
- Memory overhead is small for both: the N × k arrays (`U`, `Vt` for delayed; N × m work arrays for submatrix)
  add at most a few tens of MB on top of the normal run (≈ 800 MB at L = 36; delayed with k = 256: 862 MB).
- Runs are very short (2 sweeps), so timings are indicative only. The normal and submatrix timings of this
  session agree with an earlier submatrix-only benchmark to within ≈ 4 %.

## Correctness

Submatrix:
- 4×4 Hubbard, k = 1, 4, 16 vs. normal: identical acceptance and final configuration; scalar observables agree to ≤ 6e-13 relative.
- ED test `hubbard_finT_chain` (k = 2, 5 Δτ values, 1000×1000 sweeps): extrapolated energy
  −1.473037 ± 0.000600 vs. ED −1.47261997 (0.69σ, |Δ| = 0.00042 < 0.001) → **passed**.
- Non-eligible models (tV, Kondo) stop at startup with a clear error from `Upgrade_submatrix_init`.

Delayed:
- 4×4 Hubbard (`Beta = 2`, 20 sweeps × 5 bins), k = 1, 4, 64 vs. normal: identical acceptance (0.429125) and
  final configuration (`cmp`); scalar observables agree to ≤ 5e-13 relative; "Precision Green" of the same order
  (≈ 3.2e-11 mean, 2.7e-7 max) as the normal run.
- ED test `hubbard_finT_chain` (k = 2, 5 Δτ values, 1000×1000 sweeps, run by hand with the noMPI binary and the
  same Δτ² extrapolation as `testsuite/test_vs_ed/analysis.py`): extrapolated energy
  −1.473037 ± 0.000600 vs. ED −1.47261997 (0.69σ, |Δ| = 0.00042 < 0.001) → **passed**.
  (Same number as for submatrix, as expected: same seeds and identical Metropolis decisions.)
- `Delayed = .T.` together with `Submatrix = .T.` stops at startup:
  `Error: Delayed = .True. and Submatrix = .True. cannot be used together.`
- Non-eligible models (tV, Kondo) stop at startup with a clear error from `Upgrade_delayed_init`.

## Kondo model: not supported

The Kondo model (`ham_name = "Kondo"`) cannot be benchmarked with submatrix or delayed updates. Only its
Hubbard-U terms on the f-orbitals are eligible. The Kondo-coupling operators (`Predefined_Int_V_SUN` /
`Predefined_Int_VJ_SUN`) act on two sites, are not diagonal and have `N_non_zero = 2`. As specified in
the implementation plans for submatrix and delayed updates, such operators are out of scope, so a run with `Submatrix = .T.`
or `Delayed = .T.` stops at startup:

```
Error: Submatrix = .True. requires diagonal operators with N_non_zero == 1 and type 1 or 2.
       Offending operator: n = 17 , nf = 1 , type = 2 , N_non_zero = 2 , diag = F
```

(and the same message with `Delayed` from `Upgrade_delayed_init`).

(4×4 `Bilayer_square` Kondo lattice: operators 1–16 are the U_f terms; operator 17 is the first Kondo term.)
There is also no Kondo reference in `testsuite/test_vs_ed/test_specs.yaml`, so no ED comparison was done.
Supporting Kondo would need either a hybrid scheme (fast path only for runs of eligible operators, `Upgrade2`
for the rest) or full support for non-diagonal multi-site operators.
