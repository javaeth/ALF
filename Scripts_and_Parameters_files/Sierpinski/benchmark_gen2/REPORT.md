# Benchmark: gen-2 Sierpinski Hubbard model vs Conte et al. (2024)

**Paper:** M. Conte, V. Zampronio, M. Röntgen, C. Morais Smith, *The Fractal-Lattice Hubbard Model*, Quantum **8**, 1469 (2024). Section 4.5, Figs. 22, 23, 25.
**Code:** ALF branch `fractals`, Hubbard model with `Lattice_type = "Sierpinski"`, `L1 = 2` (24 sites).
**Status:** the run campaign was **stopped early on request**. The small- and intermediate-U results are converged. At U ≥ 5, `m_A`, `m_B` and `M_sg` are not converged in Θ, and their error bars are probably too small (§4). D(U) is converged at every U.

![ALF vs paper](benchmark_gen2.png)

## 1. Setup

| | |
|---|---|
| Model | $H=-t\sum_{\langle ij\rangle\sigma}c^\dagger_{i\sigma}c_{j\sigma}+U\sum_i n_{i\uparrow}n_{i\downarrow}$, $t=1$, open cluster, half filling |
| Method | ALF projective (ground-state) AFQMC, $M_z$ Hubbard–Stratonovich decoupling. This is unbiased, with no constrained-path approximation; average sign = 1 in every run |
| Sector | $N_\uparrow=N_A=15$, $N_\downarrow=N_B=9$, i.e. $S_z=S=3$. This is the highest-weight state of Lieb's ground-state multiplet, and the same sector the paper analyses |
| Trial | U=0 Slater determinant; both shells closed |
| Parameters | Δτ = 0.05, `Symm = .T.`, no checkerboard, 200 sweeps × 20 bins (first bin dropped). Θ = 10 for U ≤ 3, Θ = 20 for U = 4–7, Θ = 30 for U ≥ 8 (10 bins only, because the stopped runs were incomplete). Nwrap = 10 (Θ = 10) or 5 (larger Θ) |
| Observables | $m_\alpha=\frac1{N_\alpha}\sum_{i\in\alpha}\langle n_{i\uparrow}-n_{i\downarrow}\rangle$; $D=\frac1M\sum_i\langle n_{i\uparrow}n_{i\downarrow}\rangle$; $M_{sg}$ = mean over the distance shells $r>0$ of $(-1)^\alpha\langle m_im_j\rangle$ (full correlation, paper Eq. 5 and Fig. 25) |
| Paper data | read off Figs. 22, 23 and 25 by eye, about ±0.01 |

## 2. Results

| U | E | m_A | m_B | D | M_sg | paper m_A | paper m_B | paper 15m_A+9m_B | paper D | paper M_sg |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.1 | −29.464(1) | 0.4037(2) | −0.0062(4) | 0.2204(0) | 0.0861(2) | 0.32 | −0.01 | 4.71 | 0.220 | 0.068 |
| 1 | −24.985(4) | 0.4400(11) | −0.0667(18) | 0.1934(1) | 0.1184(9) | 0.34 | −0.05 | 4.65 | 0.193 | 0.085 |
| 2 | −20.700(12) | 0.4869(19) | −0.1449(31) | 0.1625(2) | 0.1635(18) | 0.34 | −0.11 | 4.11 | 0.163 | 0.117 |
| 3 | −17.181(16) | 0.5368(37) | −0.2281(61) | 0.1317(2) | 0.2154(34) | 0.43 | −0.20 | 4.65 | 0.132 | 0.178 |
| 4 | −14.418(19) | 0.5834(35) | −0.3057(58) | 0.1034(2) | 0.2678(47) | 0.50 | −0.30 | 4.80 | 0.103 | 0.248 |
| 5 | −12.211(31) | 0.609(6) | −0.348(11) | 0.0798(3) | 0.296(8) | 0.64 | −0.40 | 6.00 | 0.079 | 0.327 |
| 6 | −10.516(33) | 0.627(10) | −0.378(16) | 0.0615(3) | 0.316(14) | 0.47 | −0.37 | 3.72 | 0.061 | 0.278 |
| 7 | −9.195(53) | 0.601(16) | −0.335(27) | 0.0487(3) | 0.292(20) | 0.59 | −0.45 | 4.80 | 0.048 | 0.322 |
| 8\* | −8.235(67) | 0.691(27) | −0.485(45) | 0.0395(4) | 0.402(40) | 0.56 | −0.46 | 4.26 | 0.038 | 0.326 |
| 9\* | −7.468(70) | 0.696(26) | −0.493(44) | 0.0325(3) | 0.431(37) | 0.71 | −0.53 | 5.88 | 0.032 | 0.287 |
| 10\* | −6.706(65) | 0.731(29) | −0.552(48) | 0.0271(3) | 0.455(49) | – | – | – | – | 0.355 |
| 11\* | −6.070(81) | 0.743(25) | −0.571(41) | 0.0226(4) | 0.491(44) | – | – | – | – | 0.287 |

\* Θ = 30 runs stopped at 11 of 20 bins. The full data, including M_sg with the r = 0 shell, is in `results_gen2.csv`; every run is in `convergence_gen2.csv`.

## 3. Comparison with the paper

1. **Double occupancy D(U), Fig. 23: agreement at every U.** The ALF and paper values differ by ≤ 0.002 from U = 0.1 to 9. D is insensitive to Θ and Δτ at the 0.001 level (§4), so this comparison is solid.
   **No kink at U ≈ 4.5.** The slope dD/dU is largest in magnitude around U ≈ 2–3, about −0.031, and then shrinks smoothly: −0.028 (U = 3→4), −0.024, −0.018, −0.013, −0.009. The 24-site cluster shows a smooth crossover. The "linear until U_c ≈ 4.5" reading of Fig. 23 is a choice of fitting window; the data contain no transition.

2. **Sublattice magnetization, Fig. 22.**
   * **m_B** agrees with the paper within about 0.05 up to U = 6.
   * **m_A** from the paper is systematically too low at weak coupling: 0.32 at U = 0.1, while the exact U = 0 value is 6/15 = 0.40 (the 6 zero modes live on A only). ALF gives 0.4037.
   * In the 15/9 sector, $\sum_i m_i = N_\uparrow-N_\downarrow$ exactly, i.e. **15 m_A + 9 m_B = 6**. ALF satisfies this to machine precision at every U (`S_z` column in the CSV). The paper's values give 3.7–6.0 and scatter non-monotonically. This matches the paper's own remark that its spin populations "fluctuate" in CP-AFQMC (p. 12): its walkers were not confined to the S_z = 3 sector. Fig. 22 is therefore not a clean S_z = S measurement, and its m_A cannot be compared quantitatively.
   * Both methods agree qualitatively: m_A grows and m_B becomes more negative with U, i.e. ferrimagnetism strengthens with U.

3. **Total staggered magnetization M_sg, Fig. 25.**
   * ALF is above the paper by 0.02–0.05 for U ≤ 4.
   * The exact U = 0 value of M_sg (full correlation, r > 0) is 0.083; ALF gives 0.086 at U = 0.1, the paper 0.068. No reading of the definition reproduces the paper's value: including r = 0 gives 0.108, and the connected correlation gives 0.008. The offset therefore has the same origin as the m_A offset, namely sector mixing.
   * For U ≥ 5 both data sets are noisy. ALF keeps growing up to 0.49 at U = 11, while the paper plateaus around 0.3. The large-U ALF values are not converged (§4), so this difference is not established.

4. **Energies:** the paper gives no gen-2 energies, so there is nothing to compare. The ALF values in the table are new.

## 4. Convergence and what is not settled

| U | run | Θ | Δτ | bins | E | m_A | D | M_sg |
|---|---|---|---|---|---|---|---|---|
| 4 | U4 | 10 | 0.05 | 19 | −14.398(14) | 0.582(4) | 0.1033(3) | 0.265(5) |
| 4 | U4_dt025 | 10 | 0.025 | 19 | −14.375(25) | 0.584(4) | 0.1026(2) | 0.267(5) |
| 4 | U4_th20 | 20 | 0.05 | 19 | −14.418(19) | 0.583(4) | 0.1034(2) | 0.268(5) |
| 7 | U7 | 10 | 0.05 | 19 | −9.245(46) | 0.654(14) | 0.0488(3) | 0.354(19) |
| 7 | U7_th20 | 20 | 0.05 | 19 | −9.195(53) | 0.601(16) | 0.0487(3) | 0.292(20) |
| 9 | U9 | 10 | 0.05 | 19 | −7.340(50) | 0.653(23) | 0.0320(3) | 0.352(31) |
| 9 | U9_dt025 | 10 | 0.025 | 19 | −7.299(58) | 0.692(16) | 0.0314(2) | 0.382(29) |
| 9 | U9_th30 | 30 | 0.05 | 10 | −7.468(70) | 0.696(26) | 0.0325(3) | 0.431(37) |

(The table shows representative rows; `convergence_gen2.csv` has all runs. An earlier U = 9, Θ = 20, Nwrap = 10 run gave E = −7.501(52), m_A = 0.690(21), D = 0.0327(2). Its directory was overwritten when the stopped batch restarted that job, so it is quoted from the log only.)

* **U ≤ 4: converged.** Θ = 10 and 20 agree. Δτ = 0.05 versus 0.025 changes D by 0.0007 and everything else within errors.
* **D is converged at every U** (Θ-independent within 0.0007).
* **U ≥ 5: m_A, m_B and M_sg are not converged.** They move by 2–4σ between Θ values and runs, non-monotonically: U = 7 drops from Θ = 10 to Θ = 20, while U = 8 and 9 rise from Θ = 10 to Θ = 30. The visible dip at U = 7 is very likely such a fluctuation. Two effects are mixed here:
  1. The projection gap shrinks at large U. In the S_z = 3 sector the lowest excitations are spin waves on the scale $J\sim4t^2/U$ (≈ 0.4 at U = 9), so Θ ≈ 10 gives only $e^{-2\Theta J}$ ≈ e⁻⁸ suppression. That is marginal for the slow local moments, although energies converge faster.
  2. Long autocorrelation times of the local moments under single-site updates at large U. These make the jackknife errors (20 bins of 200 sweeps) too small.
* **Numerical stability:** with Nwrap = 10 the maximum Green-function deviation grows to 2e-6 at U = 9 and 6e-5 at U = 11; the mean stays ≤ 5e-11. All runs with Θ > 10 used Nwrap = 5. The Θ = 10 points at U ≥ 8 should be repeated with Nwrap = 5.

## 5. Conclusions

* ALF reproduces the paper's **double occupancy** at all U. D(U) on 24 sites is smooth, so the "Mott transition at U_c ≈ 4.5" is a crossover on this cluster, as one should expect for an open 24-site system.
* The **ferrimagnetic ground state** is reproduced. In ALF it is the exact Lieb sector (S = 3, $\langle\mathbf S_{\rm tot}^2\rangle = 12$), not a QMC outcome.
* The paper's **m_A** (Fig. 22) and **M_sg** at weak coupling (Fig. 25) are too low compared with the exact U = 0 values. Their m_A, m_B data violate the sum rule $N_Am_A+N_Bm_B = 6$. ALF, being unbiased and sector-exact, is the more reliable reference here.
* **Open:** converged m_A, m_B and M_sg for U ≥ 5. These need Θ ≥ 30, Nwrap = 5, longer runs (≥ 50 bins) and an autocorrelation check. A Helma batch would take about an hour for U = 5–11.

## 6. Reproducing

```bash
cd <run directory>
xargs -P 8 -L 1 <ALF>/Scripts_and_Parameters_files/Sierpinski/benchmark_gen2/run_one.sh < <ALF>/Scripts_and_Parameters_files/Sierpinski/benchmark_gen2/jobs.txt
python3 <ALF>/Scripts_and_Parameters_files/Sierpinski/benchmark_gen2/compare_paper.py <run directory>
```

`run_one.sh` needs `QUICK_RUN` (the alf-qmc skill's `quick_run.py`) and a built `Prog/ALF.out`. The raw runs of this report are in the untracked directory `benchmarks_sierpinski/`, which is not committed. Wall time on 8 cores of an M-series Mac: about 12 minutes per Θ = 10 batch of 8 runs, about 25 minutes at Θ = 20, and about 70 minutes at Θ = 30 with Nwrap = 5.
