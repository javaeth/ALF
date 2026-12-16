# Sierpinski Hubbard model: gen 2–4 finite-size scaling and interpretation

Status: 2026-12-16. Data: Helma campaign `$WORK/fractals` (see `FSS_CAMPAIGN_ANALYSIS.md`).
Projective QMC, Lieb sector N_up = N_A, N_dn = N_B, Dtau = 0.05, Theta = 20 (and 30 at U = 8, 10).
Generations 2, 3, 4 (L = 4, 8, 16; M = 24, 69, 204), U = 1–10. Figures in `fss_gen234_figs/`.

## 1. Data quality

- **Exact checks pass in all 31 runs:** sign = 1, sum rule ≤ 2e-13, Mz2_dev ≤ 1e-11,
  S_F_conn ≤ 1e-16, Part = M. Stot2 within ~1% of S(S+1) for U ≤ 5; noisy at U ≥ 6.
- Green precision ≤ 1.2e-6 everywhere (the guide's limit is 1e-5).
- Gen-2 D(U) reproduces the earlier benchmark (`benchmark_gen2/REPORT.md`) within 0.0005.
- Theta 20 vs 30 and checkerboard F vs T: 3 of 56 comparisons > 2σ (2.6 expected by chance).
  Only pattern: gen 3, U = 10, S_AF(conn) differs by 3.4σ (Theta = 30 used).
- **Thermalization:** U ≤ 3 is settled after 1–2 bins and rebinning changes errors < 30%.
  **Gen 4 at U ≥ 5 is still drifting at its last bin** (m_B in 5-bin blocks at U = 8, Theta 30:
  −0.14, −0.26, −0.34, −0.37, −0.385), and errors double when grouping bins by 4. Gen 5
  (running) is drifting at U ≥ 4 after 12 sweeps; U = 1, 2 settled after ~3 sweeps.
  Gen-4 U ≥ 5 runs were extended by 2 × 26 bins (jobs 1669217, 1669218).
  **All large-U (U ≥ 5) size trends below are provisional.**

## 2. Results (U ≤ 4, clean)

| U | m_B L=4 | m_B L=8 | m_B L=16 | m_B gen 5 (partial) | slope d ln S_AF(conn) / d ln L |
|---|---|---|---|---|---|
| 1 | −0.065 | −0.061 | −0.060 | −0.060 | −1.54 |
| 2 | −0.141 | −0.133 | −0.131 | −0.13 | −1.54 |
| 3 | −0.220 | −0.212 | −0.212 | drifting | −1.55 |
| 4 | −0.294 | −0.288 | −0.290 | drifting | −1.55 |

- **m_B is finite.** It changes by 0–2% per generation; 1/L or 1/M decay would halve it each
  generation. The plateau does not depend on the extrapolation form, and gen 5 (M = 609)
  confirms it at U = 1, 2. m_B ≈ −0.07 U: an induced antiparallel B moment, zero only at U = 0.
- **S_AF(conn) is short-ranged:** it falls as L^−1.55 ≈ L^−d_f (d_f = log2 3 ≈ 1.585).
  The "nonzero" S_AF verdict in `summary.md` is a fit artifact: S_AF(conn) is a variance
  (≥ 0), yet the linear 1/L fit gives a negative intercept.
- **Full S_AF → m_stag² > 0** (gen 4, U = 1: m_stag² = 0.064, S_AF = 0.068): the staggered
  order is carried by the mean moments ⟨m_i⟩.
- With only L = 4–16 the quadratic 1/L fit has zero degrees of freedom; the verdicts rest on the
  flatness of the data, not on fits.

## 3. Interpretation

**There is long-range order, but it is the order guaranteed by Lieb's theorem.**
The ground state has S = (N_A − N_B)/2, and (N_A − N_B)/M → 1/5 on the gasket, so S is
extensive and ⟨S_tot²⟩/M² stays finite for every U > 0. Shen, Qiu and Tian (PRL 72, 1280
(1994)) showed such Lieb states carry ferromagnetic and staggered long-range order.

**Why d_f = 1.58 does not forbid it.** The "no long-range order in 1D at T = 0" result applies
to order parameters that do not commute with H (Néel order: linear spin waves, ∫dk/ω diverges).
The ferrimagnetic order parameter is the conserved total spin; the ordered state is an exact
eigenstate, the Goldstone mode is ferromagnet-like (ω ∝ k²) and carries no zero-point
fluctuations. Ferrimagnetic chains (spin-1/spin-½ chain, half-filled AB₂ Hubbard chain) order at
T = 0 for the same reason. At T > 0 the order is destroyed (spectral dimension ≈ 1.37 < 2).

**Consequence for the campaign guide:** the criterion "S_AF(conn) → const > 0 means
ferrimagnet" cannot succeed in a fixed-S_z sector, because the order sits in ⟨m_i⟩, not in the
connected part. Finite m_B together with short-range S_AF(conn) is a consistent ferrimagnet.
In the guide's language the data favour the Néel-type ferrimagnet over a zero-mode magnet
with m_B → 0.

## 4. Why study these fractals anyway

Lieb's theorem settles *whether* there is order; it does not give:

1. **Size and distribution of the order:** thermodynamic-limit m_A(U), m_B(U) and the
   site-resolved moment profile (corners, hubs, zero-mode sites); already in `SpinZ_local`.
2. **U dependence:** Conte et al. (Quantum 8, 1469 (2024)) claim U_c ≈ 4.5. At gen 2 D(U) is a
   smooth crossover. Whether a kink in dD/dU or dm_B/dU sharpens with generation is a clean
   finite-size-scaling question once U ≥ 5 is thermalized.
3. **Correcting the literature:** the existing study violates the sector sum rule
   (N_A m_A + N_B m_B = N_A − N_B); exact-sector, unbiased gen 2–5 numbers are publishable.
4. **Flat-band physics at weak coupling:** the zero modes form a macroscopically degenerate
   flat band, so m_B ∝ U and gaps should open linearly in U; scaling with generation is open.

Natural follow-ups:

5. **Excitations** (`Ltau = 1`): spin and charge gaps vs M; magnons without momentum, density
   of states set by the spectral dimension, possibly localized (fractons).
6. **Finite temperature:** how the correlation length diverges as T → 0 in non-integer dimension.
7. **Attractive U** (sign-free at any filling): superconductivity and superfluid weight on a
   flat-band fractal.

**Recommended framing:** "quantitative ferrimagnetism and its U dependence on a fractal
flat-band lattice". Report m_A(U), m_B(U) in the thermodynamic limit, the site-resolved moment
profile, and D(U) with its derivative across generations; drop the S_AF(conn) → const criterion.

## 5. Open items

- Re-run the gen-4 analysis after jobs 1669217/1669218, skipping ≥ 5 bins.
- Gen 5 at U ≥ 6 will not thermalize in the planned 28 sweeps; reaching equilibrium would cost
  roughly 100 h × 48 cores per run, beyond the ~20k core-hour budget. Decide whether to keep
  the gen-5 Theta = 30 tasks (1658188_8, _10; ~1.4k core-hours).
