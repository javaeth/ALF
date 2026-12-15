# Analysing the Sierpinski finite-size-scaling campaign (for an agent)

This guide tells you how to analyse the projective QMC campaign for the
Hubbard model on the Sierpinski gasket that runs on the Helma cluster
(NHR@FAU), and what to look for. Read all of it before you run anything.

## 1. The physics question

In the Lieb sector (N_up = N_A, N_dn = N_B) the ground state has total spin
S = (N_A - N_B)/2. The open question is what kind of magnet it is:

- **Zero-mode magnet:** the moment sits on A sites (the zero modes). Then
  m_B -> 0 as gen -> infinity, and staggered correlations are short-ranged,
  so the connected staggered structure factor falls like
  S_AF(conn) ~ 1/M ~ L^(-d_f), with d_f = log2(3) ~ 1.585.
- **Néel-type ferrimagnet:** m_B stays finite and S_AF(conn) -> const > 0.

Also ask whether the answer changes with U (a T = 0 transition).
The data cover generations 2-5 and U = 1, 2, 3, 4, 5, 6, 8, 10.

## 2. Where things are

Everything lives on Helma under `$WORK/fractals`
(`$WORK = /home/atuin/b133ae/b133ae34`). Connect with `ssh helma`. Helma
rate-limits new ssh connections ("Not allowed at this time"), so reuse one:

```bash
ssh -o ControlMaster=auto -o ControlPath=~/.ssh/cm-%C -o ControlPersist=4h helma true
```

After that, every `ssh -o ControlPath=~/.ssh/cm-%C helma '...'` goes through
the open connection. In zsh, do not keep ssh options in one string variable
(`ssh $OPTS`): zsh does not split it, and ssh fails before reaching Helma.

| Path | Content |
|---|---|
| `ALF/` | `fractals` branch, built with `configure.sh HELMA MPI`; `Analysis/ana.out` |
| `runs/g{gen}/U{U}_th{Theta}_cb{T,F}/` | production run directories |
| `runs/table.csv` | the plan: per run gen, M, U, Theta, checkerboard, Nwrap, ranks, NSweep, bins, estimated walltime and core-hours |
| `lists/g23.txt, g4.txt, g5.txt` | Slurm array index -> run directory |
| `jobids_g23.txt, jobids_g4.txt, jobids_g5.txt` | Slurm job IDs |
| `slurm_logs/` | Slurm stdout; each run also has `campaign.log` (start/end, bins before/after) and `alf_stdout.<jobid>.log` |
| `scripts/` | `make_run.py`, `setup_campaign.py`, `run_array.sh`, `run_packed.sh`, `status.sh` |
| `analysis/` | `collect.py`, `convergence.py`, `scaling.py`, `run_all.sh`, plus copies of `sierpinski.py` and `sierpinski_analysis.py` |
| `tests/` | short test runs (gen 3, 4, 5 at U = 8); use them to try the scripts |
| `README.md` | short overview of the same |

Python: Helma's system `python3` has no numpy. Use the user's venv
`$WORK/Software/venvs/general_python/bin/python3` (numpy, matplotlib).
`run_all.sh` uses it by default. Do not install anything into it.

## 3. The runs

All runs use these settings:
- projective (`Projector = .T.`), `Mz = .T.`, trial in the Lieb sector;
- `ham_chem = 0`, `Dtau = 0.05`, `Beta = 2` (measurement window);
- `Symm = .T.`, `Ltau = 0`.

| gen | M | N_A / N_B | checkerboard | ranks | sweeps per bin | bins | Slurm |
|---|---|---|---|---|---|---|---|
| 2 | 24 | 15 / 9 | F | 1 | 400 | 41 | 1658185 (packed with gen 3) |
| 3 | 69 | 42 / 27 | F (+ one T run) | 3 | 50 | 41 | 1658185 |
| 4 | 204 | 123 / 81 | T | 48 | 6 | 26 | 1658186_[1-10] |
| 5 | 609 | 366 / 243 | T | 48 | 1 | 14 + 14 (two chunks) | 1658187 then 1658188 (aftercorr) |

- **Theta:** 20 for all U, plus Theta = 30 at U = 8 and 10 (convergence check).
- **Nwrap:** 5 everywhere, except 3 for gen 2-3 at U >= 8.
- **Checkerboard check:** `runs/g3/U8_th20_cbT` pairs with `runs/g3/U8_th20_cbF`.
- **Array index** (gen 4 and gen 5):
  - 1-6 = U 1..6, Theta 20
  - 7 / 8 = U 8, Theta 20 / 30
  - 9 / 10 = U 10, Theta 20 / 30

**Gen-5 cost:** a sweep takes at least about 30 min per rank, so each gen-5
chain has only 28 sweeps (one sweep per bin). Thermalization is therefore the
main systematic risk at gen 5 (see section 6).

**Core-hour budget:** the user's limit is about 20k core-hours. The plan is
about 11k if a gen-5 sweep takes 40 min, and about 16k if it takes 60 min.
Do not submit more work without asking the user.

## 4. Check progress first

```bash
bash $WORK/fractals/scripts/status.sh
```

This prints the bins written per run against the target, the last
`campaign.log` line, and the Slurm state. Runs append bins, so partial runs
are analysable. To measure the real gen-5 sweep time, use the time between
successive lines of `runs/g5/*/Ener_scal` (stat each file's mtime or watch it
grow). The Theta = 2 timing job 1658161 (`tests/g5_U8_th2_cbT_48r`, files
`t_start` and `t_end`) also measures it: its cost per sweep x 7 gives the
cost at Theta = 20.

## 5. Run the analysis

```bash
bash $WORK/fractals/analysis/run_all.sh            # default: skip 1 bin, gen 5 skips 4
bash $WORK/fractals/analysis/run_all.sh --skip5 6  # warm-up sensitivity, gen 5
bash $WORK/fractals/analysis/run_all.sh --skip 3   # warm-up sensitivity, gen 2-4
```

`run_all.sh` runs three scripts in order:

1. **`collect.py`** reads the raw bins of every run directory under `runs/`
   and computes jackknife estimates with sign reweighting. It writes
   `analysis/results.csv`, one row per run, with gen, M, L = 2^gen, U, Theta,
   cb, nbins and every value with its `_err`. Per run it also writes
   `cm_r.dat` (full correlation) and `cm_r_conn.dat` (connected correlation)
   into the run directory. It does not need `ana.out` (`--ana` runs it anyway).
2. **`convergence.py`** writes `analysis/convergence.csv` and prints every
   Theta 20 vs 30 and checkerboard F vs T pair that differs by more than 2σ.
3. **`scaling.py`** writes `analysis/figs/*.png` and `analysis/summary.md`.
   For each (gen, U) it uses one run: the largest Theta, with the production
   checkerboard choice preferred. The figures:
   - `fss_mB.png`, `fss_mA.png`: m vs 1/L, one panel per U, linear fit
     (3 largest L) and quadratic fit (all L);
   - `fss_SAF.png`: the same for the connected S_AF;
   - `fss_SAF_loglog.png`: connected and full S_AF vs L on log-log axes,
     with an L^(-d_f) guide line;
   - `msg_r_semilog.png`, `msg_r_loglog.png`: radial staggered correlation
     for the largest generation, full and connected;
   - `D_vs_U.png`: double occupancy vs U for all generations.

### Quantities in results.csv

m_i = <n_up - n_dn>_i; eps_i = +1 on A (sites 1..N_A) and -1 on B.

| Column | Meaning |
|---|---|
| `m_A`, `m_B` | sublattice averages of m_i (m_B is negative: antiparallel) |
| `m_stag` | (1/M) sum_i eps_i m_i |
| `n_A`, `n_B`, `D`, `D_A`, `D_B` | density and double occupancy <n_up n_dn> |
| `E`, `E_per_site`, `Kin`, `Pot` | energy (Hubbard form K + U sum n_up n_dn) |
| `Part` | particle number, must equal M |
| `S_AF` | (1/M²) sum_ij eps_i eps_j <m_i m_j>, full correlation |
| `S_AF_conn` | the same with <m_i><m_j> subtracted; **use this for the order question** |
| `S_F_conn` | connected uniform structure factor, exactly 0 in the sector (sanity check) |
| `Stot2` | <S_tot²> = (3/4) sum_ij SpinT_ij; compare `Stot2_exact` = S(S+1) |
| `sumrule` | N_A m_A + N_B m_B - (N_A - N_B), exactly 0 |
| `Mz2_dev` | sum_ij <m_i m_j> - (N_A - N_B)², exactly 0 |
| `sign` | average sign, exactly 1 |
| `prec_green_max`, `acceptance` | from `info` |
| `running` | the run is still in progress (RUNNING file present) |

`collect.py` prints warnings for any precision above 1e-8, sign ≠ 1 or sum
rule ≠ 0. **Sum rule ≠ 0 or sign ≠ 1 means a real bug: stop and report it.**

## 6. How to judge the data (do these in order)

1. **Health checks.**
   - `sumrule`, `Mz2_dev` and `S_F_conn` must be zero to about 1e-10, and
     `sign` must be 1.
   - `Part` must equal M.
   - `Stot2` should be close to `Stot2_exact`. It is not exactly conserved by
     the M_z decoupling at finite Dtau, so a few-percent deviation is normal.
   - Precision: gen-3 tests had up to 2e-7 with cb = F, Nwrap = 5, U = 8,
     which is harmless. Above about 1e-5, distrust that run.
2. **Warm-up.**
   - Compare `results.csv` from `--skip5 4` and `--skip5 6`. Gen-5 values
     that shift by more than 1σ are not thermalized; say so.
   - Also plot the bin series, e.g. E or m_B per bin from `SpinZ_local`
     (the reader is in `collect.py`), for gen 5 at U = 10, and look for drift.
3. **Projection length.** Read `convergence.py`'s output. At gen 2 the
   earlier benchmark found Theta = 10 not converged for U >= 8, while
   Theta = 20 vs 30 agreed within errors. If Theta 20 and 30 differ by more
   than 2σ at gen 4-5, the large-U points are not converged; mark them and
   prefer the Theta = 30 values (`scaling.py` already does).
4. **Statistics.**
   - With 4.6% of comparisons expected above 2σ by chance, one flag among
     about 50 is fine; a pattern (the same quantity at every gen) is not.
   - Bins of 1 sweep are correlated. Rebin by grouping bins (blocks of 2-4)
     and check that the errors do not grow by more than about 30%. If they
     do, quote the rebinned errors.
5. **The order question.** For each U:
   - Does m_B fall toward zero, roughly linearly in 1/L or faster, or does
     it saturate?
   - Is the log-log slope of S_AF(conn) between the two largest L close to
     -1.585 (short range) or close to 0 (long range)? The gen-3 to gen-4
     test at U = 8 gave about -1.6, but with only 2 bins per run.
   - Look at the connected m_sg(r) at gen 5. Exponential decay (straight on
     the semi-log plot) means short range; a plateau means long range.
   - Compare both fits. With 4 generations (L = 4..32) the extrapolation is
     weak: the quadratic fit has 1 degree of freedom, and the fit errors do
     not include the choice of fit form. If the linear and quadratic
     intercepts disagree by more than their errors, say "inconclusive".
   - A possible U-driven change: the sign of the slope or the intercept
     changing between small and large U.
6. **Earlier gen-2 results** (`Scripts_and_Parameters_files/Sierpinski/benchmark_gen2/REPORT.md`
   on the branch): D(U) matched Conte et al., Quantum 8, 1469 (2024), within
   0.002. Their m_A violates the Lieb-sector sum rule; ours satisfies it.
   Your gen-2 D values should reproduce that table.

## 7. What to report back

- Which runs are complete: bins per run, and any still running or failed
  (check `slurm_logs/` and `alf_stdout.*.log` for errors).
- Health-check results and any warnings.
- `convergence.py` flags.
- Warm-up sensitivity.
- The summary table per U: m_B and S_AF(conn) extrapolations, both fits, the
  log-log slope and your verdict, with honest uncertainties.
- The figures.
- Core-hours used:

  ```bash
  sacct -u $USER -S 2026-12-15 -X --name=sierp_test,sierp_t5,sierp_g23,sierp_g4,sierp_g5c1,sierp_g5c2 -o JobName,State,Elapsed,AllocCPUS,CPUTimeRAW
  ```

  CPUTimeRAW is in core-seconds.

## 8. Do not

- Delete or overwrite run directories. ALF appends bins and restarts from
  `confout_*`, and a resubmission must use the same rank count (48 for gen 4
  and gen 5).
- Touch anything outside `$WORK/fractals`, or the user's other jobs in the
  queue.
- Commit or push to git, or submit new jobs (for example a third gen-5 chunk:
  the command is in `$WORK/fractals/README.md`), without asking the user.
