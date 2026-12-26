# Implement the two-field non-Hermitian Z₂ gauge model in ALF

**Implementation and validation protocol.** The branch is `Z2`, created from local `master` at `224d0aa180e31ec8852c684845406e8182c46d0a`. Implement one Hamiltonian named `Z2_NH` for **both Square and Triangular**. The first release is a correctness reference for small systems in ALF's projector mode. Keep the full kinetic exponential on each time slice. Defer performance work until all deterministic checks pass.

## Working agreement for every implementation agent

1. Read this entire file. In the repository root run `git status -sb`, `git branch --show-current`, `git remote -v` and `git merge-base --is-ancestor 224d0aa1 HEAD`. Continue from the latest integrated work on this branch. Never recreate the branch from master. Keep unrelated work, existing run directories and untracked reports intact. Use a fresh worktree for clean builds if necessary.
2. **Implement first.** Work in small local commits. Use separate worktrees for numerics, model/sampling and independent test code. Integrate their reviewed commits on `Z2`. Prepare tests alongside the source. Local checks are limited to source review, syntax and compilation. Never execute benchmarks or simulations on the local machine.
3. **Publish the complete implementation to origin.** Verify `git remote get-url --push origin` points to javaeth/ALF. Use `git push -u origin HEAD:refs/heads/Z2` and compare `git rev-parse HEAD` with `git ls-remote --heads origin refs/heads/Z2`. No force pushes, upstream pushes or changes to master.
4. **Only after the push**, use the configured SSH host `melmac`. Locate the work directory, create `Z2 Non-Hermitian` there and clone the branch from origin into its ALF subdirectory. Verify the SHA. Run all validation there, including the step 0 baseline in a separate worktree at 224d0aa1. Use a space-free symlink and logical working directory for ALF builds if necessary. Keep run data remote.
5. For each correction, commit and push to origin, fast-forward the remote clone, rerun affected checks and record the actual tested revision. Never push to upstream. If blocked, report the exact failure and remaining checks.

## Physics contract

Use an oriented representative $(i,j)$ of each undirected spatial bond $b$. Write $a=2b-1$ for $>$ and $a=2b$ for $<$. Each is an independent Pauli spin. The requested Hamiltonian and gauge generators are

$$
 H=\widehat K-h\sum_{a=1}^F X_a.
$$

$$
 \widehat K=g\sum_{b=(i,j),\sigma}
 (Z_{2b-1} c^\dagger_{i\sigma}c_{j\sigma}
  + Z_{2b} c^\dagger_{j\sigma}c_{i\sigma}).
$$

$$
 G_i=(-1)^{n_{i\uparrow}+n_{i\downarrow}}
 \prod_{b\ni i} X_{2b-1}X_{2b}=+1 .
$$

Here $N=L_1L_2$, $F=2N_b$. Use real signed $g$, $h\ge0$, Pauli eigenvalues ±1, two identical spins, one orbital per site. No chemical potential, independent bare hopping, plaquette energy, extra matter, Hubbard interaction or Gauss penalty. A matrix entry $K_{ij}$ multiplies $c_i^\dagger c_j$. The odd field therefore moves a fermion **from j to i**. Swapping the two fields on every bond transposes $K$, and the many-body swap obeys $SHS^{-1}=H^\dagger$. An individual history need not have symmetric matrices.

### Geometry and indexing

Call `Predefined_Latt(Lattice_type,L1,L2,Ndim,List,Invlist,Latt,Latt_unit)` from `Prog/Predefined_Latt_mod.F90`. Use periodic boundaries, require both lengths ≥2, check one orbital and $Ndim=N$. For each site in ALF order visit the following displacements in order, finding $j$ via `Latt%nnlist(i,dx,dy)`. Use `Invlist(i,1)` to map cell i to its matrix index and `List(index,1)` for the inverse map.

| Lattice_type | Displacements in primitive coordinates | Bonds | Fields per slice | Incident fields per site |
|---|---|---:|---:|---:|
| Square | (1,0), (0,1) | 2N | 4N | 8 |
| Triangular | (1,0), (0,1), (−1,1) | 3N | 6N | 12 |

Set `b=(i-1)*Latt_unit%N_coord+d` for direction index d starting at 1. Store endpoints and both incident-site lists. For length 2 keep parallel periodic bonds as distinct physical links with independent fields. Accumulate contributions with `+=` in pseudocode, including when another bond already filled that matrix entry. Never deduplicate by sorting endpoints. A single isolated triangle or square used below is a test graph, distinct from a periodic cluster.

### Physical trial state and projection time

Use a simple Gauss-invariant trial state. This is a proposed baseline choice, and filling is a user input. For $p=\texttt{N\_part}$ particles **per spin**, take the first p distinct ALF sites as occupied. Set both real Slater matrices to the corresponding columns of the identity, identical for both spins. Put every gauge spin in $|+x\rangle=(|+z\rangle+|-z\rangle)/\sqrt2$.

Every site is empty or doubly occupied, so each local fermion parity and each X eigenvalue is +1. Conjugation by $G_i$ flips the incident Z fields and the fermion at i. These signs cancel in every hopping term. Both split factors commute separately with every $G_i$. This enforces the physical sector on both boundaries and throughout projection without auxiliary projection fields. A generic delocalized Slater determinant paired with this gauge state would lose that guarantee. Require a new proof or explicit gauge projection for any later trial replacement.

Use $m=\Theta/\Delta\tau$ a positive integer, $M=2m$, `Thtrot=m`, `Ltrot=M`. Measure once at the cut between m and m+1. Both sides use $e^{-\Theta H}$. There is no additional Beta window. Fixed particle number selects a conserved sector. Verify convergence within it by changing Θ and the trial site subset in tests. A unique real leading energy, a gap in real parts and nonzero overlaps on both sides are assumptions for ground-state interpretation. Neither pseudo-Hermiticity nor positive sampling alone proves them. Use finite-Θ reference values even in degenerate cases.

### Discrete measure and midpoint estimators

Use the symmetric step
$$
 U_\delta=T_{1/2}\,e^{-\delta\widehat K}\,T_{1/2},\qquad
 T_{1/2}=e^{(x/2)\sum_a X_a},\quad \delta=\Delta\tau,\quad x=\delta h.
$$
The only time discretization is between the kinetic and transverse terms. The full one-body slice is $B_t=\exp[-\delta K(z_t)]$. Start K at zero, add $+g z_{2b-1,t}$ at (i,j) and $+g z_{2b,t}$ at (j,i). Do not split K into an ordered product of bond exponentials.

> **Amendment, December 2026.** The production default is now the symmetric product of bond exponentials, selected by `Symm`. The full exponential of this plan remains available with `FullExponential=.true.` and is the reference for the anchors below. The requirements `Symm false` in this plan no longer apply to `Z2_NH`. See [bond splitting](testsuite/Z2_NH/README.md#bond-splitting-of-the-hopping-slice).

> **Amendment, 26 December 2026.** Each field now has its own transverse field, `Ham_h_gt` for the odd fields > and `Ham_h_lt` for the even fields <. Read h in this plan as the value belonging to the field a, so x and w depend on a. For unequal values $S H(h^>,h^<) S^{-1}=H(h^<,h^>)^\dagger$ replaces $SHS^{-1}=H^\dagger$. See [separate transverse fields](testsuite/Z2_NH/README.md#separate-transverse-fields).

> **Second amendment, 26 December 2026.** `Ltau=1` with a window `Beta` measures time-displaced nearest-neighbor propagators and the local spin correlation. The history then has (2Θ + Beta)/Δτ slices and m remains its middle. Requirements of `Ltau=0` in this plan no longer apply to `Z2_NH`. See [time-displaced observables](testsuite/Z2_NH/README.md#time-displaced-observables).

> **Third amendment, 26 December 2026.** `X_scal` with ⟨X^>⟩ and ⟨X^<⟩ per bond replaces the observable `Trans`, and loops of a single field replace the oriented fluxes. Where this plan checks Ener = Kin + Trans, use Ener = Kin − N_b(h^>⟨X^>⟩ + h^<⟨X^<⟩), where Kin is the sum of the two components of `Kin_scal`. See [observables of each field](testsuite/Z2_NH/README.md#observables-of-each-field).

For one temporal link let $w(s',s)=\cosh x$ for equal signs and $\sinh x$ for opposite signs. With normalized trial states the contribution of a complete history is
$$
 W(z)=2^{-F}e^{Fx}
 \left(\prod_{t=1}^{M-1}\prod_a w(z_{a,t+1},z_{a,t})\right)
 \det[P^T B_M\cdots B_1 P]^2.
$$
The prefactor comes from the two outer half steps and trial amplitudes. **No link from M to 1.** Only configuration-independent constants may be dropped in sampling. For log ratios use the number of unlike links times $\log\tanh x$ and twice the one-spin log absolute determinant. Restore $F(x-\log 2)+F(M-1)\log\cosh x$ for absolute log weights. Use stable log-cosh and tanh formulas. Treat h=0 separately in fixed-history calculations. Require h>0 for Monte Carlo sampling.

At the midpoint set
$$
 R=B_m\cdots B_1P,\qquad L=B_{m+1}^T\cdots B_M^T P,\qquad
 D=R(L^TR)^{-1}L^T,\qquad G=I-D .
$$
Build L by visiting M down to m+1 and applying each transpose to stored columns. Then $L^T=P^TB_M\cdots B_{m+1}$. This transpose is storage algebra. Replacing the physical left evolution by the adjoint gives the wrong answer. ALF's convention is $G_{ij}=\langle c_i c_j^\dagger\rangle$, so $\langle c_i^\dagger c_j\rangle=D_{ji}$. Never symmetrize G.

The cut passes through two transverse half steps. For each field use $s=z_{a,m},s'=z_{a,m+1}$. Inserting the operator between these halves gives
$$
 \bar Z_a=\frac{\langle s'|e^{xX/2}Ze^{xX/2}|s\rangle}{w(s',s)}
          =\frac{s+s'}{2\cosh x},\qquad
 \bar X_a=\frac{\langle s'|Xe^{xX}|s\rangle}{w(s',s)}
          =\begin{cases}\tanh x&s'=s,\\1/\tanh x&s'\ne s.\end{cases}
$$
Use a stable sech for large x. For h=0 only equal signs occur, $\bar Z=s$ and the transverse energy is exactly zero. Do not infer the expectation of X itself by dropping zero-weight kink histories at h=0. Report the energy contribution directly.

$$
 E_K=2g\sum_{b=(i,j)}(\bar Z_{2b-1}D_{ji}+\bar Z_{2b}D_{ij}),\qquad
 E_X=-h\sum_a\bar X_a,\qquad E=E_K+E_X,\qquad
 n=2\operatorname{tr}D/N .
$$
Report total energies and density per site. For very small positive x evaluate the unlike-link energy as $-[x/\tanh x]/\delta$. These are midpoint insertions, so using the raw field from just one slice would change the finite-step observable.

## Repository constraints

- On this base, `Prog/Operator_mod.F90:Op_set` checks Hermiticity then uses real eigenvalues and a unitary basis. `Op_exp`, multiplication routines and `upgrade_mod.F90:Upgrade2` rely on that representation. Removing the guard is unsafe. Even a single directed hop can be a nonzero nilpotent matrix. A change to one field generally changes the exponential of the entire K.
- Add an opt-in real dense projector path in ALF. Retain the legacy operator contract, including test `29-Op-validate-hermitian-fail`. Inspect `wrapur_mod.F90`, `wrapul_mod.F90`, `cgr1_mod.F90:CGRP` for ordering and storage. CGRP returns a phase and G. Its phase alone cannot supply the full determinant magnitude needed here. Keep `Wrapgr_mod`, `Upgrade2`, `Op_phase` and the standard UDV sweep out of the dense path.
- Use `Prog/Hamiltonians/Hamiltonian_Z2_Matter_smod.F90` for submodule conventions. Geometry examples are available via `git show c3ca42f5:Prog/Hamiltonians/Hamiltonian_Z2_Gauge_Tri_smod.F90` if that object exists. The latter is on another branch. Neither its single gauge field, trial determinant nor theta-field projection implements this model. No merge or dependency on that branch is necessary.

## Commit sequence and verification

Each heading is a suggested commit subject. Step numbers identify work packages. Prepare the source and tests first, then execute all checks in the remote clone following the working agreement. Steps 1, 2, 3, 5 and 6 can begin independently before remote validation. Step 4 needs 3. Step 7 needs 2–4. Integrate 8–10 in order. A worker can prepare the independent references and final comparison harness while the Fortran changes proceed.

### 0. Record reproducible baseline and test commands

Create `testsuite/Z2_NH/README.md`. Record the base SHA, compiler, BLAS/LAPACK and existing failures. Use a clean build with no stale objects from another branch. In Bash at the repository root run

```sh
source ./configure.sh GNU devel noMPI
make clean
make all
build=$(mktemp -d)
cmake -S testsuite -B "$build"
cmake --build "$build"
ctest --test-dir "$build" --output-on-failure
run=$(mktemp -d)
cp Scripts_and_Parameters_files/Start/{parameters,seeds} "$run/"
(cd "$run" && "$ALF_DIR/Prog/ALF.out")
```

Check the actual compiler flags. For numerical diagnostics append `-fno-fast-math` to GNU flags after configuration and use the same flags in the test build. Check `configure.sh` and `.github/actions/alf_test/action.yml` for platform differences. Repeat the stock build too. Add a short legacy Hubbard projector regression by copying Start to a fresh directory, enabling Projector, setting a positive Theta, and selecting Ltau=0. Record the input and outputs for step 6. Save the seeded Hubbard scalar results outside Git. Repeat this baseline after the driver changes.

### 1. Add independent finite-projector reference calculations

In `testsuite/Z2_NH/reference.py` use NumPy and SciPy, documenting the test dependencies. Construct tiny graphs from explicit edge lists. Work in a fixed (p,p) occupation basis times all Z bits. Build each directed fermion matrix element via annihilation then creation, including the fermion sign. X flips one bit with coefficient −h. Construct each gauge generator as a parity times the incident bit flips. Check $G_i^2=1$, commutation with H, the trial eigenvalues, $H^T=SHS$ and a nonzero antisymmetric part for generic g. Verify the sector on the propagated ket and bra.

Compute two references independently of the sampler. First apply the exact exponential to the trial and compare with repeated split steps. Use sparse exponential actions for larger bases. For the stored left column apply the transpose of the generator or step. Second enumerate all short Z histories, use `scipy.linalg.expm` per K and direct determinants, and sum the normalized midpoint observables. Compare enumeration to the split-step many-body result at identical δ and Θ. Include an intentionally incorrect left evolution as a negative control.

Regression anchors below use isolated cycles oriented 1→2→…→N→1 as ordered endpoint pairs, p=1 on site 1, g=0.8, h=0.55 and Θ=δ=0.25. M=2. The denominator includes the boundary prefactor. The last column is the erroneous squared norm of the propagated right ket.

| Graph | Histories | Correct denominator | Total kinetic energy | Total transverse energy | Wrong denominator |
|---|---:|---:|---:|---:|---:|
| Triangle | 4,096 | 5.27919115126646 | −0.109265081123687 | −3.28876198171398 | 5.89389805099331 |
| Square | 65,536 | 9.14844558063012 | −0.107045231145274 | −4.38893694838047 | 10.2146554870745 |

These numbers were cross-checked during planning by summing histories and independently acting on gauge-indexed two-spin amplitudes. Reproduce them within $10^{-10}$. Include a longer asymmetric history with noncommuting slices and p≥2 to test signs and matrix ordering beyond scalar overlaps. Do not equate finite-step results with exact continuous-time energy.

### 2. Build square and triangular two-field bond tables

Add `Prog/Z2_NH_model_mod.F90` with testable routines for endpoint construction, K assembly, trial construction and field indexing. Keep these routines independent of the driver, with an explicit-endpoint entry point for tiny test graphs. Register each new ordinary module in `Prog/Makefile:SRCS`. For compiled tests extend `testsuite/Prog.tests/CMakeLists.txt` following its object linking, flags and include paths. Check the generated dependency graph with a clean build.

Test 2×2, 2×3, 3×3 and 3×4 periodic clusters of both types. Compare the neighbor displacements to an independent modular-coordinate implementation. Assert the table counts, no self-links, correct wraparound, star sizes and two endpoints per field. For all + signs verify row sums 4g and 6g respectively. Flip each field separately, check precisely one matrix entry changes by −2g times its old sign, and that its partner is unchanged. Check $K(\mathrm{swap}\ z)=K(z)^T$ and $K(z^{(i)})=S_i K(z) S_i$ for a star flip, with $S_i$ diagonal, −1 at i and +1 elsewhere. Test the trial orthonormality and parity.

### 3. Implement a general real dense slice exponential

Add `Prog/Dense_projector_mod.F90` with a double-precision `slice_exp(K,dt,B,status)` independent of Hamiltonian globals. One baseline algorithm is scaling and squaring with a converged Taylor series. Scale A=−dt K by powers of two until its matrix 1-norm is ≤0.5. Start term and sum at identity. Iterate `term=matmul(term,A_scaled)/k`, accumulate, and stop once the term norm is below machine epsilon times the sum norm. Enforce an iteration cap of 64, check convergence and finite values, then square the result once per scaling. Use a separate output temporary. Fail with context on overflow or invalid input. No Hermitian solver, eigenvector inversion or projection onto the symmetric part.

Check zero, diagonal, strictly triangular nilpotent, nonsymmetric defective, large-norm and random periodic K against SciPy. On one bond equal signs must give cosh and signed −sinh entries. Opposite signs must yield a real rotation with cosine and signed sine entries. Test $B(-\delta)B(\delta)=I$, $B(K^T)=B(K)^T$, and the derivative at zero. Target relative error ≤$10^{-11}$ on small well-conditioned examples.

### 4. Stabilize both projector halves and return the full log determinant

Extend the dense module with `project(B,P,m,logabsdet,G,status)`. Use shapes B(N,N,M), P(N,p), G(N,N). Recompute from scratch. For each half start Q=P and scale accumulator zero. At each slice multiply by B or its transpose in the order above. Use thin QR via LAPACK DGEQRF and DORGQR. Add the sum of log absolute diagonal entries of the triangular factor **before** overwriting it with Q. Check INFO and workspace queries. For p=0 return logabsdet=0 and G=I. Test p=N too.

Form the p×p overlap $C=Q_L^T Q_R$. Use pivoted DGETRF. Add both scale accumulators and the log absolute LU diagonal sum to obtain the one-spin log determinant magnitude. For G solve $CY=Q_L^T$ by DGETRS, then set $G=I-Q_R Y$. A singular overlap gives a zero-weight proposal and no G. Fail loudly on invalid LAPACK arguments, loss of rank during propagation, nonfinite results or unresolved numerical instability. Never regularize a determinant or reject a proposal solely because a finite weight is small. Track solve residuals and conditioning in diagnostic tests.

Compare to direct products on short histories at multiple cuts, including different left/right slices, p=1, p>1 and both signs of a one-spin determinant. Verify idempotence of D, trace p and a case with $D\ne D^T$. Compare long diagonal products to analytic log weights even when direct multiplication overflows. Swap all fields **and reverse time** to transpose the total product and preserve the weight. Swapping alone need not preserve a history weight.

### 5. Add open-time gauge weights and reversible proposals

Add testable routines in `Prog/Z2_NH_sampling_mod.F90`. Store a history as integer `z(F,M)` with exact ±1 values. Provide log gauge weight, a proposal routine and a log Metropolis test. Use ALF `Random_Wrap` in production and injected draws in unit tests.

- Draw independent fair signs at every bond, direction and time slice using the seeded ALF RNG. On restart use the stored history and RNG. Reject malformed or zero-weight restart data with a clear error.
- Require h>0. Visit each (field,time) once in sequence and independently propose a single sign flip with probability 1/2. With h=0 there is no way to change a time-independent configuration by local flips. At small positive h, test mixing separately.
- For each attempt compute the temporal weight ratio b and squared fermion determinant ratio f. With `GaugeScreen` enabled, apply the gauge test first and use acceptance probability min(1,b) min(1,f). Otherwise use min(1,b f). Reject exactly zero new weight. Record attempts with `Control_upgrade`. Recompute the midpoint after the scan.

Exhaust a one-bond short history space. Check each local kernel for detailed balance including self transitions, test the composed sweep for stationarity and compare endpoint and interior ratios to direct products. Verify only one temporal link touches each endpoint. At h=0 test fixed histories and reject requests for sampling.

### 6. Add the opt-in projector dispatch to ALF

Keep this change independent of the model name. In `Prog/Hamiltonian_main_mod.F90` add nopass bindings on `ham_base` for `dense_field_count()` (default 0), `dense_start()` and `dense_sweep(G)` (default errors if reached). A positive count selects the real dense path. In this path require Projector, Symm false, one flavor, two colors, real identical orthonormal trial matrices, and allocated zero-length `Op_T(0,1)`, `Op_V(0,1)`. Retain the existing validation for ordinary models. Express the new assumptions explicitly in validation.

In `Prog/main.F90` use these integration points in execution order.

1. After `ham%Ham_set` and validation, determine the mode and validate supported QMC settings. Keep the original N_op for the operator checks and flavor setup. Use the dense field count for `nsigma%make` and set all types and flip protocols to 1 without indexing empty Op_V. Keep ALF's seeds, `ham%Hamiltonian_set_nsigma` and `nsigma%in`.
2. Branch around `set_default_values_measuring_interval` and the generic sequential ranges for dense mode. With Ltrot=2*Thtrot the ordinary defaults would create an empty window. Require default LOBS inputs and set the effective cut to m. Skip `Hop_mod_init` and `Wrapgr_alloc` for this path. Preserve parameter output, `Control_init`, `ham%Alloc_obs` and CPU limits.
3. Isolate legacy stabilization allocation, initial WRAPUL/CGR, update-scheme setup and associated logging behind the legacy branch. Allocate GR in both paths. Call `ham%dense_start()` after field read and before the first sweep. Keep a single common bin loop. At the top of the NSW loop, when dense, call `ham%dense_sweep(GR)`, set phase to complex +1 and MC weight to 1, call `ham%Obser(GR,Phase,Thtrot,Mc_step_weight)` once and cycle the NSW loop. Preserve `Init_obs`, `Pr_obs`, checkpoint output and bin timing. Never fall through to a second sweep.
4. Match all allocations with cleanup. Guard legacy UDV, scratch arrays, Langevin method calls and cleanup. Keep the common WF, GR, field, control, MPI, finish-time and RUNNING-file lifecycle. For dense mode supply initialized scheme labels to `Control_Print` or use a dedicated summary. Avoid calls on uninitialized objects.

Run existing CTest, the seeded stock example, and a legacy projector case against the baseline after registration. Check identical inputs give baseline observables within floating-point tolerance. Exercise the new dispatch via a small test double or the integration test in step 8.

### 7. Combine the model, dense weights, sampler and midpoint observables

Connect the modules in steps 2–5. Implement `evaluate_history(z,bonds,g,h,dt,P,logW,G,status)` and `measure_midpoint(z,bonds,g,h,dt,G,energies,density)`. Keep both callable by tests without starting ALF. Use real double precision internally. In Fortran prefer names such as `coupling_g` and `green`, since g and G are the same identifier. Likewise distinguish m from M and L from lattice lengths. Return a separate flag for exact zero weight. For accepted states always provide a valid G.

```text
evaluate_history
    validate signs, dimensions and open temporal links
    for t = 1..M
        K = assemble_from_scratch(bonds, z(:,t), g)
        B(:,:,t) = slice_exp(K, dt)
    project(B, P, M/2) -> logabsdet, G, status
    return log_gauge + 2*logabsdet, G, status

sequential sweep
    cache slice exponentials and stabilized left suffixes
    for each time slice
        test individual field flips using the current slice and right prefix
        commit each accepted sign and its exponential immediately
        advance the stabilized right prefix with the final slice
    project the accepted slices at the midpoint and update logW
```

Compare Fortran output to step 1 on fixed histories for both cycles and periodic geometries. Check each update against independent full ratios, including rejection followed by acceptance. Flip a spatial star at **all** times and verify invariance of W and energies and covariance of G. Verify the determinant is squared exactly once. Exhaust both two-slice cycles through the Fortran evaluator, summing with a stable common scale. Reproduce the table within $10^{-10}$. Skip zero-weight terms without evaluating singular Green functions. For g=0 check the summed denominator $e^{2\Theta hF}$, $E_K=0$, $\langle E_X\rangle=-hF$ and density $2p/N$. For h=0 compare to a direct static sum. Test small positive h separately.

### 8. Register Z2_NH and connect ALF I/O

Create `Prog/Hamiltonians/Hamiltonian_Z2_NH_smod.F90` and add a single `Z2_NH` entry in `Prog/Hamiltonians.list`. Use `submodule (Hamiltonian_main) ham_Z2_NH_smod`, an extending type, `module subroutine Ham_Alloc_Z2_NH`, and the generated `#include "Hamiltonian_Z2_NH_read_write_parameters.F90"`. Copy the parameter marker syntax from Z2_Matter, including commented declarations for inherited variables such as Projector, Symm and N_SUN. Set N_FL=1. Bind `write_parameters_hdf5` under HDF5. Regenerate through make, checking `Prog/parse_ham.py` and `parse_ham_mod.py` if needed. Do not edit the generated cases, interfaces or readers. Use a clean regeneration after changing parameter blocks.

Implement these callbacks.

- `Ham_Set` calls generated `read_parameters`, validates inputs, builds geometry, allocates empty operator arrays and both WF arrays via `WF_alloc` in `WaveFunction_mod.F90`, sets P and initializes Degen to a documented unused value. Log lattice, bond count, field order, g, h, p, occupied trial sites, trial gauge state, dt, Θ, M and measurement cut on the group leader.
- `dense_field_count` returns F. `Hamiltonian_set_nsigma` leaves `Initial_field` unallocated for the standard seeded Ising draws in `Fields_in`. `dense_start` validates `nsigma%f` **after** ALF restart handling, converts to integer signs and evaluates the initial weight. Check exact ±1 and zero imaginary parts explicitly. The existing type-1 check in `Fields_mod.F90` alone can admit zero. Require a compatible model, shape, lattice and indexing on restart. Store and check a versioned metadata companion to the checkpoint if the format lacks these values.
- `dense_sweep` runs step 7, writes the accepted signs back to `nsigma%f`, and returns the complex ALF array `GR(:,:,1)` with zero imaginary part. Use the same state for measurement and `nsigma%out`. Keep the RNG sequence under ALF's seed and checkpoint handling.
- `Alloc_obs` uses `Obser_Vec_make` on four length-one scalars named `Ener`, `Kin`, `Trans`, `Density`. `Obser` calls the tested midpoint routine, increments each counter and average-sign accumulator once, and adds each value with unit phase and weight. Use inherited `Init_obs` and `Pr_obs`. Confirm bin counts, normalizations and file names in both the raw output and analysis. Validate Gauss law with the explicit operator tests, never a hard-coded measured +1.

Require `Model='Z2_NH'`, either lattice, finite couplings, h>0, positive finite Dtau and Theta, Θ/Dtau integral within floating-point tolerance and safe integer bounds. Use a missing-value sentinel for N_part and require explicit 0≤p≤N. Require Projector true, N_SUN=2, Symm false, NSweep and NBin positive, Nwrap positive or unset, Sequential true, Ltau=0 and default measurement ranges. Reject Propose_S0, generic global/τ moves, Langevin, HMC, all MALA modes, tempering and incompatible replica paths. Check enabled flags rather than inactive default counts. Use ALF's `Terminate_on_error` and name the rejected option. Exercise invalid settings and ensure other Hamiltonians retain their supported modes.

### 9. Ship runnable inputs and verify both periodic lattices

Create `Scripts_and_Parameters_files/Z2_NH/{Square,Triangular}/parameters`. Use this smoke input twice, changing only Lattice_type. Include or copy the tracked `Scripts_and_Parameters_files/Start/seeds` for each run. These short runs test plumbing. The filling and projection length are examples.

```fortran
&VAR_ham_name
 ham_name='Z2_NH'
/
&VAR_lattice
 Model='Z2_NH', Lattice_type='Square', L1=3, L2=3
/
&VAR_Z2_NH
 Ham_h_gt=0.55d0, Ham_h_lt=0.55d0, N_SUN=2, N_part=3,
 Dtau=0.125d0, Theta=0.25d0, Projector=.true., Symm=.true.
/
&VAR_QMC
 NSweep=3, NBin=2, Sequential=.true., Ltau=0,
 LOBS_ST=0, LOBS_EN=0, Propose_S0=.false.,
 Global_moves=.false., Global_tau_moves=.false.
/
```

```sh
for lattice in Square Triangular
do
    run=$(mktemp -d)
    cp "Scripts_and_Parameters_files/Z2_NH/$lattice/parameters" "$run/"
    cp Scripts_and_Parameters_files/Start/seeds "$run/"
    (cd "$run" && "$ALF_DIR/Prog/ALF.out")
    printf '%s %s\n' "$lattice" "$run"
done
```

Add an automated test in `testsuite/Z2_NH/` invoked from CTest under the appropriate build conditions. Assert N=9, M=4, F=36 or 54, phase +1, finite observables, density 2/3 and per-bin Ener=Kin+Trans to file precision. Repeat at g=0. Confirm that h=0 fails before sampling. Compare an uninterrupted run against a split run with `confout_0` copied to `confin_0` in a fresh directory, including metadata and any HDF5 suffix. Check identical next histories and observables. Check that bad metadata and invalid signs fail before sampling. Run the normal serial build, MPI independent chains and HDF5 where available. Explicitly document any untested build variants.

### 10. Validate convergence and publish the reproducibility record

- On the isolated triangle and square, compare exact continuous evolution to split-step evolution at fixed Θ with δ, δ/2 and δ/4. Check for second-order convergence of generic nonzero errors before roundoff. Separately increase Θ at fixed small δ for a case with verified real isolated leading eigenvalue and trial overlaps. Compare left/right eigenvector observables against the projected limit. Allow nonmonotone convergence.
- On both periodic geometries test several nonsymmetric fixed histories with independent Python indexing and direct products. For a tractable exact enumeration, use a 2×2 square at h=0, where F=16 gives 65,536 static histories. For the triangular case use g=0 and the analytic link distribution, plus the interacting isolated triangle enumeration. Avoid full enumeration of large periodic spacetime volumes.
- Run multiple seeded chains with warm-up bins removed, report autocorrelation and blocked standard errors. Compare nontrivial measurements with independent references within a predeclared statistical tolerance, e.g. five combined standard errors. Investigate discrepancies without changing seeds to obtain a pass. Keep statistical runs separate from deterministic CI checks. Test positive and negative g, small and large positive h, and p=0,1,interior,N. For large h control δh before interpreting any fixed $g^2/h$ trend. A hard-core-boson comparison is a later physics benchmark.
- Repeat step 0, including the legacy Hermiticity rejection and stock projector regression. Add user documentation for the Hamiltonian, supported options, boundary state, limitations of trial overlap, parameter and observable units, and reproduction commands. Record reference versus observed values, tolerances, tested commit IDs, compiler flags and failures in `testsuite/Z2_NH/README.md`. Push the final documentation commit to origin and verify its remote SHA.

**Completion requires** both lattice choices through `Prog/ALF.out`, independent reproduction of both reference rows, correct Gauss sector and left propagation, passing acceptance/restart checks and no new legacy failures. Leave acceleration, delayed updates, specialized rank decompositions and performance benchmarking for a separate phase. Keep this dense implementation as a reference for that work.
