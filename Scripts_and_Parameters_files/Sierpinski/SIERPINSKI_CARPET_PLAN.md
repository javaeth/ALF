# Plan: Sierpinski carpet lattice in ALF

Goal: add the Sierpinski carpet as a lattice for the Hubbard model, next to the existing decorated Sierpinski gasket (`Lattice_type = "Sierpinski"`, `Prog/Sierpinski_mod.F90`). The carpet should use the same design: the whole open cluster is one unit cell, and every site is one orbital.

## 1. How the carpet lattice is defined in the literature

**The fractal.** Start from a square. Divide it into a 3×3 grid of nine squares and remove the central one. Repeat this on each of the 8 remaining squares. Generation $n$ has $8^n$ squares of side $L_f/3^n$. The Hausdorff dimension is $d_f=\ln 8/\ln 3\approx1.893$ ([Pullasseri et al., arXiv:2306.11793](https://arxiv.org/abs/2306.11793); [Fremling et al., arXiv:1906.07387](https://arxiv.org/abs/1906.07387)).

**Lattice versions.** Tight-binding and many-body papers put the sites in one of two places. In both, hopping is nearest-neighbour only on the parent square lattice, with bond length $a$, and the boundaries are open.

| Convention | Sites | Used in | $M$ for $n=1,2,3,4,5$ |
|---|---|---|---|
| **Dual ("site") carpet** | Centres of the $8^n$ remaining squares, i.e. the surviving sites of a $3^n\times3^n$ square lattice | Fischer, van Hooft et al., [arXiv:2104.11533](https://arxiv.org/abs/2104.11533) ("dual Sierpinski carpet"); Salib, Mains, Roy, PRB 2024; Ising/Potts studies with $8^n$ sites on a side of $3^n$ ([arXiv:1408.5595](https://arxiv.org/abs/1408.5595), [cond-mat/0303175](https://arxiv.org/abs/cond-mat/0303175)) | 8, 64, 512, 4096, 32768 |
| **Vertex carpet** | Corners of the remaining squares, on a $(3^n+1)\times(3^n+1)$ grid | Rojo-Francas et al., [arXiv:2401.16077](https://arxiv.org/abs/2401.16077) ("sites are the vertices"; their 5280-site carpet); Lage, Rappe, Latgé, [arXiv:2403.13774](https://arxiv.org/abs/2403.13774) ("mesh 2": 16, 96, 688) | 16, 96, 688, 5280, 41584 |

I checked the site counts above with a short script (section 6). The vertex numbers match both published counts.

**Membership as a digit test.** This is equivalent to the recursive removal, written as a formula: write $x,y\in\{0,\dots,3^n-1\}$ in base 3. Site or square $(x,y)$ belongs to the dual carpet unless, at some digit $k$, both $x_k=1$ and $y_k=1$. A vertex $(x,y)\in\{0..3^n\}^2$ belongs to the vertex carpet if it is a corner of at least one kept square.

## 2. Properties that matter for QMC

I computed these with the scratch script in section 6:

| $n$ | dual $M$ / bonds / degrees 2,3,4 | vertex $M$ / bonds / degrees 2,3,4 |
|---|---|---|
| 1 | 8 / 8 / 8,0,0 (an 8-ring) | 16 / 24 / 4,8,4 |
| 2 | 64 / 88 / 20,40,4 | 96 / 168 / 4,40,52 |
| 3 | 512 / 776 / 84,328,100 | 688 / 1272 / 4,200,484 |
| 4 | 4096 / 6424 | 5280 / 9960 |

* **Bipartite and balanced.** Both versions are subsets of the square lattice, so they are bipartite with the checkerboard colouring $(x+y)\bmod 2$. In every generation $N_A=N_B$. Unlike the gasket, there is **no Lieb ferrimagnet**: the Lieb ground state is a singlet, $S=0$. Half filling with `ham_chem = 0` is sign-free for repulsive $U$, and for attractive $U$ as well.
* **Zero modes, so the U=0 shell is open.** The U=0 spectrum has an exact degeneracy at $E=0$: 2, 4, 20 zero modes (dual, $n=1,2,3$) and 4, 8, 16 (vertex). The half-filled U=0 Slater determinant is therefore **not unique**. The gasket trial (`Ham_Trial_Sierpinski`) cannot be reused as is for projective runs (section 4, step 5).
* **Checkerboard.** Square-lattice bonds split into four families of mutually commuting bonds: x-bonds starting at even $x$, x-bonds at odd $x$, y-bonds at even $y$, y-bonds at odd $y$. Removing sites only removes bonds, so the families still commute. This gives `N_FAM = 4`, `Prop_Fam = 1`.
* **Cost.** ALF scales as $M^3\beta$, and $\beta$ grows with $M$ as well. Practical sizes are dual $n\le3$ ($M=512$) and vertex $n\le3$ ($M=688$). $n=4$ (4096/5280) is at the limit, comparable to a 64×64 square lattice in one cell without translation symmetry.

## 3. Design decisions

1. **Both conventions, selected by `Lattice_type`.** `"Sierpinski_carpet"` is the dual/site version: it is the standard one, the smallest, and has $8^n$ sites. `"Sierpinski_carpet_vertex"` is the vertex version, which matches 2401.16077 and 2403.13774. They share all the code except the site list.
2. **`L1` = generation, `L2` ignored**, as for the gasket.
3. **One unit cell with open boundaries.** `Latt%N = 1` and `Norb = M`. All bonds are intra-cell, `List(nb,3:4) = 0`. Fluxes and twists are rejected. Observables are then full $M\times M$ matrices, exactly as for the gasket, so `sierpinski_analysis.py` and the ALF analysis work unchanged.
4. **Reuse `Sierpinski_graph`.** The type already has `M`, `pos`, `bond`, `fam`, `sublat`. Add the carpet builder to the same module so that `Predefined_Latt`, `Predefined_Hop`, the Hamiltonian and `Analysis/Makefile` need no new dependencies. `N_A` becomes "number of sublattice-A sites" (= $M/2$ here).
5. **Site numbering.** Sublattice A, $(x+y)$ even, first, then B, each in row-major order. This matches the gasket convention "A sites first" and makes staggered quantities easy to evaluate.

## 4. Implementation steps

### Step 1: geometry, `Prog/Sierpinski_mod.F90`
* Add `public :: Make_Sierpinski_carpet` and `Sierpinski_carpet_M(gen, vertex)`.
* `Make_Sierpinski_carpet(gen, vertex, G)`:
  1. `Lside = 3**gen` (dual) or `3**gen + 1` (vertex). Build a logical mask `in(0:Lside-1, 0:Lside-1)`:
     * dual: `in(x,y) = carpet_keep(x,y,gen)`, the base-3 digit test;
     * vertex: loop over kept squares $(x,y)$ and set `in` at the four corners `(x+dx, y+dy)`.
  2. Number the A sites, then the B sites, into `id(x,y)`. Set `G%pos = [x,y]` (bond length 1) and `G%sublat`.
  3. Bonds: for every site add `(x,y)–(x+1,y)` if both are in, with `fam = 1 + mod(x,2)`, and `(x,y)–(x,y+1)` if both are in, with `fam = 3 + mod(y,2)`. Store `bond(nb,:) = [A-site, B-site]`.
* Keep `Make_Sierpinski` (gasket) untouched.

### Step 2: lattice, `Prog/Predefined_Latt_mod.F90`
* New cases `"SIERPINSKI_CARPET"` and `"SIERPINSKI_CARPET_VERTEX"`. Check `L1 >= 1`, warn for `L1 >= 5` (M > 30000), then call `Make_Sierpinski_carpet`.
* `Norb = M`, `N_coord = 2`, `Orb_pos_p = G%pos`.
* Use one square cell larger than the cluster: `a1_p = [2*Lside, 0]`, `a2_p = [0, 2*Lside]`, `L1_p = a1_p`, `L2_p = a2_p`. This is the same trick as the gasket, so `Latt%N = 1`.

### Step 3: hopping, `Prog/Predefined_Hop_mod.F90`
* Generalise `Set_Default_hopping_parameters_Sierpinski` to take the lattice type, or add `..._Sierpinski_carpet` as a thin copy. Copy the bonds as before with `T = -Ham_T`. Use `N_FAM = maxval(G%fam)` (3 for the gasket, 4 for the carpet) and size `List_Fam` by `maxval(L_Fam)`, not `N_bonds/3`. The carpet families have unequal lengths, so the current `G%N_bonds/3` would overflow.
* Same checks as before: no fluxes, and `Norb == M`.

### Step 4: Hubbard Hamiltonian hooks, `Prog/Hamiltonians/Hamiltonian_Hubbard_smod.F90`
Every `str_to_upper(Lattice_type) == "SIERPINSKI"` test (info output, hopping dispatch, trial, local observables, pair correlation) must also cover the carpet. Add one logical helper, `Is_fractal_cluster()`, that is true for the three types, and use it for the observable and pair-correlation blocks. Keep the gasket-only parts (Lieb spin $S=(N_A-N_B)/2$, `Sierpinski_N_A`) behind the gasket test. For the carpet, write $N_A=N_B=M/2$ and $S=0$ to `info`.

### Step 5: trial wave function for `Projector = .T.`
*Implemented: option 1 only. `Mz = .F.` projective runs at half filling stop with the open-shell error. Use `N_part_Sierp` for a closed-shell filling, or run at finite temperature.*
The U=0 half-filled shell is open (section 2), so a plain U=0 trial is degenerate. Options, in order of preference:
1. **Reuse the existing self-consistent HF trial** (`ham_U_trial > 0`) with a **Néel / staggered seed** and $N_\uparrow=N_\downarrow=M/2$. The antiferromagnetic HF state lifts the zero-mode degeneracy and is unique for any $U_{\rm trial}>0$. This needs `Mz = .T.`. Check that the HF gap at $M/2$ is clearly nonzero, and stop with an error if it is not.
2. For `Mz = .F.` and the SU(2) symmetric trial: use U=0 with a tiny bond-dependent hopping perturbation $t\to t(1+\epsilon\,\delta_{\rm fam})$ that splits the zero modes. Report the resulting gap in `info`. This is only acceptable if the gap is $\gg 1/\Theta$. Otherwise refuse projective mode for this case.
Generalise `Sierpinski_N_part_spin()` so the default is `M/2` for the carpet, and keep `N_part_Sierp` as the override.

### Step 6: Python tools, `Scripts_and_Parameters_files/Sierpinski/`
* `sierpinski_carpet.py`: generator with the same numbering as the Fortran. `python3 sierpinski_carpet.py GEN BETA [--vertex]` prints the U=0 energies (finite-T kinetic energy, projective ground-state energy with the step-5 trial) for the checks.
* Extend `sierpinski_ed.py` (or add a carpet variant) for the dual $n=1$ 8-site ring and the vertex $n=1$ 16-site cluster at half filling. 16 sites at $N_\uparrow=N_\downarrow=8$ has $12870^2\approx1.7\times10^8$ states, which needs Lanczos on the $S_z=0$ sector. Feasible with `scipy.sparse`, otherwise use only the 8-site ring.
* `sierpinski_analysis.py`: take $N_A$ from the sublattice info instead of the gasket formula. Add the staggered structure factor $S_{AF}=\frac1M\sum_{ij}\epsilon_i\epsilon_j\langle S_i\cdot S_j\rangle$, the natural order parameter here.

### Step 7: tests and checks (same table as the gasket README)
| Check | Reference |
|---|---|
| Site/bond counts for $n=1..4$, both versions | section 2 table |
| Each checkerboard family has no shared sites | assertion in `Make_Sierpinski_carpet` (debug build) |
| $n=2$, U=0, β=2, finite T, `Checkerboard=.F.` and `.T.`: Kin | exact diagonalisation from `sierpinski_carpet.py`; checkerboard within $O(\Delta\tau^2)$ |
| dual $n=1$ (8-ring), U=4, finite T and projective: E, Kin, Pot, D | ED |
| $n=2$ and $n=3$, U=4, half filling: average sign | 1 |
| Vertex $n=1$ is exactly the full 4×4 open square cluster (16 sites, 24 bonds; the removed square has no interior vertex): must equal a 4×4 open-boundary square-lattice result | ED / Lanczos |

### Step 8: documentation and parameters
* `README.md` gets a "Sierpinski carpet" section with a parameter example:
  ```
  &VAR_lattice
  L1 = 2, L2 = 1
  Lattice_type = "Sierpinski_carpet"     ! or "Sierpinski_carpet_vertex"
  Model = "Hubbard"
  /
  ```
* Add the lattice to the ALF documentation list of predefined lattices on this branch. Mention `N_coord = 2` and `N_FAM = 4`.

## 5. Physics to look at once it runs
* Néel order versus generation at half filling: does $S_{AF}/M$ extrapolate to a finite value? The carpet has $d_f\approx1.89$ and infinite ramification, unlike the finitely ramified gasket.
* Fate of the zero modes at $U>0$: local moments on the low-degree corner/edge sites. Compare the degree-2, -3 and -4 sites using `SpinZ_local`/`Docc_local`.
* Attractive U: reuse the on-site pair correlation that already exists for the gasket.
* Optional: π-flux carpet (2403.13774) or Hofstadter (2104.11533). This needs Peierls phases on intra-cell bonds, which the current one-cell design rejects. It would be a separate extension.

## 6. Scratch check used for section 2
```python
def keep(x, y, n):                  # base-3 digit test, dual carpet
    for _ in range(n):
        if x % 3 == 1 and y % 3 == 1: return False
        x //= 3; y //= 3
    return True
dual = [(x, y) for x in range(3**n) for y in range(3**n) if keep(x, y, n)]
vert = {(x+dx, y+dy) for x, y in dual for dx in (0, 1) for dy in (0, 1)}
# bonds: nearest neighbours (x+1,y), (x,y+1) inside the set
```
Results: dual M = 8, 64, 512, 4096, 32768; vertex M = 16, 96, 688, 5280, 41584. Both are bipartite with $N_A=N_B$. Zero modes at U=0: dual 2, 4, 20 and vertex 4, 8, 16 for $n=1,2,3$.
