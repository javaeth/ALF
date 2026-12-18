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
Both extra hoppings default to zero. The models use two explicit spins,
zero chemical potential, a dense kinetic operator and a discrete spin
decoupling. Both `Pot` and `Ener` include the shift in
U (n_up − 1/2)(n_down − 1/2).

Set `L1 = L2 = L` with even L and `N_Phi = L*L/2` (enter the integer).
Omitting `N_Phi` selects this value automatically. Each site contributes
one forward path per axis and range, plus its Hermitian conjugate. On a
4×4 torus both distance-two paths reach the same site and their amplitudes
add. Use L ≥ 6 for distinct third neighbors in opposite directions.

For projector runs set `Projector = .true.` and specify `Theta` in
`VAR_Model_Generic`. ALF's standard square-lattice trial state has L²/2
particles per spin and a small boundary twist. The propagation uses π flux.
