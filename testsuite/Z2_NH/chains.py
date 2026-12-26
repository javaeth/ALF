"""Small periodic Monte Carlo checks. Run after building the serial text executable."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import numpy as np
from displaced_reference import reference
from smoke import INPUTS, ROOT, scalars
from split_reference import split_observables

# lattice, p per spin, g, (h>, h<), dt, Theta, slice
FULL, SYMM, ASYM = 'FullExponential=.true.', 'Symm=.true.', 'Symm=.false.'
CASES = {
    'free': ('Triangular', 1, 0., (.55, .55), .25, .25, FULL),
    'square': ('Square', 1, .8, (.55, .55), .25, .25, FULL),
    'triangle': ('Triangular', 1, .8, (.55, .55), .25, .25, FULL),
    'symmetric': ('Square', 1, .8, (.55, .55), .25, .25, SYMM),
    'asymmetric': ('Square', 1, .8, (.55, .55), .25, .25, ASYM),
    'unequal': ('Square', 1, .8, (.4, .9), .25, .25, SYMM),
    'displaced': ('Square', 1, .8, (.4, .9), .25, .25, SYMM+', Beta=.5'),
    # Longer steps and stronger hopping, where the loops W are large and differ.
    'loops': ('Square', 1, 1.5, (.2, .6), 1., 1., SYMM),
    'unequal_asym': ('Square', 1, .8, (.4, .9), .25, .25, ASYM),
}
DISPLACED = ['GreenGtTau', 'GreenLtTau', 'PairTau', 'SpinLocTau']
SPLIT = ['Kin', 'X', 'W', 'RelativeZ']   # observables of each field
CHAINS, WARM, BINS, SWEEPS, BLOCK = 4, 20, 240, 20, 10


def chain(task):
    root, name, number = task
    geom, p, g, h, dt, theta, slices = CASES[name]
    run = root / f'{name}-{number}'
    run.mkdir()
    seed = (INPUTS/'Start/seeds').read_text().split()[number]
    (run/'seeds').write_text(seed+'\n')
    (run/'parameters').write_text(f"""&VAR_ham_name
 ham_name='Z2_NH'
/
&VAR_lattice
 Model='Z2_NH', Lattice_type='{geom}', L1=2, L2=2
/
&VAR_Z2_NH
 Ham_g={g}, Ham_h_gt={h[0]}, Ham_h_lt={h[1]}, N_part={p}, Dtau={dt}, Theta={theta}, Projector=.true.,
 {slices}
/
&VAR_QMC
 NSweep={SWEEPS}, NBin={WARM+BINS}, Sequential=.true., Ltau={int('Beta' in slices)}
/
&VAR_errors
 N_skip={WARM}, N_rebin={BLOCK}
/
""")
    with (run/'stdout').open('w') as log:
        subprocess.run([ROOT/'Prog/ALF.out'], cwd=run, stdout=log, stderr=subprocess.STDOUT, check=True)
    energy, kin_gt, kin_lt, x_gt, x_lt, density = np.array(scalars(run))
    kin = kin_gt+kin_lt
    assert len(energy) == BINS+WARM
    np.testing.assert_allclose(density, 2*p/4, atol=1e-10)
    trans = -(8 if geom == 'Square' else 12)*(h[0]*x_gt+h[1]*x_lt)
    np.testing.assert_allclose(energy, kin+trans, atol=1e-10)
    names = DISPLACED if 'Beta' in slices else SPLIT
    return (np.array([energy, kin, trans]).T[WARM:],
            np.hstack([vector(run/f'{obs}_scal')[WARM:] for obs in names]))


def vector(path):
    rows = [line.replace('(', ' ').replace(')', ' ').replace(',', ' ').split() for line in path.read_text().splitlines()]
    return np.array(rows, dtype=float)[:, 1:-1:2]


def report_vector(case, data, target):
    """Compare every component. target maps the observables to their exact values."""
    names, sizes = list(target), [len(v) for v in target.values()]
    target = np.concatenate(list(target.values()))
    blocks = data.reshape(-1, BLOCK, data.shape[-1]).mean(axis=1)
    means = blocks.mean(axis=0)
    se = blocks.std(axis=0, ddof=1)/np.sqrt(len(blocks))
    pull = (means-target)/np.maximum(se, 1e-12)
    for i, name in enumerate(names):
        k = slice(sum(sizes[:i]), sum(sizes[:i+1]))
        print(json.dumps(dict(case=case, observable=name, mean=means[k].round(5).tolist(),
                              blocked_se=se[k].round(5).tolist(), reference=target[k].round(5).tolist(),
                              largest_pull=float(abs(pull[k]).max()))), flush=True)
    assert np.all(abs(pull) <= 5), pull


def report(name, data, target):
    blocks = data.reshape(-1, BLOCK, 3).mean(axis=1)
    means = blocks.mean(axis=0)
    se = blocks.std(axis=0, ddof=1)/np.sqrt(len(blocks))
    # Sum positive lag correlations within each chain until first nonpositive lag.
    centered = data[:, :, 0] - means[0]
    var = np.mean(centered**2)
    tau = .5
    for lag in range(1, BINS//2):
        corr = np.mean(centered[:, :-lag]*centered[:, lag:])/var
        if corr <= 0:
            break
        tau += corr
    print(json.dumps(dict(case=name, energy_kin_trans=means.tolist(), blocked_se=se.tolist(),
                          tau_bins=float(tau), reference=target)), flush=True)
    assert np.all(np.abs(means-target) <= 5*se+1e-10), name


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory', type=Path, help='new output directory')
    args = parser.parse_args()
    # Independently reproducible with reference.py --all and pair_reference.py.
    targets = {'free': [-.55*24, 0., -.55*24],
               'square': [-9.172941418387461, -.4159444253628804, -8.75699699302458],
               'triangle': [-13.793972696580294, -.6610722346266326, -13.132900461953662],
               # split_reference.py square
               'symmetric': [-9.171205928, -.413521083, -8.757684844],
               'asymmetric': [-9.154019880, -.401243900, -8.752775980],
               'unequal': [-10.7542601148, -.399259819344, -10.3550002954],
               'unequal_asym': [-10.7560705437, -.400281646841, -10.3557888969]}
    args.directory.mkdir()
    with ThreadPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(chain, [(args.directory, case, i) for case in CASES for i in range(CHAINS)]))
    for j, case in enumerate(CASES):
        energies, vectors = (np.array(part) for part in zip(*results[j*CHAINS:(j+1)*CHAINS]))
        if case == 'displaced':
            # Direction a1, then a2. Forward, then backward. tau = 0, 1, 2 slices.
            propagators, spin = reference('square', (.4, .9), True)
            report_vector(case, vectors, dict(zip(DISPLACED, [*propagators.reshape(3, -1), spin])))
            continue
        if CASES[case][0] == 'Square':
            _, _, g, h, dt, _, form = CASES[case]
            energy, exact = split_observables({FULL: 'full', SYMM: 'symmetric', ASYM: 'asymmetric'}[form], h, g, dt)
            np.testing.assert_allclose(targets.setdefault(case, energy), energy, atol=1e-8)
            report_vector(case, vectors, exact)
        report(case, energies, targets[case])
