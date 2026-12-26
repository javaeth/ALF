"""Integration test for the serial text build of ALF."""
import math
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / 'Scripts_and_Parameters_files'
NAMES = ['Ener', 'Kin', 'X', 'Density']


def columns(path):
    """One list over the bins for every component of the observable."""
    rows = []
    for line in path.read_text().splitlines():
        count, *values, sign = re.split(r'[(),\s]+', line.strip())
        assert len(values) == 2*(int(count)-1) and float(sign) == 1
        assert all(float(v) == 0 for v in values[1::2])
        assert all(math.isfinite(float(v)) for v in values[::2])
        rows.append([float(v) for v in values[::2]])
    return [list(c) for c in zip(*rows)]


def scalars(run):
    """Ener, Kin with Z^> and with Z^<, X^>, X^<, Density."""
    out = [c for name in NAMES for c in columns(run/f'{name}_scal')]
    assert len(out) == 6
    return out


def simulate(run, params, restart=None, failure=None, corrupt=False):
    run.mkdir()
    (run/'parameters').write_text(params)
    shutil.copy(INPUTS/'Start/seeds', run)
    if restart:
        for name in ['0', 'z2.meta']:
            shutil.copy(restart/f'confout_{name}', run/f'confin_{name}')
    if corrupt:
        path = run/'confin_0'
        lines = path.read_text().splitlines()
        lines[-1] = '0'
        path.write_text('\n'.join(lines)+'\n')
    proc = subprocess.run([ROOT/'Prog/ALF.out'], cwd=run, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
    if failure:
        assert failure in proc.stdout and not (run/'Ener_scal').exists(), proc.stdout
        return
    assert proc.returncode == 0 and not (run/'RUNNING').exists(), proc.stdout
    a = scalars(run)
    # Kin, X and W keep the fields > and < apart. Loop correlations are only
    # needed for the staggered pattern of the triangular lattice.
    assert not any((run/f'{s}_scal').exists() for s in ['Trans', 'Flux', 'FluxFlux', 'Bond', 'BondBond'])
    assert (run/'WW_scal').exists() == ("'Triangular'" in params)
    h = [float(re.search(rf'{key}=(\S+?)d0', params)[1]) for key in ('Ham_h_gt', 'Ham_h_lt')]
    links = 9*(2 if "'Square'" in params else 3)
    assert all(len(v) == int(re.search(r'NBin=(\d+)', params)[1]) for v in a)
    for total, kin_gt, kin_lt, x_gt, x_lt, density in zip(*a):
        assert abs(total-kin_gt-kin_lt+links*(h[0]*x_gt+h[1]*x_lt)) < 1e-10
        assert abs(density-2/3) < 1e-11
    return a


def restart_in_place(root, params, first, full):
    """Continue with ALF's own script in the directory of the first run."""
    script = INPUTS/'Start/out_to_in.sh'
    def run(name, text, keep=('confout_0', 'confout_z2.meta')):
        out = root/name
        shutil.copytree(first, out)
        for path in out.glob('confout_*'):
            if path.name not in keep:
                path.unlink()
        (out/'parameters').write_text(text)
        subprocess.run(['bash', script], cwd=out, check=True, stdout=subprocess.PIPE)
        proc = subprocess.run([ROOT/'Prog/ALF.out'], cwd=out, text=True, timeout=60,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        return out, proc
    out, proc = run('in_place', params)
    assert proc.returncode == 0, proc.stdout
    for name in ['confout_0', 'confout_z2.meta', *(f'{obs}_scal' for obs in NAMES)]:
        assert (out/name).read_bytes() == (full/name).read_bytes(), name
    assert 'not checked' not in (out/'info').read_text()
    for label, changed in [
            ('field', params.replace('Ham_h_gt=0.55d0', 'Ham_h_gt=0.75d0')),
            ('step', params.replace('Dtau=0.125d0', 'Dtau=0.0625d0').replace('Theta=0.25d0', 'Theta=0.125d0')),
            ('scheme', params.replace('Symm=.true.', 'Symm=.false.'))]:
        out, proc = run('mismatch_'+label, changed)
        assert 'Incompatible checkpoint' in proc.stdout, proc.stdout
        assert (out/'Ener_scal').read_bytes() == (first/'Ener_scal').read_bytes()
    partial = root/'partial'
    shutil.copytree(first, partial)
    (partial/'Ener_scal').unlink()
    subprocess.run(['bash', script], cwd=partial, check=True, stdout=subprocess.PIPE)
    proc = subprocess.run([ROOT/'Prog/ALF.out'], cwd=partial, text=True, timeout=60,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert 'Incomplete or incompatible Z2_NH observable files' in proc.stdout, proc.stdout
    assert (partial/'Kin_scal').read_bytes() == (first/'Kin_scal').read_bytes()
    # Only the configuration, as for other ALF models: accepted with a note.
    out, proc = run('no_meta', params, keep=('confout_0',))
    assert proc.returncode == 0 and 'not checked' in (out/'info').read_text(), proc.stdout
    assert (out/'confout_0').read_bytes() == (full/'confout_0').read_bytes()
    # A failed check stops the run and keeps the stored record.
    out, proc = run('in_place_wrong', params.replace('N_part=3', 'N_part=2'))
    assert 'Incompatible checkpoint' in proc.stdout, proc.stdout
    assert (out/'confout_z2.meta').read_bytes() == (first/'confout_z2.meta').read_bytes()
    assert (out/'Ener_scal').read_bytes() == (first/'Ener_scal').read_bytes()


def smoke(root, lattice):
    params = (INPUTS/'Z2_NH'/lattice/'parameters').read_text()
    original = simulate(root/'full', params)
    analyzer = ROOT/'Analysis/ana.out'
    if analyzer.is_file():
        subprocess.run([analyzer, *[f'{s}_scal' for s in NAMES]], cwd=root/'full',
                       stdout=subprocess.PIPE, check=True, timeout=30)
        for name, bins in zip(['Ener', 'Density'], [original[0], original[5]]):
            lines = (root/'full'/f'{name}_scalJ').read_text().splitlines()
            assert abs(float(lines[2].split()[1])-sum(bins)/len(bins)) < 1e-10
    one = params.replace('NBin=2', 'NBin=1')
    first = simulate(root/'first', one)
    info = (root/'first/info').read_text()
    assert 'Symm. decomp of the hopping bonds T' in ' '.join(info.split())
    assert float(re.search(r'Precision Green.*:\s+\S+\s+(\S+)', info)[1]) < 1e-10
    assert 'Glob Acceptance' not in (root/'first/info').read_text()
    simulate(root/'default', one.replace('GaugeScreen=.true.,', '').replace(', Symm=.true.', ''))
    # The rebuild interval changes rounding only. Four slices cover all cases.
    for wrap in (1, 3, 10):
        simulate(root/f'wrap{wrap}', one.replace(' NSweep=', f' Nwrap={wrap}, NSweep='))
        assert (root/f'wrap{wrap}/confout_0').read_bytes() == (root/'first/confout_0').read_bytes()
    simulate(root/'bad_wrap', one.replace(' NSweep=', ' Nwrap=-1, NSweep='), failure='Require positive Nwrap')
    assert 'Local gauge screening enabled T' in ' '.join((root/'default/info').read_text().split())
    for name in ['confout_0', 'confout_z2.meta', *(f'{obs}_scal' for obs in NAMES)]:
        assert (root/'default'/name).read_bytes() == (root/'first'/name).read_bytes()
    simulate(root/'joint', one.replace('GaugeScreen=.true.', 'GaugeScreen=.false.'))
    assert 'Local gauge screening enabled F' in ' '.join((root/'joint/info').read_text().split())
    # Each field has its own transverse field and its own part of the hopping energy.
    split_fields = []
    for name, gt, lt in [('gt', 1.1, .55), ('lt', .55, 1.1)]:
        fields = one.replace('Ham_h_gt=0.55d0', f'Ham_h_gt={gt}d0').replace('Ham_h_lt=0.55d0', f'Ham_h_lt={lt}d0')
        _, kin_gt, kin_lt, *_ = simulate(root/f'fields_{name}', fields)
        assert kin_gt != kin_lt
        split_fields.append((root/f'fields_{name}/confout_0').read_bytes())
    assert len({*split_fields, (root/'first/confout_0').read_bytes()}) == 3
    for name in ['Ham_h_gt', 'Ham_h_lt']:
        simulate(root/f'frozen_{name}', one.replace(f'{name}=0.55d0', f'{name}=0.d0'),
                 failure='Require Ham_h_gt, Ham_h_lt > 0')
    # A window Beta adds slices. Time-displaced measurements only read the fields.
    window = one.replace('Theta=0.25d0', 'Theta=0.25d0, Beta=0.5d0').replace(' NSweep=', ' Nwrap=2, NSweep=')
    static = simulate(root/'window', window)
    assert simulate(root/'displaced', window.replace('Ltau=0', 'Ltau=1')) == static
    assert (root/'displaced/confout_0').read_bytes() == (root/'window/confout_0').read_bytes()
    channels = 2*(2 if lattice == 'Square' else 3)
    for obs in ['GreenGtTau', 'GreenLtTau', 'PairTau', 'SpinLocTau']:
        assert not (root/'window'/f'{obs}_scal').exists()
        values = re.split(r'[(),\s]+', (root/'displaced'/f'{obs}_scal').read_text().splitlines()[0].strip())[1:-1:2]
        assert len(values) == (1 if obs == 'SpinLocTau' else channels)*5 and all(math.isfinite(float(v)) for v in values)
    assert float(re.search(r'Precision tau.*:\s+\S+\s+(\S+)', (root/'displaced/info').read_text())[1]) < 1e-10
    simulate(root/'odd_window', window.replace('Beta=0.5d0', 'Beta=0.375d0'), failure='Beta/Dtau must be an even')
    simulate(root/'exponential_tau', window.replace('Ltau=0', 'Ltau=1').replace('GaugeScreen=', 'FullExponential=.true., GaugeScreen='),
             failure='require FullExponential=F')
    # Each choice of slice restarts exactly, and the three sample different weights.
    results = [first]
    for name, old, new, line in [
            ('asym', 'Symm=.true.', 'Symm=.false.', 'Symm. decomp of the hopping bonds F'),
            ('exponential', 'GaugeScreen=', 'FullExponential=.true., GaugeScreen=', 'full exponential, no bond splitting')]:
        other = one.replace(old, new)
        both = simulate(root/f'{name}_full', other.replace('NBin=1', 'NBin=2'))
        results.append(simulate(root/f'{name}_first', other))
        assert line in ' '.join((root/f'{name}_first/info').read_text().split())
        tail = simulate(root/f'{name}_last', other, root/f'{name}_first')
        assert both == [a+b for a, b in zip(results[-1], tail)]
    assert all(a != b for i, a in enumerate(results) for b in results[:i])
    unit = simulate(root/'unit', one.replace('Ham_h_gt=', 'Ham_g=1.d0, Ham_h_gt='))
    assert unit == first
    assert (root/'unit/confout_0').read_bytes() == (root/'first/confout_0').read_bytes()
    last = simulate(root/'last', one, root/'first')
    assert original == [a+b for a,b in zip(first,last)]
    assert (root/'full/confout_0').read_bytes() == (root/'last/confout_0').read_bytes()
    restart_in_place(root, one, root/'first', root/'full')
    fields = 36 if lattice == 'Square' else 54
    assert (root/'full/confout_z2.meta').read_text().split()[-2:] == [str(fields),'4']
    free = simulate(root/'free', one.replace('Ham_h_gt=', 'Ham_g=0.d0, Ham_h_gt='))
    assert free[1] == free[2] == [0.]
    simulate(root/'bad_sign', one, root/'first', 'Expected real Ising signs', True)
    simulate(root/'bad_meta', one.replace('N_part=3','N_part=2'), root/'first', 'Incompatible checkpoint')
    for key, old, new in [('Ham_h_gt','0.55d0','-1.d0'), ('Ham_h_lt','0.55d0','-1.d0'), ('Projector','.true.','.false.'),
                          ('Theta','0.25d0','0.24d0'), ('Ltau','0','1')]:
        simulate(root/key, one.replace(f'{key}={old}',f'{key}={new}'), failure='Z2_NH:')
    print(lattice, 'integrated projector and restart passed')


if __name__ == '__main__':
    for lattice in ['Square','Triangular']:
        with TemporaryDirectory() as tmp:
            smoke(Path(tmp), lattice)
