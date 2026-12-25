"""Serial text build. Check the # of fields, local proposals and restarts."""
from pathlib import Path
import math
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FILES = ROOT/'Scripts_and_Parameters_files'
NAMES = ['Ener', 'Kin', 'Trans', 'Density']


def simulate(out, params, restart=None, error=None):
    out.mkdir()
    (out/'parameters').write_text(params)
    shutil.copy(FILES/'Start/seeds',out)
    if restart:
        for ext in ['0','z2.meta']:
            shutil.copy(restart/f'confout_{ext}',out/f'confin_{ext}')
    proc = subprocess.run([ROOT/'Prog/ALF.out'],cwd=out,stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT,text=True,timeout=60)
    if error:
        assert error in proc.stdout and not (out/'Ener_scal').exists(),proc.stdout
        return
    assert proc.returncode==0 and not (out/'RUNNING').exists(),proc.stdout
    values = []
    for name in NAMES:
        bins = []
        for line in (out/f'{name}_scal').read_text().splitlines():
            count,x,y,sign = re.split(r'[(),\s]+',line.strip())
            assert int(count)==2 and abs(float(y))<1e-10 and abs(float(sign)-1)<1e-10
            assert math.isfinite(float(x))
            bins.append(float(x))
        values.append(bins)
        assert len(bins)==int(re.search(r'NBin=(\d+)',params)[1])
    for total,kin,trans,density in zip(*values):
        assert abs(total-kin-trans)<1e-10 and abs(density-2/3)<1e-10
    return values


def restart_in_place(root, params, first, full):
    """Continue with ALF's own script in the directory of the first run."""
    script = FILES/'Start/out_to_in.sh'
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
    # Only the configuration, as for other ALF models: accepted with a note.
    out, proc = run('no_meta', params, keep=('confout_0',))
    assert proc.returncode == 0 and 'not checked' in (out/'info').read_text(), proc.stdout
    assert (out/'confout_0').read_bytes() == (full/'confout_0').read_bytes()
    # A failed check stops the run and keeps the stored record.
    out, proc = run('in_place_wrong', params.replace('N_part=3', 'N_part=2'))
    assert 'Incompatible checkpoint' in proc.stdout, proc.stdout
    assert (out/'confout_z2.meta').read_bytes() == (first/'confout_z2.meta').read_bytes()
    assert (out/'Ener_scal').read_bytes() == (first/'Ener_scal').read_bytes()


def check(root,lattice,fields):
    params = (FILES/'Z2'/lattice/'parameters').read_text()
    full = simulate(root/'full',params)
    one = params.replace('NBin=2','NBin=1')
    first = simulate(root/'first',one)
    assert 'Nwrap=10,' in one
    assert simulate(root/'default',one.replace('Nwrap=10,','')) == first
    assert 'Stabilization,Wrap : 10' in ' '.join((root/'default/info').read_text().split())
    unit = simulate(root/'unit', one.replace('Ham_h=', 'Ham_g=1.d0, Ham_h='))
    assert unit == first
    assert (root/'unit/confout_0').read_bytes() == (root/'first/confout_0').read_bytes()
    last = simulate(root/'last',one,root/'first')
    assert full==[x+y for x,y in zip(first,last)]
    assert (root/'full/confout_0').read_bytes()==(root/'last/confout_0').read_bytes()
    restart_in_place(root, one, root/'first', root/'full')
    meta = (root/'full/confout_z2.meta').read_text().split()
    assert meta==['Z2_H_v1',lattice.upper(),'3','3','3',str(fields),'4']
    assert 'Glob Acceptance' not in (root/'first/info').read_text()
    simulate(root/'joint',one.replace('Propose_S0=.true.','Propose_S0=.false.'))
    simulate(root/'invalid',one.replace('Ham_h=0.55d0','Ham_h=0.d0'),error='Require Ham_h > 0')
    simulate(root/'wrong',one.replace('N_part=3','N_part=2'),root/'first','Incompatible checkpoint')
    bad = root/'bad'
    bad.mkdir()
    shutil.copy(root/'first/confout_z2.meta',bad)
    signs = (root/'first/confout_0').read_text().splitlines()
    signs[-1] = '0'
    (bad/'confout_0').write_text('\n'.join(signs)+'\n')
    simulate(root/'invalid_sign',one,bad,'Expected real Ising signs')
    free = simulate(root/'free',one.replace('Ham_h=', 'Ham_g=0.d0, Ham_h='))
    assert free[1]==[0.]


if __name__=='__main__':
    for lattice,fields in [('Square',18),('Triangular',27)]:
        with tempfile.TemporaryDirectory() as tmp:
            check(Path(tmp),lattice,fields)
