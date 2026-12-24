"""Serial text build. Check the # of fields, worldline switch and restarts."""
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


def check(root,lattice,fields):
    params = (FILES/'Z2'/lattice/'parameters').read_text()
    full = simulate(root/'full',params)
    one = params.replace('NBin=2','NBin=1')
    first = simulate(root/'first',one)
    unit = simulate(root/'unit', one.replace('Ham_h=', 'Ham_g=1.d0, Ham_h='))
    assert unit == first
    assert (root/'unit/confout_0').read_bytes() == (root/'first/confout_0').read_bytes()
    last = simulate(root/'last',one,root/'first')
    assert full==[x+y for x,y in zip(first,last)]
    assert (root/'full/confout_0').read_bytes()==(root/'last/confout_0').read_bytes()
    meta = (root/'full/confout_z2.meta').read_text().split()
    assert meta==['Z2_H_v1',lattice.upper(),'3','3','3',str(fields),'4']
    grouped = one.replace('Worldline=.true.', 'Worldline=.true., LineQR=16')
    simulate(root/'grouped', grouped)
    assert (root/'grouped/confout_0').read_bytes() == (root/'first/confout_0').read_bytes()
    assert 'LineQR requested and effective 16 2' in ' '.join((root/'grouped/info').read_text().split())
    simulate(root/'bad_qr', grouped.replace('LineQR=16','LineQR=0'), error='LineQR must be positive')
    local = one.replace('Worldline=.true.','Worldline=.false.')
    simulate(root/'local',local)
    assert 'Glob Acceptance' not in (root/'local/info').read_text()
    simulate(root/'joint',local.replace('Propose_S0=.true.','Propose_S0=.false.'))
    simulate(root/'invalid',local.replace('Ham_h=0.55d0','Ham_h=0.d0'),error='Ham_h=0 requires')
    simulate(root/'wrong',one.replace('N_part=3','N_part=2'),root/'first','Incompatible checkpoint')
    static = simulate(root/'static',one.replace('Ham_h=0.55d0','Ham_h=0.d0'))
    assert static[2]==[0.]
    signs = (root/'static/confout_0').read_text().split()[-4*fields:]
    assert signs==signs[:fields]*4 and '-1' in signs
    assert 'Glob Acceptance' in (root/'static/info').read_text()
    free = simulate(root/'free',one.replace('Ham_h=', 'Ham_g=0.d0, Ham_h='))
    assert free[1]==[0.]


if __name__=='__main__':
    for lattice,fields in [('Square',18),('Triangular',27)]:
        with tempfile.TemporaryDirectory() as tmp:
            check(Path(tmp),lattice,fields)
