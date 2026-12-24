"""Replaying a scan with more projection workers must preserve every draw."""
import os
import re
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FILES = ROOT / 'Scripts_and_Parameters_files'
OUTPUTS = ['Ener_scal', 'Kin_scal', 'Density_scal', 'Trans_scal', 'confout_0', 'confout_z2.meta',
           'Spin_scal','Pair_scal','DensityDensity_scal','Gauss_scal','Flux_scal']


def replay(model, lattice, workers):
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp)
        shutil.copy(FILES / 'Start/seeds', run)
        shutil.copy(FILES / model / lattice / 'parameters', run)
        env = dict(os.environ, OMP_NUM_THREADS=str(workers), OMP_DYNAMIC='FALSE',
                   MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', BLIS_NUM_THREADS='1')
        subprocess.run([ROOT / 'Prog/ALF.out'], cwd=run, env=env, check=True, timeout=90)
        files = OUTPUTS + (['RelativeZ_scal'] if model=='Z2_NH' else [])
        values = {}
        for name in files:
            if not name.endswith('_scal'):
                continue
            rows = []
            for line in (run/name).read_text().splitlines():
                count,*vals,sign = re.split(r'[(),\s]+', line.strip())
                assert len(vals)==2*(int(count)-1) and abs(float(sign)-1)<1e-12
                rows.append([float(v) for v in vals[::2]])
            values[name] = rows
        for spin,pair,nn,gauss in zip(*(values[k+'_scal'] for k in ('Spin','Pair','DensityDensity','Gauss'))):
            assert len(spin)==len(pair)==len(nn)==9
            assert abs(sum(spin))<1e-10 and abs(sum(nn)-4)<1e-10
            assert abs(nn[0]-2/3-2*pair[0])<1e-10
            assert abs(spin[0]-(2/3-2*pair[0])/4)<1e-10
            assert abs(gauss[0]-1)<1e-10
        return {name: (run / name).read_bytes() for name in files}


if __name__ == '__main__':
    for model in ('Z2', 'Z2_NH'):
        for geometry in ('Square', 'Triangular'):
            serial = replay(model, geometry, 1)
            parallel = replay(model, geometry, 3)
            for name in serial:
                assert serial[name] == parallel[name], (model, geometry, name)
