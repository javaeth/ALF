"""Replaying a scan with more projection workers must preserve every draw."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FILES = ROOT / 'Scripts_and_Parameters_files'
OUTPUTS = ['Ener_scal', 'Kin_scal', 'Density_scal', 'Trans_scal', 'confout_0', 'confout_z2.meta']


def replay(model, lattice, workers):
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp)
        shutil.copy(FILES / 'Start/seeds', run)
        shutil.copy(FILES / model / lattice / 'parameters', run)
        env = dict(os.environ, OMP_NUM_THREADS=str(workers), OMP_DYNAMIC='FALSE',
                   MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', BLIS_NUM_THREADS='1')
        subprocess.run([ROOT / 'Prog/ALF.out'], cwd=run, env=env, check=True, timeout=90)
        return {name: (run / name).read_bytes() for name in OUTPUTS}


if __name__ == '__main__':
    for model in ('Z2', 'Z2_NH'):
        for geometry in ('Square', 'Triangular'):
            serial = replay(model, geometry, 1)
            parallel = replay(model, geometry, 3)
            for name in OUTPUTS:
                assert serial[name] == parallel[name], (model, geometry, name)
