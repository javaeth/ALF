"""Check seeded initialization and reproducible scans with more projection workers."""
import os
import re
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FILES = ROOT / 'Scripts_and_Parameters_files'
COMMON = ['confout_0', 'confout_z2.meta', 'Ener_scal', 'Kin_scal', 'Density_scal',
          'Spin_scal', 'Pair_scal', 'DensityDensity_scal', 'Gauss_scal']
ONLY = {'Z2': ['Trans_scal', 'Flux_scal', 'Bond_scal', 'BondBond_scal', 'FluxFlux_scal'],
        'Z2_NH': ['X_scal', 'W_scal', 'RelativeZ_scal']}


def initial_signs(model, lattice, seed):
    # At zero hopping and tiny h, initially static histories stay static.
    # An independent start leaves temporal variation even after one sweep.
    # No sampling estimate is taken at this field.
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp)
        p = (FILES/model/lattice/'parameters').read_text()
        p = p.replace('Ham_h=0.55d0', 'Ham_g=0.d0, Ham_h=1.d-18')
        p = p.replace('Ham_h_gt=0.55d0, Ham_h_lt=0.55d0', 'Ham_g=0.d0, Ham_h_gt=1.d-18, Ham_h_lt=1.d-18')
        assert '1.d-18' in p
        p = p.replace('Theta=0.25d0', 'Theta=2.d0')
        p = p.replace('NSweep=3, NBin=2', 'NSweep=1, NBin=1')
        (run/'parameters').write_text(p)
        (run/'seeds').write_text(f'{seed}\n')
        subprocess.run([ROOT/'Prog/ALF.out'], cwd=run, check=True, timeout=30,
                       env=dict(os.environ, OMP_NUM_THREADS='1'))
        fields = 9 * (2 if lattice=='Square' else 3) * (2 if model=='Z2_NH' else 1)
        z = (run/'confout_0').read_text().split()[-32*fields:]
        assert set(z) == {'1', '-1'} and z != z[:fields]*32
        return z


def replay(model, lattice, workers):
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp)
        shutil.copy(FILES / 'Start/seeds', run)
        shutil.copy(FILES / model / lattice / 'parameters', run)
        env = dict(os.environ, OMP_NUM_THREADS=str(workers), OMP_DYNAMIC='FALSE',
                   MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', BLIS_NUM_THREADS='1')
        subprocess.run([ROOT / 'Prog/ALF.out'], cwd=run, env=env, check=True, timeout=90)
        files = COMMON+ONLY[model]+(['WW_scal'] if (model, lattice)==('Z2_NH', 'Triangular') else [])
        assert {f.name for f in run.glob('*_scal')} == {f for f in files if f.endswith('_scal')}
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
        nd = 2 if lattice=='Square' else 3
        nf = 2*(nd-1)
        assert all(len(rows)==2 for rows in values.values())
        for b in range(2):
            spin,pair,nn,gauss = (values[k+'_scal'][b] for k in ('Spin','Pair','DensityDensity','Gauss'))
            assert len(spin)==len(pair)==len(nn)==9
            assert abs(sum(spin))<1e-10 and abs(sum(nn)-4)<1e-10
            assert abs(nn[0]-2/3-2*pair[0])<1e-10
            assert abs(spin[0]-(2/3-2*pair[0])/4)<1e-10
            assert abs(gauss[0]-1)<1e-10
            if model=='Z2':
                bond,bb = values['Bond_scal'][b],values['BondBond_scal'][b]
                assert len(bond)==nd and len(bb)==9*nd**2
                assert abs(9*sum(bond)-values['Kin_scal'][b][0])<1e-10
            else:
                assert len(values['Kin_scal'][b])==len(values['X_scal'][b])==2 and len(values['W_scal'][b])==nf
            ff = values.get('FluxFlux_scal',values.get('WW_scal'))
            if ff is None:
                continue   # Z2_NH on the square lattice
            ff = ff[b]
            assert len(ff)==9*nf**2
            for a in range(nf):
                assert abs(ff[9*(nf+1)*a]-1)<1e-12
                for c in range(nf):
                    for r in range(9):
                        opposite = (-r)%3 + 3*(-(r//3)%3)
                        v = ff[9*(a*nf+c)+r]
                        assert abs(v-ff[9*(c*nf+a)+opposite])<1e-12
                        if model=='Z2':
                            assert abs(v-ff[9*((a^1)*nf+c)+r])<1e-12
        return {name: (run / name).read_bytes() for name in files}


if __name__ == '__main__':
    for model in ('Z2', 'Z2_NH'):
        for geometry in ('Square', 'Triangular'):
            signs = initial_signs(model, geometry, 790789)
            assert signs == initial_signs(model, geometry, 790789)
            assert signs != initial_signs(model, geometry, 452938)
            serial = replay(model, geometry, 1)
            parallel = replay(model, geometry, 3)
            for name in serial:
                assert serial[name] == parallel[name], (model, geometry, name)
