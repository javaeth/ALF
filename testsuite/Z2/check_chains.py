"""Remote serial text-build comparisons. Use an empty results directory."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import json
import re
import subprocess
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SEEDS = (ROOT/'Scripts_and_Parameters_files/Start/seeds').read_text().split()
CHAINS, WARM, BINS, BLOCK, SWEEPS = 4, 20, 200, 10, 20
CASES = [(l, h, lines) for l in ['Square', 'Triangular']
         for h, lines in [(0.55, True), (0.55, False), (0.05, True), (0., True)]]


def run(args):
    directory, case, index, long, line_qr = args
    lattice, h, lines = case
    dt,theta,wrap = (.0625,4.,4) if long else (.125,.5,2)
    out = directory / f'{lattice}-{h}-{int(lines)}-{index}'
    out.mkdir()
    (out/'seeds').write_text(SEEDS[index]+'\n')
    (out/'parameters').write_text(f"""&VAR_ham_name
 ham_name='Z2'
/
&VAR_lattice
 Model='Z2', Lattice_type='{lattice}', L1=2, L2=2
/
&VAR_Z2
 Ham_g=0.8, Ham_h={h}, Dtau={dt}, Theta={theta}, N_part=2,
 LineQR={line_qr}, N_SUN=2, Projector=.true., Symm=.false., Worldline=.{str(lines).lower()}.
/
&VAR_QMC
 Nwrap={wrap}, NSweep={SWEEPS}, NBin={WARM+BINS}, Sequential=.true., Propose_S0=.true., Ltau=0
/
&VAR_errors
 N_skip={WARM}, N_rebin={BLOCK}
/
""")
    with (out/'log').open('w') as stream:
        subprocess.run([ROOT/'Prog/ALF.out'], cwd=out, stdout=stream, stderr=subprocess.STDOUT, check=True)
    print(out, flush=True)


def analyze(directory, case, long):
    from exact import reference
    lattice, h, lines = case
    chains = []
    for i in range(CHAINS):
        out = directory / f'{lattice}-{h}-{int(lines)}-{i}'
        params = (out/'parameters').read_text()
        assert ('Theta=4.0' in params) == long
        data = []
        for name in ['Ener', 'Kin', 'Trans', 'Density']:
            values = []
            for line in (out/f'{name}_scal').read_text().splitlines():
                count, value, imag, sign = re.split(r'[(),\s]+', line.strip())
                assert int(count) == 2 and abs(float(imag)) < 1e-10 and abs(float(sign)-1) < 1e-10
                values.append(float(value))
            data.append(values)
        assert np.shape(data) == (4, WARM+BINS)
        np.testing.assert_allclose(data[3], 1., atol=1e-10, rtol=0)
        np.testing.assert_allclose(data[0], np.add(data[1],data[2]), atol=1e-10, rtol=0)
        chains.append(np.array(data[:3]).T[WARM:])
    # Longer projections can mix slowly. Compare the independent chain
    # means as well as blocks and report the larger standard error.
    blocks = np.array(chains).reshape(-1,20 if long else BLOCK,3).mean(axis=1)
    mean = blocks.mean(axis=0)
    se = blocks.std(axis=0, ddof=1)/np.sqrt(len(blocks))
    if long:
        se = np.maximum(se,np.mean(chains,axis=1).std(axis=0,ddof=1)/np.sqrt(CHAINS))
    target = reference(lattice,h,dt=.0625,theta=4.) if long else reference(lattice,h)
    diff = abs(mean-target['split'])
    print(json.dumps(dict(lattice=lattice,h=h,worldline=lines,mc=mean.tolist(),se=se.tolist(),
                          **target)), flush=True)
    return np.all(diff < 5*se+1e-10)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--action',choices=['run','analyze','both'],default='both')
    parser.add_argument('--long',action='store_true',help='Theta=4, dt=1/16 at h=0.55 with lines')
    parser.add_argument('--line-qr', type=int, default=1)
    args = parser.parse_args()
    cases = [c for c in CASES if c[1]==.55 and c[2]] if args.long else CASES
    if args.action != 'analyze':
        args.directory.mkdir()
        with ThreadPoolExecutor(max_workers=6) as pool:
            list(pool.map(run, [(args.directory,c,i,args.long,args.line_qr) for c in cases for i in range(CHAINS)]))
    if args.action != 'run':
        assert all([analyze(args.directory,c,args.long) for c in cases])
