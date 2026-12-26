"""Small fixed-seed production replays for the Z2 midpoint measurements."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import re
import subprocess
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SEEDS = (ROOT/'Scripts_and_Parameters_files/Start/seeds').read_text().split()
MODELS = ['Z2','Z2_NH']
GEOMETRIES = ['Square','Triangular']
CHAINS, WARM, BINS, SWEEPS = 8, 20, 200, 20


def samples(path):
    values = []
    for line in path.read_text().splitlines():
        count,*v,sign = re.split(r'[(),\s]+',line.strip())
        assert abs(float(sign)-1)<1e-10 and len(v)==2*(int(count)-1)
        assert all(abs(float(z))<1e-12 for z in v[1::2])
        values.append([float(z) for z in v[::2]])
    return np.array(values)


def run(task,dt=.25):
    directory,model,lattice,h,index = task
    field = f'Ham_h_gt={h}, Ham_h_lt={h}' if model=='Z2_NH' else f'Ham_h={h}'
    out = directory/f'{model}-{lattice}-{h}-{index}'
    out.mkdir()
    (out/'seeds').write_text(SEEDS[index]+'\n')
    (out/'parameters').write_text(f"""&VAR_ham_name
 ham_name='{model}'
/
&VAR_lattice
 Model='{model}', Lattice_type='{lattice}', L1=2, L2=2
/
&VAR_{model}
 {'FullExponential=.true.,' if model=='Z2_NH' else ''}
 {field}, N_SUN=2, N_part=2,
 Dtau={dt}, Theta=0.25, Projector=.true., Symm=.false.
/
&VAR_QMC
 {'Nwrap=10,' if model=='Z2' else ''} NSweep={SWEEPS}, NBin={WARM+BINS}, Sequential=.true., Ltau=0,
 Propose_S0=.{str(model=='Z2').lower()}., Global_moves=.false., Global_tau_moves=.false.
/
&VAR_errors
 N_skip={WARM}, N_rebin=10
/
""")
    with (out/'log').open('w') as stream:
        subprocess.run([ROOT/'Prog/ALF.out'],cwd=out,stdout=stream,stderr=subprocess.STDOUT,check=True)


def analyze(directory,model,lattice,h):
    from measure_exact import reference
    target = reference(model,lattice,h)
    data = []
    for index in range(CHAINS):
        out = directory/f'{model}-{lattice}-{h}-{index}'
        cols = []
        for name,expected in target.items():
            raw = samples(out/(name+'_scal'))
            assert raw.shape==(BINS+WARM,len(expected))
            cols.append(raw[WARM:])
        data.append(np.column_stack(cols))
    data = np.array(data)
    blocks = data.reshape(-1,10,data.shape[-1]).mean(axis=1)
    means = blocks.mean(axis=0)
    se = blocks.std(axis=0,ddof=1)/np.sqrt(len(blocks))
    rows = []
    k = 0
    for name,values in target.items():
        for i,value in enumerate(values):
            diff = abs(means[k]-value)
            z = diff/se[k] if se[k]>1e-12 else 0. if diff<1e-10 else np.inf
            rows.append([model,lattice,h,name,i,float(value),means[k],se[k],z])
            k += 1
    print(json.dumps(dict(model=model,lattice=lattice,h=h,max_sigma=max(r[-1] for r in rows))),flush=True)
    return rows


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--action',choices=['run','analyze','both'],default='both')
    args = parser.parse_args()
    cases = [(m,l,.55) for m in MODELS for l in GEOMETRIES]
    if args.action!='analyze':
        args.directory.mkdir()
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(run, [(args.directory,*case,i) for case in cases for i in range(CHAINS)]))
    if args.action!='run':
        with (args.directory/'comparison.csv').open('w') as out:
            writer=csv.writer(out)
            writer.writerow('model geometry h observable component exact mean blocked_se abs_z'.split())
            rows=[]
            for case in cases:
                part=analyze(args.directory,*case)
                writer.writerows(part)
                out.flush()
                rows.extend(part)
        assert all(r[-1]<5 for r in rows)
