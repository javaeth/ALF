"""Independent X-basis ED and time-step check for 2x2 square Z2 at unit hopping."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import csv

import numpy as np
from scipy.linalg import eigh

from exact import basis
from measure_chains import run, samples, WARM, CHAINS

H, THETA, DT = .55, .25, .03125


def exact_products():
    trial,diag,kinetic,factors,states = basis('Square',with_states=True)
    index = {s:i for i,s in enumerate(states)}
    # In ALF's square ordering the first primitive step flips bit 1.
    # The X basis stores bonds in the opposite direction order.
    order = [factors[2*(b^1)+s] for b in range(8) for s in range(2)]
    flip = []
    for i in range(4):
        mask = sum(1<<b for b in (2*i+1,2*(i^2),2*(i^1)+1,2*i))
        flip.append([index[x^mask,u,d] for x,u,d in states])

    def measure(left,right):
        # Apply the operators to both sides. A Z loop permutes electric bits.
        def act(v):
            out = np.zeros((8,len(v)))
            for a,(src,dst,sign) in enumerate(order):
                out[a//2,dst] += sign*v[src]
            return out
        bb = act(left)@act(right).T
        ff = left[flip]@right[flip].T
        norm = left@right
        products = np.zeros((2,2,2,4))
        for i in range(4):
            for j in range(4):
                r = (i^j)//2 + 2*((i^j)%2)
                products[0,:,:,r] += bb[2*i:2*i+2,2*j:2*j+2]
                products[1,:,:,r] += ff[i,j]
        return products.reshape(2,-1)/(4*norm)

    energies,V = eigh(kinetic.toarray()+np.diag(H*diag))
    psi = V@(np.exp(-THETA*energies)*(V.T@trial))
    continuum = measure(psi,psi)

    def transfer(dt,reverse):
        v = trial.copy()
        half = np.exp(-dt*H*diag/2)
        for _ in range(round(THETA/dt)):
            v *= half
            for src,dst,sign in (order[::-1] if reverse else order):
                v[src] = np.cosh(dt)*v[src]-np.sinh(dt)*sign*v[dst]
            v *= half
        return v

    split = measure(transfer(DT,True),transfer(DT,False))
    finer = measure(transfer(DT/2,True),transfer(DT/2,False))
    errors = [np.max(abs(a-continuum),axis=1) for a in (split,finer)]
    print('Maximum time-step errors in BondBond and FluxFlux', *errors)
    assert np.all(errors[1]<errors[0])
    return continuum,split


def check(directory):
    continuum,split = exact_products()
    directory.mkdir()
    with ThreadPoolExecutor(CHAINS) as pool:
        list(pool.map(lambda i: run((directory,'Z2','Square',H,i),dt=DT),range(CHAINS)))
    with open(directory/'ed.csv','w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['observable','component','finite_theta_ed','finite_step','mean','blocked_se','abs_z_vs_step'])
        for k,name in enumerate(['BondBond','FluxFlux']):
            data = [samples(directory/f'Z2-Square-{H}-{i}'/(name+'_scal'))[WARM:] for i in range(CHAINS)]
            blocks = np.array(data).reshape(-1,10,16).mean(axis=1)
            mean = blocks.mean(axis=0)
            se = blocks.std(axis=0,ddof=1)/np.sqrt(len(blocks))
            z = abs(mean-split[k])/np.maximum(se,1e-12)
            print(name,'maximum blocked SE from finite step',z.max())
            for i in range(16):
                writer.writerow([name,i,continuum[k,i],split[k,i],mean[i],se[i],z[i]])
            assert z.max()<5


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    check(parser.parse_args().directory)
