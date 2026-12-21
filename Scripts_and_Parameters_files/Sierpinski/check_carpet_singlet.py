"""Regression test for a serial ALF.out, using free projection on both carpets."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from sierpinski_analysis import read_eq_bins, read_local_bins
from sierpinski_carpet import carpet, hopping_matrix

START = Path(__file__).resolve().parents[1] / "Start"


def reference(vertex, delta):
    """Trial shell gap and total energy at Theta=5, Beta=2, t=1."""
    _, bonds, _, n = carpet(2, vertex)
    h = hopping_matrix(2, vertex)
    trial = h.copy()
    i, j = bonds.T
    trial[i, j] *= 1 + delta * np.sin(np.arange(1., len(i) + 1)**2)
    trial[j, i] = trial[i, j]
    levels, orbitals = np.linalg.eigh(trial)
    gap = levels[n] - levels[n-1]
    assert gap > 1e-6
    # Propagate the occupied space for half the interval with the unmodified
    # hopping. Reorthogonalize after each unit of imaginary time.
    e, v = np.linalg.eigh(h)
    step = (v * np.exp(-e)) @ v.T
    q = orbitals[:, :n]
    for _ in range(6):
        q, _ = np.linalg.qr(step @ q)
    return gap, 2 * np.trace(q.T @ h @ q)


def check(exe, run, vertex, delta):
    lattice = "Sierpinski_carpet" + ("_vertex" if vertex else "")
    params = (START / "parameters").read_text()
    settings = dict(L1=2, L2=1, Lattice_type=f'"{lattice}"', Model='"Hubbard"',
                    Projector=".T.", Checkerboard=".F.", Symm=".T.", N_SUN=2,
                    N_FL=2, Dtau=0.05, Beta=2., Theta=5., Nwrap=5, NSweep=1,
                    NBin=2, Ltau=0, CPU_MAX=0., Mz=".T.", ham_T=1.,
                    ham_chem=0., ham_U=0., ham_U_trial=0., Carpet_trial_delta=delta)
    for name, value in settings.items():
        params, count = re.subn(rf"^(\s*{name}\s*=).*", rf"\g<1> {value}",
                                params, count=1, flags=re.M | re.I)
        assert count, name
    (run / "parameters").write_text(params)
    shutil.copy(START / "seeds", run)
    subprocess.run([exe], cwd=run, check=True, timeout=90,
                   env=dict(os.environ, OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1"))
    info = (run / "info").read_text()
    assert "FIN TIME" in info
    gap, energy = reference(vertex, delta)
    gaps = re.findall(r"Degen of .*trial wave function:\s*(\S+)", info)
    assert len(gaps) == 4
    np.testing.assert_allclose(np.array(gaps, float), gap, atol=1e-10)
    bins = (run / "Ener_scal").read_text().splitlines()
    assert len(bins) == 2
    energies = [float(line.split("(")[1].split(",")[0]) for line in bins]
    np.testing.assert_allclose(energies, energy, atol=1e-8, rtol=0)
    _, m = read_local_bins(run / "SpinZ_local")
    signs, _, spin = read_eq_bins(run / "SpinT_eq")
    np.testing.assert_allclose(signs, [1., 1.])
    np.testing.assert_allclose(m, 0., atol=1e-9)
    np.testing.assert_allclose(spin.sum(axis=(1, 2)), 0., atol=1e-8)
    print(f"PASS {lattice} delta={delta} gap={gap:.9g} E={energy:.12g}")


if __name__ == "__main__":
    for vertex in (False, True):
        for delta in (0.01, 0.05):
            with tempfile.TemporaryDirectory() as directory:
                check(Path(sys.argv[1]).resolve(), Path(directory), vertex, delta)
