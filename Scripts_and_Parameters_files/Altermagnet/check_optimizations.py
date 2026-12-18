"""Small fixed-seed checks for a serial, text-output ALF build."""

import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
NUMBER = re.compile(r"[-+]?\d+\.\d+(?:[Ee][-+]?\d+)?")
OUTPUTS = ("Ener_scal", "Kin_scal", "Pot_scal", "Part_scal",
           "Green_eq", "SpinZ_eq", "SpinXY_eq", "SpinT_eq", "Den_eq",
           "Green_tau", "SpinZ_tau", "SpinXY_tau", "SpinT_tau", "Den_tau")


def run(exe, model, size, checkerboard, *, reconstruct=True, projector=False,
        interaction=4, dt=0.1, delay=0, real=True, wrap=5, symm=True):
    coupling = "Ham_T3" if model == "t3" else "Ham_T_AM"
    option = f", Reconstruct={reconstruct}" if model == "t3" else ""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "seeds").write_text("790789\n")
        (path / "parameters").write_text(f"""&VAR_ham_name
 ham_name = 'altermagnet-{model}'
/
&VAR_QMC
 Nwrap={wrap}, NSweep=2, NBin=2, Ltau=1, Delayed={delay > 0}, N_delayed={delay or 32}
/
&VAR_lattice
 L1={size}, L2={size}
/
&VAR_Model_Generic
 N_Phi={size*size//2}, Dtau={dt}, Beta=1, Theta=1,
 Projector={projector}, Checkerboard={checkerboard}, Real_Arithmetic={real}, Symm={symm}
/
&VAR_Altermagnet
 Ham_T=1, Ham_U={interaction}, {coupling}=0.5{option}
/
""")
        subprocess.run([exe], cwd=path, check=True, stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                                OPENBLAS_NUM_THREADS="1"))
        active = re.search(r"Real arithmetic active\s*:\s*([TF])", (path / "info").read_text())
        if not active or (active[1] == "T") != (real and not projector):
            raise AssertionError(("Unexpected arithmetic", model, projector, real))
        result = {"confout_0": (path / "confout_0").read_bytes()}
        for file in OUTPUTS:
            text = (path / file).read_text()
            values = list(map(float, NUMBER.findall(text)))
            if not values or re.search(r"nan|inf|\*{3}", text, re.I):
                raise ValueError(f"Invalid data in {file}")
            result[file] = values
        return result


def compare(ref, got, context):
    for file, values in ref.items():
        if file == "confout_0":
            if values != got[file]:
                raise AssertionError((context, file))
            continue
        if len(values) != len(got[file]) or any(
            not math.isclose(x, y, abs_tol=1e-8, rel_tol=1e-8)
            for x, y in zip(values, got[file])
        ):
            raise AssertionError((context, file))


def check_arithmetic(exe):
    # Include partial final stabilization intervals and explicit T3 spins.
    for model in ("moritz", "t3"):
        for size, cb, options in [
            (2, False, {}),
            (4, True, {"delay": 3, "wrap": 4}),
            (4, False, {"delay": 8, "symm": False}),
            (6, True, {"reconstruct": False}),
            (4, False, {"interaction": 0}),
            (4, True, {"projector": True}),
        ]:
            args = (exe, model, size, cb)
            ref = run(*args, real=False, **options)
            got = run(*args, **options)
            compare(ref, got, (model, size, cb, options))
    print("Real and complex measurements agree and final configurations match byte for byte.")


def check_delayed(exe):
    # Rank 1 flushes every acceptance. Rank 3 exercises partial batches,
    # and 32 exceeds the number of sites in this test.
    for model in ("moritz", "t3"):
        for cb in (False, True):
            for projector in (False, True):
                args = (exe, model, 4, cb)
                ref = run(*args, projector=projector)
                for rank in (1, 3, 32):
                    got = run(*args, projector=projector, delay=rank)
                    compare(ref, got, (model, cb, projector, rank))
    print("Delayed and immediate sweeps agree.")


def check_reconstruction(exe):
    for size in (2, 4, 6):
        for cb in (False, True):
            for projector in (False, True):
                args = (exe, "t3", size, cb)
                ref = run(*args, projector=projector, reconstruct=False)
                got = run(*args, projector=projector)
                compare(ref, got, (size, cb, projector))
    print("T3 reconstruction agrees with explicit spins.")


def check_splitting(exe):
    # At U=0 there is no sampling noise. Halving dt should reduce the
    # symmetric splitting error by about four, including odd L/2 cycles.
    for model in ("moritz", "t3"):
        for size in (4, 6, 8):
            args = (exe, model, size)
            ref = run(*args, False, interaction=0)["Ener_scal"][0]
            errors = [abs(run(*args, True, interaction=0, dt=dt)["Ener_scal"][0] - ref)
                      for dt in (0.1, 0.05)]
            if not 3.5 * errors[1] < errors[0] < 4.5 * errors[1]:
                raise AssertionError((model, size, errors))
            print(f"{model} L={size} energy error reduction {errors[0]/errors[1]:.2f}x")


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE.parents[1] / "Prog/ALF.out"
    check_arithmetic(binary)
    check_reconstruction(binary)
    check_splitting(binary)
    check_delayed(binary)
