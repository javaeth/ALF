#!/usr/bin/env python3
"""Analyse the Z2_Gauge_Tri ED benchmark (see BENCHMARK.md).

Usage: benchmark_analysis.py <bench_dir>
<bench_dir> contains one ALF run directory per (row, Dtau), named <ROW>_dt<010|075|005>, already analysed
with $ALF_DIR/Analysis/ana.out. Prints markdown tables to stdout.
"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ed_z2_gauge_tri as ed  # noqa: E402

ROWS = {
    # id: (description, ED call, constrained, QMC quantities compared)
    "A1":  ("finite T, N_SUN=1, beta=2, h=2, unconstrained",    ("T", 1, 2.0, 2.0, False)),
    "A2":  ("finite T, N_SUN=1, beta=2, h=2, constrained",      ("T", 1, 2.0, 2.0, True)),
    "A1p": ("finite T, N_SUN=1, beta=0.6, h=2, unconstrained",  ("T", 1, 0.6, 2.0, False)),
    "A2p": ("finite T, N_SUN=1, beta=0.6, h=2, constrained",    ("T", 1, 0.6, 2.0, True)),
    "B1":  ("projective, N_SUN=2, Theta=10, h=0.5, unconstrained", ("G", 2, None, 0.5, False)),
    "B2":  ("projective, N_SUN=2, Theta=10, h=0.5, constrained",   ("G", 2, None, 0.5, True)),
    "B3":  ("projective, N_SUN=2, Theta=10, h=2, constrained",     ("G", 2, None, 2.0, True)),
}
QUANT = ["Energy", "Kin", "X", "Parity", "Part", "Double", "Gauss"]
DIAG = ["Theta", "Theta_flips"]


def read_scal(d, name):
    with open(os.path.join(d, f"{name}_scalJ")) as f:
        lines = [l.split() for l in f if l.strip()]
    v = [l for l in lines if l[0] == "1"][0]
    s = [l for l in lines if l[0] == "2"][0]
    return float(v[1]), float(v[2]), float(s[1]), float(s[2])


def read_info(d):
    txt = open(os.path.join(d, "info")).read()
    g = float(re.search(r"Precision Green\s+Mean, Max :\s+\S+\s+(\S+)", txt).group(1))
    p = float(re.search(r"Precision Phase, Max\s+:\s+(\S+)", txt).group(1))
    dtau = float(re.search(r"dtau,Ltrot_eff:\s+(\S+)", txt).group(1))
    return g, p, dtau


def fit(x, y, e, quad_only):
    x, y, e = map(np.asarray, (x, y, e))
    if np.all(e == 0):
        return y.mean(), 0.0
    e = np.where(e > 0, e, e[e > 0].min() if np.any(e > 0) else 1.0)
    A = np.vstack([np.ones_like(x), x ** 2] if quad_only else [np.ones_like(x), x, x ** 2]).T
    W = np.diag(1 / e ** 2)
    C = np.linalg.inv(A.T @ W @ A)
    p = C @ A.T @ W @ y
    return p[0], np.sqrt(C[0, 0])


def ed_values(spec):
    kind, nsun, beta, h, con = spec
    if kind == "T":
        return ed.finite_t(ed.Model(nsun, 1.0, h), beta, con, False)
    return ed.ground_state(ed.Model(nsun, 1.0, h), con)[0]


def main():
    bdir = sys.argv[1]
    tags = ["010", "075", "005"]
    print("| row | quantity | ED | " + " | ".join(f"QMC Δτ={t}" for t in ("0.1", "0.075*", "0.05"))
          + " | O_0 (a+b) | O_0 (b only) | dev a+b [σ] | dev b [σ] |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    meta = []
    for row, (desc, spec) in ROWS.items():
        dirs = [os.path.join(bdir, f"{row}_dt{t}") for t in tags]
        if not all(os.path.isdir(d) for d in dirs):
            continue
        ref = ed_values(spec)
        info = [read_info(d) for d in dirs]
        dts = [i[2] for i in info]
        for q in QUANT + DIAG:
            if q == "Double" and spec[1] == 1:
                continue
            vals = [read_scal(d, q) for d in dirs]
            y = [v[0] for v in vals]
            e = [v[1] for v in vals]
            o0, s0 = fit(dts, y, e, False)
            o0b, s0b = fit(dts, y, e, True)
            ev = ref.get(q, None)
            evs = f"{ev:.5f}" if ev is not None else "–"
            def dv(o, so):
                if ev is None:
                    return "–"
                if so < 1e-8:
                    return "exact" if abs(o - ev) < 1e-8 else "≠"
                return f"{(o - ev) / so:+.1f}"
            dev = f"{dv(o0, s0)} | {dv(o0b, s0b)}"
            cells = " | ".join(f"{a:.5f} ± {b:.5f}" for a, b in zip(y, e))
            print(f"| {row} | {q} | {evs} | {cells} | {o0:.5f} ± {s0:.5f} | {o0b:.5f} ± {s0b:.5f} | {dev} |")
        sign = [read_scal(d, "Energy")[2:] for d in dirs]
        meta.append((row, desc, dts, info, sign))
    print()
    print("| row | description | Δτ | max Green precision | max phase precision | average sign |")
    print("|---|---|---|---|---|---|")
    for row, desc, dts, info, sign in meta:
        for dt, i, s in zip(dts, info, sign):
            print(f"| {row} | {desc} | {dt:.5f} | {i[0]:.1e} | {i[1]:.1e} | {s[0]:.4f} ± {s[1]:.4f} |")


if __name__ == "__main__":
    main()
