"""Compare gen-2 projective ALF runs (Lieb sector 15/9) with Conte et al. (2024).

    python3 compare_paper.py [RUN_ROOT]

RUN_ROOT holds the run directories made by run_one.sh (names U<U>, U<U>_th20,
U<U>_th30, U<U>_dt025); default ../../../benchmarks_sierpinski.
All estimates are jackknife over the raw bins (first bin dropped as warm-up), so unfinished runs count with
the bins they wrote. For every U the run with the largest Theta that has at
least 9 bins after warm-up is used. Writes results_gen2.csv, convergence_gen2.csv and
benchmark_gen2.png next to this script.

Paper values were read off Figs. 22, 23, 25 by eye (about +/-0.01).
M_sg = mean over the distance shells r > 0 of (-1)^alpha <m_i m_j> (full
correlation); the version that includes r = 0 is in the CSV.
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sierpinski_analysis import read_eq_bins, read_local_bins, jackknife   # noqa: E402
from sierpinski import sierpinski                                          # noqa: E402

N_SKIP = 1   # warm-up bins discarded
U_GRID = [0.1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
PAPER_U = np.array([0.1, 1, 2, 3, 4, 5, 6, 7, 8, 9])
PAPER = {
    "m_A": np.array([0.32, 0.34, 0.34, 0.43, 0.50, 0.64, 0.47, 0.59, 0.56, 0.71]),
    "m_B": np.array([-0.01, -0.05, -0.11, -0.20, -0.30, -0.40, -0.37, -0.45, -0.46, -0.53]),
    "D":   np.array([0.220, 0.193, 0.163, 0.132, 0.103, 0.079, 0.061, 0.048, 0.038, 0.032]),
}
PAPER_MSG_U = np.array(U_GRID)
PAPER_MSG = np.array([0.068, 0.085, 0.117, 0.178, 0.248, 0.327, 0.278, 0.322, 0.326, 0.287, 0.355, 0.287])

pos, _, _, N_A = sierpinski(2)
M = len(pos)
eps = np.where(np.arange(M) < N_A, 1.0, -1.0)
_r = np.round(np.linalg.norm(pos[:, None] - pos[None], axis=-1), 6)
_shells, _inv = np.unique(_r, return_inverse=True)
_inv = _inv.reshape(M, M)
_count = np.bincount(_inv.ravel())


def msg(c, with_zero):
    m_r = np.bincount(_inv.ravel(), weights=(np.outer(eps, eps) * c).ravel()) / _count
    return m_r.mean() if with_zero else m_r[1:].mean()


def read_scal_bins(path):
    """Raw *_scal bins: 'n (re,im) sign' per line -> sign (nb,), value (nb,1)."""
    v, s = [], []
    for line in Path(path).read_text().splitlines():
        a, b = line.split("(")[1].split(")")
        v.append(float(a.split(",")[0]))
        s.append(float(b))
    return np.array(s), np.array(v)[:, None]


def analyse(run):
    s, mz = read_local_bins(run / "SpinZ_local")
    _, dd = read_local_bins(run / "Docc_local")
    sz, _, cz = read_eq_bins(run / "SpinZ_eq")
    se, ev = read_scal_bins(run / "Ener_scal")
    nb = min(len(s), len(sz), len(se))
    k = slice(N_SKIP, nb)      # drop warm-up bins, as ana.out does
    s, mz, dd, sz, cz, se, ev = s[k], mz[k], dd[k], sz[k], cz[k], se[k], ev[k]
    nb -= N_SKIP
    return {
        "bins": nb, "sign": s.mean(),
        "E": jackknife(lambda e: e[0], se, ev),
        "m_A": jackknife(lambda m: m[:N_A].mean(), s, mz),
        "m_B": jackknife(lambda m: m[N_A:].mean(), s, mz),
        "S_z": jackknife(lambda m: m.sum() / 2, s, mz),
        "D": jackknife(lambda d: d.mean(), s, dd),
        "Msg": jackknife(lambda c: msg(c, False), sz, cz),
        "Msg0": jackknife(lambda c: msg(c, True), sz, cz),
    }


def runs_for(root, u):
    """All runs at this U as (label, theta, dtau, result), smallest Theta first."""
    out = []
    for suffix, theta, dtau in [("", 10, 0.05), ("_dt025", 10, 0.025), ("_th20", 20, 0.05), ("_th30", 30, 0.05)]:
        d = root / f"U{u:g}{suffix}"
        if (d / "SpinZ_local").exists():
            out.append((d.name, theta, dtau, analyse(d)))
    return out


def best(runs):
    ok = [r for r in runs if r[2] == 0.05 and r[3]["bins"] >= 9]
    return max(ok, key=lambda r: r[1])


def fmt(q, k, nd=4):
    return f"{q[k][0]:.{nd}f}({q[k][1]:.{nd}f})"


def main(root):
    allruns = {u: runs_for(root, u) for u in U_GRID}
    res = {u: best(allruns[u]) for u in U_GRID}

    keys = ["E", "m_A", "m_B", "S_z", "D", "Msg", "Msg0"]
    with open(HERE / "results_gen2.csv", "w") as f:
        f.write("U,run,theta,bins," + ",".join(f"{k},{k}_err" for k in keys) + "\n")
        for u in U_GRID:
            name, th, _, q = res[u]
            f.write(f"{u:g},{name},{th},{q['bins']}," + ",".join(f"{q[k][0]:.6g},{q[k][1]:.2g}" for k in keys) + "\n")
    with open(HERE / "convergence_gen2.csv", "w") as f:
        f.write("U,run,theta,dtau,bins,sign," + ",".join(f"{k},{k}_err" for k in keys) + "\n")
        for u in U_GRID:
            for name, th, dt, q in allruns[u]:
                f.write(f"{u:g},{name},{th},{dt},{q['bins']},{q['sign']:.4f}," +
                        ",".join(f"{q[k][0]:.6g},{q[k][1]:.2g}" for k in keys) + "\n")

    print(f"{'U':>4} {'run':>9} {'bins':>4} {'E':>15} {'m_A':>15} {'m_B':>15} {'D':>15} {'M_sg':>15}"
          f" | paper: m_A   m_B   15m_A+9m_B    D    M_sg")
    for u in U_GRID:
        name, th, _, q = res[u]
        line = (f"{u:4g} {name:>9} {q['bins']:4d} {fmt(q,'E',3):>15} {fmt(q,'m_A'):>15} {fmt(q,'m_B'):>15}"
                f" {fmt(q,'D'):>15} {fmt(q,'Msg'):>15} |")
        i = np.where(np.isclose(PAPER_U, u))[0]
        if len(i):
            a, b = PAPER["m_A"][i[0]], PAPER["m_B"][i[0]]
            line += f" {a:5.2f} {b:5.2f} {15*a+9*b:7.2f}   {PAPER['D'][i[0]]:6.3f}"
        else:
            line += " " * 33
        line += f" {PAPER_MSG[U_GRID.index(u)]:5.3f}"
        print(line)

    print("\nconvergence in Theta and Dtau (U >= 4):")
    for u in U_GRID:
        if u < 4:
            continue
        for name, th, dt, q in allruns[u]:
            print(f"  {name:10s} Theta={th:2d} dtau={dt:5.3f} bins={q['bins']:2d}  E={fmt(q,'E',3)}"
                  f"  m_A={fmt(q,'m_A')}  D={fmt(q,'D')}  M_sg={fmt(q,'Msg')}")

    # figure: ALF (blue, slot 1) vs paper (orange, slot 2), static PNG
    alf_c, pap_c, ink, ink2 = "#257de0", "#f47230", "#191919", "#666666"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink,
                         "xtick.color": ink2, "ytick.color": ink2})
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))
    U = np.array(U_GRID)
    get = lambda k: (np.array([res[u][3][k][0] for u in U]), np.array([res[u][3][k][1] for u in U]))
    for k, mk, lab in [("m_A", "o", "$m_A$"), ("m_B", "s", "$m_B$")]:
        y, e = get(k)
        ax[0].errorbar(U, y, e, color=alf_c, marker=mk, ms=6, lw=2)
        ax[0].plot(PAPER_U, PAPER[k], color=pap_c, marker=mk, ms=6, lw=0, mfc="none", mew=2)
        ax[0].annotate(lab, (U[-1], y[-1]), xytext=(8, 0), textcoords="offset points", va="center", color=ink)
    ax[0].set_ylabel("sublattice magnetization")
    y, e = get("D")
    ax[1].errorbar(U, y, e, color=alf_c, marker="o", ms=6, lw=2)
    ax[1].plot(PAPER_U, PAPER["D"], color=pap_c, marker="o", ms=6, lw=0, mfc="none", mew=2)
    ax[1].set_ylabel("double occupancy $D$")
    y, e = get("Msg")
    ax[2].errorbar(U, y, e, color=alf_c, marker="o", ms=6, lw=2)
    ax[2].plot(PAPER_MSG_U, PAPER_MSG, color=pap_c, marker="o", ms=6, lw=0, mfc="none", mew=2)
    ax[2].set_ylabel("$M_{sg}$ (shells $r>0$)")
    for a in ax:
        a.set_xlabel("$U/t$")
        a.grid(color="#e6e6e6", lw=0.8)
        a.set_axisbelow(True)
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    h = [plt.Line2D([], [], color=alf_c, marker="o", lw=2, label="ALF (unbiased, this work)"),
         plt.Line2D([], [], color=pap_c, marker="o", lw=0, mfc="none", mew=2, label="Conte et al. 2024 (CP-AFQMC)")]
    fig.legend(handles=h, loc="upper center", ncol=2, frameon=False)
    fig.text(0.5, -0.02, "Gen-2 Sierpinski gasket (24 sites), half filling, ground state with "
             "$N_\\uparrow=15$, $N_\\downarrow=9$; largest available $\\Theta$ per $U$. "
             "Paper values read off its Figs. 22, 23, 25.", ha="center", color=ink2, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(HERE / "benchmark_gen2.png", dpi=150, bbox_inches="tight")
    print(f"\nwrote results_gen2.csv, convergence_gen2.csv, benchmark_gen2.png in {HERE}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[2] / "benchmarks_sierpinski")
