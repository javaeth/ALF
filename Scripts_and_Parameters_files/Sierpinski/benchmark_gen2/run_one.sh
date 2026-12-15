#!/bin/bash
# usage: run_one.sh NAME U THETA DTAU [NWRAP]
# Gen-2 Sierpinski Hubbard, projective, Lieb sector (N_up=15, N_dn=9).
# Runs in the current directory. QUICK_RUN = path to the alf-qmc skill's
# quick_run.py, ALF_DIR = ALF checkout with a built Prog/ALF.out.
# Batch: xargs -P 8 -L 1 path/to/run_one.sh < jobs.txt
QUICK_RUN=${QUICK_RUN:-"$HOME/Library/Application Support/Claude/local-agent-mode-sessions/044afc1a-76d8-4ab5-8d4e-f36d6362ed8c/b7d2caaf-4dde-463c-94d7-9881b8a47f1c/rpm/plugin_01Q3UXQNWnjmd1z7yDyS268y/skills/alf-qmc/scripts/quick_run.py"}
ALF_DIR=${ALF_DIR:-$(cd "$(dirname "$0")/../../.." && pwd)}
export OMP_NUM_THREADS=1
rm -rf "$1"
python3 "$QUICK_RUN" "$ALF_DIR" --ham Hubbard --dir "$1" \
  Lattice_type='"Sierpinski"' L1=2 L2=1 Projector=.T. Theta=$3 Beta=2.0 \
  Checkerboard=.F. Symm=.T. Mz=.T. ham_U=$2 Dtau=$4 NSweep=200 NBin=20 Nwrap=${5:-10} > "$1.log" 2>&1
echo "done $1"
