#!/usr/bin/env bash
# Equilibrium in a steady field with and without hydrodynamic interactions.
#
# The equilibrium properties of a Brownian suspension do not depend on the
# hydrodynamic interactions, if the Brownian noise satisfies the
# fluctuation-dissipation theorem. Three simulations are compared (lambda = 3,
# phi = 0.15, alpha = 1, N = 64, 100 realizations):
#   nohi  no hydrodynamic interactions (reference)
#   old   hydrodynamic interactions, noise of ablation-B16
#   new   hydrodynamic interactions, corrected noise
#
# Usage: ./check_equilibrium.sh run <old executable> <new executable>
#        ./check_equilibrium.sh compare [folder]
# The simulations are in sweep_equilibrium/ (about 1.5 h with a free GPU).

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../../validation/common.sh
DIR=sweep_equilibrium

case "${1:-}" in
run)
  old="$(realpath "${2:?old executable}")"; new="$(realpath "${3:?new executable}")"
  MODE=OPENACC; JOBS=3
  for c in "nohi FALSE $new" "old TRUE $old" "new TRUE $new"; do
    read -r name hi SIMMSUS_EXE <<< "$c"
    if [[ ! -f "$DIR/$name/finished" ]]; then
      mkdir -p "$DIR/$name"; f="$DIR/$name/simconfig.dat"
      cp ../../validation/equilibrium_magnetization/simconfig.dat "$f"
      set_parameter "$f" "LAMBDA" 3
      set_parameter "$f" "VOLUME FRACTION OF PARTICLES" 0.15
      set_parameter "$f" "ACCOUNT HYDRODYNAMIC INTERACTIONS" "$hi"
      set_parameter "$f" "NUMBER OF PARTICLES" 64
      set_parameter "$f" "NUMBER OF REALIZATIONS" 100
      set_parameter "$f" "SIMULATION TIME" 15
      set_parameter "$f" "PARALLEL MODE (SERIAL, OPENMP, OPENACC)" "$MODE"
    fi
    run_case "$DIR/$name"
  done
  wait_cases
  "./$(basename "$0")" compare ;;
compare)
  # Averages of every realization in two intervals of time: they must agree with
  # each other (equilibrium reached) and between the simulations
  python3 -B - "${2:-$DIR}" <<'P'
import os, sys
import numpy as np
def read(name, file, columns):
    # complete lines only: the simulation may still be running
    with open(os.path.join(sys.argv[1], name, file)) as g:
        rows = [line.split() for line in g.readlines()[1:]]
    return np.array([r for r in rows if len(r) == columns], dtype=float)

ref = {}
for name in ("nohi", "old", "new"):
    if not os.path.isdir(os.path.join(sys.argv[1], name)):
        continue
    d = read(name, "magnetization_realizations.plt", 5)
    c = read(name, "contacts.plt", 4)
    print(f"{name:5s} (until t = {d[-1, 0]:.2f})")
    for a, b in ((6, 10), (10, 15), (15, 30)):
        s = d[(d[:, 0] > a) & (d[:, 0] <= b)]
        if len(s) == 0:
            continue
        m = np.array([s[s[:, 1] == r, 4].mean() for r in np.unique(s[:, 1])])
        mean, err = m.mean(), m.std(ddof=1)/np.sqrt(len(m))
        text = ""
        if name == "nohi":
            ref[a] = (mean, err)
        elif a in ref:
            diff = mean - ref[a][0]
            text = f"   difference to nohi {diff:+.4f} = {diff/np.hypot(err, ref[a][1]):+.1f} standard errors"
        k = (c[:, 0] > a) & (c[:, 0] <= b)
        print(f"   t = {a:2.0f} to {b:2.0f}: Mz = {mean:.4f} +- {err:.4f}   "
              f"overlapping fraction {c[k, 1].mean():.5f}   mean overlap {c[k, 3].mean():.4f}{text}")
P
  ;;
*) sed -n '2,17p' "$0" ;;
esac
