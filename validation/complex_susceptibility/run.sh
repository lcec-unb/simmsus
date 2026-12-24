#!/usr/bin/env bash
# Complex susceptibility of a ferrofluid in the oscillating field alpha sin(omega t).
#
#   debye        particles without dipolar interactions (lambda = 0)
#   dipolar      lambda = 1, without hydrodynamic interactions
#   dipolar_hi   lambda = 1, with hydrodynamic interactions
#
# Without interactions the Ewald sums are not needed and are turned off.
# One simulation for each frequency. Each one has a transient of T0 = 10 a^2/D
# and then a whole number of field periods, at least 5 and at least 20 a^2/D.
# The magnetization of each realization is recorded about 40 times per period.
# Cases that have already finished are skipped.
#
# Usage:   MODE=OPENACC JOBS=3 ./run.sh             all the cases, GPU
#          MODE=OPENACC ./run.sh dipolar            only one group
#          JOBS=3 ./run.sh debye                    the group without interactions, OpenMP
# Options: OMEGAS="1.5 4" N=128 REALIZATIONS=50 ./run.sh

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh

OMEGAS="${OMEGAS:-0.5 0.8 1.2 1.8 2.7 4 6 10 15 25}"
N="${N:-128}"
REALIZATIONS="${REALIZATIONS:-50}"
T0=10
DT_EXPECTED=3e-4   # automatic time step of these simulations, to choose n2

for group in ${@:-debye dipolar dipolar_hi}; do
  case "$group" in
    debye)      lambda=0; hi=FALSE; periodic=FALSE ;;
    dipolar)    lambda=1; hi=FALSE; periodic=TRUE ;;
    dipolar_hi) lambda=1; hi=TRUE;  periodic=TRUE ;;
    *) die "unknown group: $group" ;;
  esac
  echo "$group"
  for omega in $OMEGAS; do
    dir="cases/$group/omega_$omega"
    mkdir -p "$dir"
    if [[ ! -f "$dir/finished" ]]; then
      read -r time n2 <<< "$(awk -v w="$omega" -v t0=$T0 -v dt=$DT_EXPECTED 'BEGIN {
        p = 2*3.14159265358979/w; need = (5*p > 20 ? 5*p : 20)
        c = int(need/p); if (c*p < need) c++
        n2 = int(p/(40*dt)); if (n2 < 1) n2 = 1
        printf "%.4f %d\n", t0 + (c + 0.05)*p, n2 }')"
      cp simconfig.dat "$dir/"
      set_parameter "$dir/simconfig.dat" "LAMBDA"                            "$lambda"
      set_parameter "$dir/simconfig.dat" "ACCOUNT HYDRODYNAMIC INTERACTIONS" "$hi"
      set_parameter "$dir/simconfig.dat" "PERIODIC MAGNETIC TORQUES"         "$periodic"
      set_parameter "$dir/simconfig.dat" "PERIODIC MAGNETIC FORCES"          "$periodic"
      set_parameter "$dir/simconfig.dat" "FREQUENCY 1 OF THE MAGNETIC FIELD" "$omega"
      set_parameter "$dir/simconfig.dat" "SIMULATION TIME"                   "$time"
      set_parameter "$dir/simconfig.dat" "STEP FOR STORING THE RESULTS"      "$n2"
      set_parameter "$dir/simconfig.dat" "NUMBER OF PARTICLES"               "$N"
      set_parameter "$dir/simconfig.dat" "NUMBER OF REALIZATIONS"            "$REALIZATIONS"
      set_parameter "$dir/simconfig.dat" "PARALLEL MODE (SERIAL, OPENMP, OPENACC)" "$MODE"
    fi
    run_case "$dir"
  done
done
wait_cases

./postprocess.sh
