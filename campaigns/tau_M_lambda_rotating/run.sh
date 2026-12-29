#!/usr/bin/env bash
# Relaxation time of the structure in a rotating field, as a function of lambda
# or of the volume fraction.
#
# One simulation for each pair (lambda, phi). Cases that have already finished
# are skipped, so that an interrupted sweep continues from where it stopped.
#
# Usage:   MODE=OPENACC JOBS=3 ./run.sh sweep_lambda_<name>
#          MODE=OPENACC JOBS=3 LAMBDAS=3 PHIS="0.05 0.10 0.15" ./run.sh sweep_phi_<name>
#          MODE=OPENACC JOBS=3 LAMBDAS=3 PHIS=0.15 ALPHAS="1 2 3" ./run.sh sweep_alpha_<name>
# Options: LAMBDAS="1 3 5" PHIS="0.15" ALPHAS="" N=128 REALIZATIONS=50 TIME=60 HI=TRUE
#          DT_FROM=<sweep> SUBSTEPS=1
#
# With DT_FROM, each case uses the time step chosen automatically in the folder
# of the same name of that sweep (read from its simmsus.log), divided by
# SUBSTEPS, and records every SUBSTEPS times as many steps, so that the results
# are recorded at the same times. Used to compare executables that differ only
# in the contact; without DT_FROM the time step is chosen automatically.
#
# The folders are called lambda_<value>, or phi_<value> if there is more than
# one volume fraction (and then only one lambda is accepted), or alpha_<value>
# if there is more than one Langevin parameter (and then only one lambda and one
# volume fraction are accepted). Without ALPHAS, alpha is that of simconfig.dat.
# The results are read by analyze_relaxation.py.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../../validation/common.sh

SWEEP="${1:?usage: ./run.sh sweep_lambda_<name> | sweep_phi_<name>}"
LAMBDAS="${LAMBDAS:-1.0 1.4444 1.8889 2.3333 2.7778 3.2222 3.6667 4.1111 4.5556 5.0}"
PHIS="${PHIS:-0.15}"
ALPHAS="${ALPHAS:-}"
N="${N:-128}"
REALIZATIONS="${REALIZATIONS:-50}"
TIME="${TIME:-60}"
HI="${HI:-TRUE}"
DT_FROM="${DT_FROM:-}"
SUBSTEPS="${SUBSTEPS:-1}"
[[ -z "$DT_FROM" && "$SUBSTEPS" != 1 ]] && die "SUBSTEPS needs DT_FROM"

sweep_phi=false
if [[ $(wc -w <<< "$PHIS") -gt 1 ]]; then
  sweep_phi=true
  [[ $(wc -w <<< "$LAMBDAS") -eq 1 ]] || die "give a single value in LAMBDAS for a sweep in PHIS"
fi
sweep_alpha=false
if [[ $(wc -w <<< "$ALPHAS") -gt 1 ]]; then
  sweep_alpha=true
  [[ $(wc -w <<< "$LAMBDAS") -eq 1 && $(wc -w <<< "$PHIS") -eq 1 ]] ||
    die "give a single value in LAMBDAS and in PHIS for a sweep in ALPHAS"
fi

seed=0
for lambda in $LAMBDAS; do
for phi in $PHIS; do
for alpha in ${ALPHAS:-default}; do
  seed=$((seed + 1))
  dir="${SWEEP}/lambda_$(printf '%.4f' "$lambda")"
  $sweep_phi && dir="${SWEEP}/phi_$(printf '%.4f' "$phi")"
  $sweep_alpha && dir="${SWEEP}/alpha_$(printf '%.4f' "$alpha")"
  mkdir -p "$dir"
  if [[ ! -f "$dir/finished" ]]; then
    cp simconfig.dat "$dir/"
    set_parameter "$dir/simconfig.dat" "LAMBDA"                            "$lambda"
    set_parameter "$dir/simconfig.dat" "VOLUME FRACTION OF PARTICLES"      "$phi"
    set_parameter "$dir/simconfig.dat" "NUMBER OF PARTICLES"               "$N"
    set_parameter "$dir/simconfig.dat" "NUMBER OF REALIZATIONS"            "$REALIZATIONS"
    set_parameter "$dir/simconfig.dat" "SIMULATION TIME"                   "$TIME"
    set_parameter "$dir/simconfig.dat" "ACCOUNT HYDRODYNAMIC INTERACTIONS" "$HI"
    set_parameter "$dir/simconfig.dat" "RANDOM SEED (0 = SYSTEM CLOCK)"    "$seed"
    set_parameter "$dir/simconfig.dat" "PARALLEL MODE (SERIAL, OPENMP, OPENACC)" "$MODE"
    [[ "$alpha" == default ]] || set_parameter "$dir/simconfig.dat" "ALPHA" "$alpha"
    if [[ -n "$DT_FROM" ]]; then
      ref="$DT_FROM/$(basename "$dir")/simmsus.log"
      dt_ref=$(awk '/Automatic time step: dt =/ {print $NF; exit}' "$ref" 2>/dev/null)
      [[ -n "$dt_ref" ]] || die "no automatic time step in $ref"
      store=$(awk -F': ' '/STEP FOR STORING THE RESULTS/ {print $2 + 0}' "$dir/simconfig.dat")
      set_parameter "$dir/simconfig.dat" "NUMERICAL TIME-STEP" \
        "$(awk -v d="$dt_ref" -v k="$SUBSTEPS" 'BEGIN {print d / k}')"
      set_parameter "$dir/simconfig.dat" "STEP FOR STORING THE RESULTS" $((store * SUBSTEPS))
    fi
  fi
  run_case "$dir"
done
done
done
wait_cases
