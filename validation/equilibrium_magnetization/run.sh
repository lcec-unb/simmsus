#!/usr/bin/env bash
# Equilibrium magnetization as a function of the volume fraction.
#
# One simulation for each pair (lambda, phi), one after the other. Cases that
# have already finished are skipped, so that an interrupted sweep continues
# from where it stopped.
#
# Usage:   ./run.sh                       OpenMP
#          MODE=OPENACC ./run.sh          GPU
#          MODE=OPENACC JOBS=3 ./run.sh   GPU, three simulations at a time
# Options: LAMBDAS="1 2" PHIS="0.05 0.10" N=128 REALIZATIONS=50 TIME=12 ./run.sh

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh

LAMBDAS="${LAMBDAS:-0.5 1 2}"
PHIS="${PHIS:-0.04 0.08 0.12 0.16 0.20}"
N="${N:-128}"
REALIZATIONS="${REALIZATIONS:-50}"
TIME="${TIME:-12}"

for lambda in $LAMBDAS; do
  for phi in $PHIS; do
    dir="cases/lambda_${lambda}/phi_${phi}"
    mkdir -p "$dir"
    if [[ ! -f "$dir/finished" ]]; then
      cp simconfig.dat "$dir/"
      set_parameter "$dir/simconfig.dat" "LAMBDA"                       "$lambda"
      set_parameter "$dir/simconfig.dat" "VOLUME FRACTION OF PARTICLES" "$phi"
      set_parameter "$dir/simconfig.dat" "NUMBER OF PARTICLES"          "$N"
      set_parameter "$dir/simconfig.dat" "NUMBER OF REALIZATIONS"       "$REALIZATIONS"
      set_parameter "$dir/simconfig.dat" "SIMULATION TIME"              "$TIME"
      set_parameter "$dir/simconfig.dat" "PARALLEL MODE (SERIAL, OPENMP, OPENACC)" "$MODE"
    fi
    run_case "$dir"
  done
done
wait_cases

./postprocess.sh
