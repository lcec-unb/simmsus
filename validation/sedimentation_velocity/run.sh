#!/usr/bin/env bash
# Mean sedimentation velocity of non-Brownian, non-magnetic suspensions.
#
#   ordered      simple cubic arrangement (Hasimoto)
#   homogeneous  random hard-sphere arrangements, average over realizations
#                (Batchelor, Brady and Durlofsky)
#   box_size     the same for boxes with different numbers of particles
#   settling     particles free to move, average in time (Richardson and Zaki)
#
# Cases that have already finished are skipped, so that an interrupted sweep
# continues from where it stopped.
#
# Usage:   ./run.sh                          all the cases, OpenMP
#          MODE=OPENACC ./run.sh             all the cases, GPU
#          ./run.sh ordered homogeneous      only these
#          JOBS=3 ./run.sh                   three simulations at a time

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh

# prepare <folder> <phi> <N> <realizations> <ordered: TRUE|FALSE> <static: TRUE|FALSE>
prepare () {
  local dir="$1"
  mkdir -p "$dir"
  [[ -f "$dir/finished" ]] && return
  cp simconfig.dat "$dir/"
  set_parameter "$dir/simconfig.dat" "VOLUME FRACTION OF PARTICLES"           "$2"
  set_parameter "$dir/simconfig.dat" "NUMBER OF PARTICLES"                    "$3"
  set_parameter "$dir/simconfig.dat" "NUMBER OF REALIZATIONS"                 "$4"
  set_parameter "$dir/simconfig.dat" "ORDERED (T) OR RANDOM (F) ARRANGEMENT"  "$5"
  set_parameter "$dir/simconfig.dat" "STATIC (T) OR DYNAMIC (F) SIMULATION"   "$6"
  set_parameter "$dir/simconfig.dat" "PARALLEL MODE (SERIAL, OPENMP, OPENACC)" "$MODE"
  # A static simulation has a single time step, which must be stored
  if [[ "$6" == TRUE ]]; then set_parameter "$dir/simconfig.dat" "STEP FOR STORING THE RESULTS" 1; fi
}

for group in ${@:-ordered homogeneous box_size settling}; do
  echo "$group"
  case "$group" in
    ordered)
      for phi in 0.001 0.005 0.01 0.02 0.04 0.07 0.10 0.15 0.20; do
        dir="cases/ordered/phi_${phi}"
        prepare "$dir" "$phi" 64 1 TRUE TRUE; run_case "$dir"
      done ;;
    homogeneous)
      for phi in 0.01 0.02 0.03 0.04 0.05 0.06 0.08 0.10 0.12 0.14 0.16 0.18 0.20; do
        dir="cases/homogeneous/phi_${phi}"
        prepare "$dir" "$phi" 500 200 FALSE TRUE; run_case "$dir"
      done ;;
    box_size)
      for size in "27 800" "64 800" "125 400" "343 400" "1000 100"; do
        read -r particles realizations <<< "$size"
        dir="cases/box_size/N_${particles}"
        prepare "$dir" 0.10 "$particles" "$realizations" FALSE TRUE; run_case "$dir"
      done ;;
    settling)
      for phi in 0.01 0.02 0.05 0.08 0.11 0.14 0.17 0.20; do
        dir="cases/settling/phi_${phi}"
        prepare "$dir" "$phi" "${N:-128}" "${REALIZATIONS:-50}" FALSE FALSE; run_case "$dir"
      done ;;
    *) die "unknown group: $group" ;;
  esac
done
wait_cases

./postprocess.sh
