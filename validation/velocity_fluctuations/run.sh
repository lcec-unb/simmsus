#!/usr/bin/env bash
# Velocity fluctuations and dispersion of the particles.
#
#   self_diffusion  Brownian hard spheres without hydrodynamic interactions:
#                   long-time self-diffusion (Hanna, Hess and Klein), and the
#                   same case with half the time step and with records four
#                   times closer
#   box_size        random hard-sphere arrangements that settle with
#                   hydrodynamic interactions: variance of the velocities
#                   against the size of the periodic box (Caflisch and Luke)
#   settling        the same particles free to move: autocorrelation of the
#                   velocities, dispersion and density fluctuations
#
# Cases that have already finished are skipped, so that an interrupted sweep
# continues from where it stopped.
#
# Usage:   ./run.sh                          all the cases, OpenMP
#          ./run.sh box_size                 only this one
#          JOBS=3 ./run.sh                   three simulations at a time

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh

# prepare <folder> <base simconfig> <entry=value>...
prepare () {
  local dir="$1" base="$2" pair
  shift 2
  mkdir -p "$dir"
  [[ -f "$dir/finished" ]] && return
  cp "$base" "$dir/simconfig.dat"
  set_parameter "$dir/simconfig.dat" "PARALLEL MODE (SERIAL, OPENMP, OPENACC)" "$MODE"
  for pair in "$@"; do
    set_parameter "$dir/simconfig.dat" "${pair%%=*}" "${pair#*=}"
  done
}

for group in ${@:-self_diffusion box_size settling}; do
  echo "$group"
  case "$group" in
    self_diffusion)
      for phi in 0.05 0.10 0.15; do
        dir="cases/self_diffusion/phi_${phi}"
        prepare "$dir" simconfig_brownian.dat "VOLUME FRACTION OF PARTICLES=$phi"
        run_case "$dir"
      done
      dir="cases/self_diffusion/half_time_step"
      prepare "$dir" simconfig_brownian.dat "VOLUME FRACTION OF PARTICLES=0.10" \
        "NUMERICAL TIME-STEP=2e-4" "STEP FOR STORING THE RESULTS=200"
      run_case "$dir"
      dir="cases/self_diffusion/closer_records"
      prepare "$dir" simconfig_brownian.dat "VOLUME FRACTION OF PARTICLES=0.10" \
        "STEP FOR STORING THE RESULTS=25"
      run_case "$dir" ;;
    box_size)
      for spec in "0.05 64 400" "0.05 125 400" "0.05 216 400" "0.05 343 300" \
                  "0.05 512 200" "0.05 729 200" "0.05 1000 150" "0.05 1728 80" \
                  "0.02 216 400" "0.02 512 200" "0.02 1000 150" \
                  "0.10 216 400" "0.10 512 200" "0.10 1000 150"; do
        read -r phi particles realizations <<< "$spec"
        dir="cases/box_size/phi_${phi}_N_${particles}"
        prepare "$dir" simconfig_settling.dat "VOLUME FRACTION OF PARTICLES=$phi" \
          "NUMBER OF PARTICLES=$particles" "NUMBER OF REALIZATIONS=$realizations" \
          "STATIC (T) OR DYNAMIC (F) SIMULATION=TRUE" "STEP FOR STORING THE RESULTS=1"
        run_case "$dir"
      done ;;
    settling)
      for spec in "64 40" "128 20" "256 10"; do
        read -r particles realizations <<< "$spec"
        dir="cases/settling/N_${particles}"
        prepare "$dir" simconfig_settling.dat "NUMBER OF PARTICLES=$particles" \
          "NUMBER OF REALIZATIONS=$realizations" "SIMULATION TIME=600"
        run_case "$dir"
      done ;;
    *) die "unknown group: $group" ;;
  esac
done
wait_cases

./postprocess.sh
