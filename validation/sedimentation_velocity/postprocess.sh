#!/usr/bin/env bash
# Mean sedimentation velocities (files in results/) and figures.
#
# Velocities are positive downwards and divided by the Stokes velocity of an
# isolated particle. The error bars are the standard error among the
# realizations, which are independent.
#
# Size of the box. In a periodic box with N particles the mean velocity of a
# random arrangement is smaller than that of an unbounded suspension by
#     1.7601 S0 (phi/N)^(1/3),    S0 = (1 - phi)^4/(1 + 2 phi)^2,
# where S0 is the structure factor of hard spheres at zero wave number. This
# value is added to obtain the velocity of the unbounded suspension. The same
# correction is used for the particles free to move.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh

# Initial transient discarded in the settling simulations (in units of a/U_s)
T_START="${T_START:-20}"
mkdir -p results

# mean_velocity <folder> <t_start>: mean and standard error
mean_velocity () {
  local interval
  interval=$(tr '\r' '\n' < "$1/simmsus.log" | sed -n 's/.*time interval = *//p' | head -1)
  awk -v t0="$2" -v interval="${interval:-0}" '
    FNR == 1 { if (n) print s/n; s = n = record = 0 }
    /zone/   { record++; next }
    NF == 3 && record*interval >= t0 { s -= $3; n++ }
    END      { if (n) print s/n }' "$1"/velocity*.plt | mean_and_error
}

# table <group> <prefix of the folders> <t_start>: lines "parameter U error"
table () {
  local dir
  for dir in cases/"$1"/"$2"_*; do
    [[ -f "$dir/finished" ]] && echo "${dir##*/"$2"_} $(mean_velocity "$dir" "$3")"
  done | sort -g
}

unbounded='function unbounded(u, phi, N) {
  return u + 1.7601*(1 - phi)^4/(1 + 2*phi)^2*(phi/N)^(1/3) }'

if [[ -d cases/ordered ]]; then
  { echo "# Simple cubic arrangement"; echo "# phi   U/Us"
    table ordered phi 0 | awk '{ print $1, $2 }'; } > results/ordered.dat
fi

if [[ -d cases/homogeneous ]]; then
  { echo "# Random hard-sphere arrangements, N = 500"
    echo "# phi   U/Us (periodic box)   standard_error   U/Us (unbounded suspension)"
    table homogeneous phi 0 | awk "$unbounded"'{ printf "%s %s %s %.6f\n", $1, $2, $3, unbounded($2, $1, 500) }'
  } > results/homogeneous.dat
fi

if [[ -d cases/box_size ]]; then
  { echo "# Random hard-sphere arrangements, phi = 0.10"
    echo "# N   U/Us (periodic box)   standard_error   U/Us (unbounded suspension)"
    table box_size N 0 | awk "$unbounded"'{ printf "%s %s %s %.6f\n", $1, $2, $3, unbounded($2, 0.10, $1) }'
  } > results/box_size.dat
fi

if [[ -d cases/settling ]]; then
  N=$(awk -F: '/NUMBER OF PARTICLES/ { print $2 + 0; exit }' cases/settling/phi_*/simconfig.dat)
  { echo "# Particles free to move, N = ${N}, average for t > ${T_START} a/Us"
    echo "# phi   U/Us (periodic box)   standard_error   U/Us (unbounded suspension)"
    table settling phi "$T_START" | awk -v N="$N" "$unbounded"'{ printf "%s %s %s %.6f\n", $1, $2, $3, unbounded($2, $1, N) }'
  } > results/settling.dat
fi

ls results/*.dat
for figure in plot_*.gnu; do LC_ALL=C.UTF-8 gnuplot "$figure"; done
