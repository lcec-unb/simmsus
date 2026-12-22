#!/usr/bin/env bash
# Averages of the simulations (files in results/) and figures.
#
# All the values come from velocity_statistics.dat, written by the statistical
# analysis of SIMMSUS, and from the time series of each simulation. Velocities
# are divided by the Stokes velocity U_s (settling) or by D0/a (Brownian), and
# lengths by the radius a.
#
# Box size. In a periodic box of side l, the variance of the velocities of a
# random arrangement of hard spheres grows linearly with l (Caflisch and Luke).
# For point forces, summing over the Fourier modes of the box,
#     <U'_z^2> = 0.5165 phi S0 l,   <U'_x^2> = 0.04167 phi S0 l,
# where z is the direction of gravity and S0 = (1 - phi)^4/(1 + 2 phi)^2 the
# structure factor of hard spheres at zero wave number. The finite size of the
# particles and their pair structure add terms independent of l and of order
# 1/l, so the variance divided by these values tends to 1 as a/l -> 0.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh
mkdir -p results

# summary <folder> <quantity>: the six numbers of a line of velocity_statistics.dat
summary () {
  awk -v q="$2" '$1 == q { print $2, $3, $4, $5, $6, $7 }' "$1/velocity_statistics.dat"
}
# parameter <folder> <entry>: value of an entry of simconfig.dat
parameter () {
  awk -F: -v name="$2" 'index($1, name) == 2 { print $2 + 0; exit }' "$1/simconfig.dat"
}

if [[ -d cases/self_diffusion ]]; then
  {
    echo "# Brownian hard spheres without hydrodynamic interactions, D in units of D0"
    echo "# case   phi   D (mean of x, y, z)   error   V (mean)   T (mean)   records apart   dt"
    for dir in cases/self_diffusion/*; do
      [[ -f "$dir/finished" ]] || continue
      phi=$(parameter "$dir" "VOLUME FRACTION OF PARTICLES")
      dt=$(tr '\r' '\n' < "$dir/simmsus.log" | sed -n 's/.*Automatic time step: dt = *//p' | head -1)
      [[ -n "$dt" ]] || dt=$(parameter "$dir" "NUMERICAL TIME-STEP")
      n2=$(parameter "$dir" "STEP FOR STORING THE RESULTS")
      d=$(summary "$dir" dispersion); v=$(summary "$dir" variance); t=$(summary "$dir" correlation_time)
      echo "${dir##*/} $phi $d | $v | $t | $n2 $dt" | awk '{
        printf "%-16s %s %.4f %.4f %.3f %.4f %d %s\n", $1, $2, ($3+$5+$7)/3, sqrt($4^2+$6^2+$8^2)/3,
               ($10+$12+$14)/3, ($17+$19+$21)/3, $24, $25 }'
    done
  } > results/self_diffusion.dat
fi

if [[ -d cases/box_size ]]; then
  {
    echo "# Random hard-sphere arrangements that settle, variance of the velocities"
    echo "# phi   N   l/a   Vzz   error   Vxx (mean of x and y)   error   Vzz/(0.5165 phi S0 l)   error   Vxx/(0.04167 phi S0 l)   error   a/l"
    for dir in cases/box_size/*; do
      [[ -f "$dir/finished" ]] || continue
      phi=$(parameter "$dir" "VOLUME FRACTION OF PARTICLES")
      n=$(parameter "$dir" "NUMBER OF PARTICLES")
      echo "$phi $n $(summary "$dir" variance)" | awk '{
        phi = $1; n = $2; l = (n*4*3.1416/(3*phi))^(1/3); S0 = (1 - phi)^4/(1 + 2*phi)^2
        vz = $7; ez = $8; vx = ($3 + $5)/2; ex = sqrt($4^2 + $6^2)/2
        az = 0.5165*phi*S0*l; ax = 0.04167*phi*S0*l
        printf "%s %d %.3f %.6f %.6f %.6f %.6f %.5f %.5f %.5f %.5f %.6f\n",
               phi, n, l, vz, ez, vx, ex, vz/az, ez/az, vx/ax, ex/ax, 1/l }'
    done | sort -k1,1g -k2,2n
  } > results/box_size.dat
fi

if [[ -d cases/settling ]]; then
  {
    echo "# Particles free to settle, phi = 0.05, averages over the last 30% of the run"
    echo "# N   l/a   Vzz   Vxx   Tz   Tx   Dzz   error   Dxx   error   (D from the displacements; x = mean of x and y)"
    for dir in cases/settling/*; do
      [[ -f "$dir/finished" ]] || continue
      n=$(parameter "$dir" "NUMBER OF PARTICLES")
      echo "$n $(summary "$dir" variance) $(summary "$dir" correlation_time) $(summary "$dir" dispersion)" | awk '{
        l = ($1*4*3.1416/(3*0.05))^(1/3)
        printf "%d %.2f %.4f %.4f %.2f %.2f %.3f %.3f %.4f %.4f\n", $1, l, $6, ($2+$4)/2,
               $12, ($8+$10)/2, $18, $19, ($14+$16)/2, sqrt($15^2+$17^2)/2 }'
      # time series: autocorrelation, dispersion, variance and density fluctuations
      cp "$dir/self_correlation.plt"    "results/autocorrelation_N_${n}.dat"
      cp "$dir/dispersion.plt"          "results/dispersion_N_${n}.dat"
      cp "$dir/variance.plt"            "results/variance_N_${n}.dat"
      cp "$dir/density_fluctuation.plt" "results/density_N_${n}.dat"
    done | sort -n
  } > results/settling.dat
fi

ls results/*.dat
for figure in plot_*.gnu; do
  LC_ALL=C.UTF-8 gnuplot "$figure" 2>/dev/null || echo "$figure: results missing, figure skipped"
done
