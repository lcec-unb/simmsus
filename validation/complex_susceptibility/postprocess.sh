#!/usr/bin/env bash
# Complex susceptibility of each simulation, theory at the same frequencies,
# and the figure. Writes results/susceptibility_<group>.dat and results/theory.dat.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export LC_ALL=C
mkdir -p results
T0=10
ALPHA=1
CHIL=0.4          # 8 lambda phi, lambda = 1, phi = 0.05
TAUB=0.666667     # Brownian rotational time 1/(2 D_r), D_r = 3/4

for group in debye dipolar dipolar_hi; do
  [[ -d cases/$group ]] || continue
  {
    echo "# $group: omega, omega tau_B, chi', error, chi'', error, periods, realizations"
    for dir in cases/$group/omega_*; do
      [[ -f $dir/finished ]] || continue
      omega=${dir##*omega_}
      awk -v omega="$omega" -v alpha=$ALPHA -v t0=$T0 -f susceptibility.awk \
        "$dir/magnetization_realizations.plt" |
        awk -v tb=$TAUB '{ printf "%s %.4f %s %s %s %s %s %s\n", $1, $1*tb, $2, $3, $4, $5, $6, $7 }'
    done | sort -g
  } > "results/susceptibility_$group.dat"
done

# Theory on a fine grid of frequencies, over the same transient and windows
{
  echo "# omega, omega tau_B, then chi' and chi'' of: Brown (exact, no interactions),"
  echo "# Berkov et al. 2009 with chi_L = 0 and with chi_L = $CHIL, linear limits with chi_L = 0 and $CHIL"
  awk 'BEGIN { for (i = 0; i <= 40; i++) printf "%.5f\n", 0.3*10^(i/20) }' |
  while read -r omega; do
    tw=$(awk -v w="$omega" 'BEGIN { p = 2*3.14159265358979/w; need = (5*p > 20 ? 5*p : 20)
                                     c = int(need/p); if (c*p < need) c++; printf "%.6f", c*p }')
    run () { awk -v model="$1" -v omega="$omega" -v alpha=$ALPHA -v chil="$2" -v t0=$T0 -v tw="$tw" -f theory.awk; }
    echo "$omega $(awk -v w="$omega" -v tb=$TAUB 'BEGIN { printf "%.5f", w*tb }') $(run brown 0) $(run berkov 0) $(run berkov $CHIL) $(run linear 0) $(run linear $CHIL)"
  done
} > results/theory.dat

gnuplot plot.gnu || echo "gnuplot failed: figure skipped"
ls results
