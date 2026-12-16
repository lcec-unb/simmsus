#!/usr/bin/env bash
# Average magnetization of each case and figure magnetization.png.
#
# The magnetization of each realization is averaged in time after the initial
# transient (T_START, in units of a^2/D). The error bar is the standard error
# among the realizations, which are independent.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../common.sh

T_START="${T_START:-4}"
mkdir -p results

for folder in cases/lambda_*; do
  lambda="${folder#cases/lambda_}"
  out="results/lambda_${lambda}.dat"
  echo "# lambda = ${lambda}, alpha = 1"         >  "$out"
  echo "# phi   M/Ms   standard_error"           >> "$out"
  for dir in "$folder"/phi_*; do
    [[ -f "$dir/finished" ]] || continue
    stats=$(awk -v t0="$T_START" 'NR > 1 && $1 >= t0 { s[$2] += $5; n[$2]++ }
              END { for (r in s) print s[r]/n[r] }' \
              "$dir/magnetization_realizations.plt" | mean_and_error)
    echo "${dir##*/phi_} $stats" >> "$out"
  done
  echo "$out"
done

LC_ALL=C.UTF-8 gnuplot plot.gnu
echo "magnetization.png"
