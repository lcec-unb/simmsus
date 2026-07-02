#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

RESULTS_DIR="results"
OUT="${RESULTS_DIR}/openmp_scaling.dat"

if [[ ! -d "$RESULTS_DIR" ]]; then
  echo "Error: directory '$RESULTS_DIR' not found."
  exit 1
fi

: > "$OUT"

for file in "${RESULTS_DIR}"/log_openmp_*.txt; do
  [[ -f "$file" ]] || continue

  nt=$(basename "$file" | sed -E 's/log_openmp_([0-9]+)\.txt/\1/')

  time=$(awk '
    /TOTAL SIMULATION TIME:/ {
      print $(NF-1)
    }
  ' "$file")

  if [[ -n "$time" ]]; then
    printf "%d %.8f\n" "$nt" "$time" >> "$OUT"
  else
    echo "Warning: simulation time not found in $file" >&2
  fi
done

sort -n -k1,1 "$OUT" -o "$OUT"

echo "Data saved in $OUT"

gnuplot plot.gnu

echo "Plot saved in ${RESULTS_DIR}/openmp_scaling.png"
