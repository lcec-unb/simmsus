#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

OUT="simmsus_magnetization.dat"
: > "$OUT"

for p in $(seq 0.01 0.01 0.20); do
  phi=$(printf "%.2f" "$p")
  dir="phi_${phi}"
  file="${dir}/magnetization.plt"

  if [[ ! -f "$file" ]]; then
    echo "Warning: file not found: $file" >&2
    continue
  fi

  awk -v phi="$phi" '
    BEGIN {
      cap = 1000
      n = 0
      idx = 0
    }

    /^ *[Vv]ariables *=/ { next }

    NF >= 7 && $(NF-1) ~ /^[+-]?[0-9]*\.?[0-9]+([Ee][+-]?[0-9]+)?$/ {
      val = $(NF-1) + 0.0   # penúltima coluna = Mz
      buf[idx % cap] = val * phi
      idx++
      if (n < cap) n++
    }

    END {
      if (n == 0) {
        printf("%.2f 0.0000E+00 0.0000E+00\n", phi)
        exit
      }

      sum = 0.0
      sumsq = 0.0

      for (i = 0; i < n; i++) {
        x = buf[i]
        sum += x
        sumsq += x*x
      }

      mean = sum / n

      if (n > 1) {
        var = (sumsq - n*mean*mean) / (n - 1)
      } else {
        var = 0.0
      }

      std = (var > 0.0 ? sqrt(var) : 0.0)

      printf("%.2f %.8E %.8E\n", phi, mean, std)
    }
  ' "$file" >> "$OUT"
done

echo "Results saved in $OUT"

gnuplot plot.gnu

echo "Plot saved in magnetization_validation.png"
