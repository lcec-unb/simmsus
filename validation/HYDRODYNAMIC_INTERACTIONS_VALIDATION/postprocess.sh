#!/usr/bin/env bash
set -euo pipefail

# Post-processing script for sedimentation validation:
# 1) Reads average_velocity.plt inside phi_* folders.
# 2) Computes temporal averages of column 3 (U) and column 7 (error bar).
# 3) Writes simmsus_predictions.dat with columns: Phi U Erro.
# 4) Splits literature_database.dat into temporary files.
# 5) Calls gnuplot using plot.gnu.

PRED_FILE="simmsus_predictions.dat"
LIT_FILE="literature_database.dat"
PLOT_SCRIPT="plot.gnu"

if [[ ! -f "$LIT_FILE" ]]; then
    echo "Error: $LIT_FILE not found in current directory." >&2
    exit 1
fi

if [[ ! -f "$PLOT_SCRIPT" ]]; then
    echo "Error: $PLOT_SCRIPT not found in current directory." >&2
    exit 1
fi

tmp_rows="$(mktemp)"

for dir in phi_*; do
    [[ -d "$dir" ]] || continue

    phi="${dir#phi_}"
    av_file="$dir/average_velocity.plt"

    if [[ ! -f "$av_file" ]]; then
        echo "Warning: $av_file not found. Skipping $dir." >&2
        continue
    fi

    awk -v phi="$phi" '
        BEGIN {
            sum_u = 0.0
            sum_e = 0.0
            n = 0
        }
        /^[[:space:]]*Variables/ { next }
        NF >= 7 {
            sum_u += $3
            sum_e += $7
            n++
        }
        END {
            if (n > 0) {
                printf "%.8f %.12e %.12e\n", phi, sum_u/n, sum_e/n
            }
        }
    ' "$av_file" >> "$tmp_rows"
done

{
    echo "# Phi U Erro"
    sort -n "$tmp_rows"
} > "$PRED_FILE"

rm -f "$tmp_rows"

# Split literature database into simple 3-column files readable by gnuplot.
rm -f literature_batchelor.dat literature_brady.dat literature_richardson_zaki.dat

awk '
    BEGIN { zone = "" }

    /^[[:space:]]*variables/ || /^[[:space:]]*Variables/ {
        next
    }

    /^[[:space:]]*zone/ || /^[[:space:]]*Zone/ {
        if ($0 ~ /Batchelor/) {
            zone = "literature_batchelor.dat"
        } else if ($0 ~ /Brady/) {
            zone = "literature_brady.dat"
        } else if ($0 ~ /Richardson-Zaki/) {
            zone = "literature_richardson_zaki.dat"
        } else {
            zone = ""
        }
        next
    }

    NF >= 3 && zone != "" {
        print $1, $2, $3 >> zone
    }
' "$LIT_FILE"

gnuplot "$PLOT_SCRIPT"

echo "Generated:"
echo "  $PRED_FILE"
echo "  sedimentation_validation.png"
