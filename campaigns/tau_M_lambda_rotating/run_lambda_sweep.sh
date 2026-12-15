#!/usr/bin/env bash
# ======================================================================
# SIMMSUS - Sequential sweep in lambda (dipolar coupling parameter)
#
# Collective orientational relaxation time tau_M^dyn as a function of
# lambda, computed from the autocorrelation of the nematic order tensor
# (statistics module -> nematic_relaxation.dat).
#
# lambda = mu0 m^2/(4 pi d^3 kT) (standard convention, see README.md,
# "Dipolar coupling parameter"). Sweeps run with executables older than
# December 2026 used Ewald torques about pi times stronger for the same
# LAMBDA, and direct forces 4 times weaker.
#
# Each simulation is started only after the previous one has finished.
# The questions are asked interactively; the sweep itself then runs
# detached (nohup), so it survives the end of the ssh/terminal session.
#
# Usage:
#   ./run_lambda_sweep.sh                      (interactive)
#   ./run_lambda_sweep.sh --run <sweep_dir>    (worker, called internally;
#                                               can also be used to resume)
# ======================================================================

set -euo pipefail

# Force "C" locale to guarantee decimal point in printf/awk
export LC_ALL=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_PATH="${SCRIPT_DIR}/$(basename "${BASH_SOURCE[0]}")"
LAMBDA_KEY="LAMBDA ................................:"

fmt_sci () {
  # Ex: 1.0000E+00
  awk -v x="$1" 'BEGIN { printf("%.4E", x) }'
}

is_real () {
  [[ "$1" =~ ^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$ ]]
}

# ----------------------------------------------------------------------
# Worker: runs every case of <sweep_dir> sequentially
# ----------------------------------------------------------------------
run_sweep () {
  local ROOT="$1"
  local SUMMARY="${ROOT}/tau_vs_lambda.dat"

  # shellcheck source=/dev/null
  source "${ROOT}/sweep.info"

  if [[ ! -f "$SUMMARY" ]]; then
    echo "# lambda   tau_M_dyn   De_mag_dyn   L_zero   nbins   Mw   rea" > "$SUMMARY"
  fi

  echo "=============================================="
  echo " Sweep started: $(date)"
  echo " Folder: $ROOT"
  echo " Cases : $NCASE  |  lambda in [$LMIN, $LMAX]"
  echo "=============================================="

  for ((i=0; i<NCASE; i++)); do
    local LAM LAMSCI CASEDIR T0 T1 STATUS
    if [[ "$NCASE" -eq 1 ]]; then
      LAM="$LMIN"
    else
      LAM=$(awk -v a="$LMIN" -v b="$LMAX" -v n="$NCASE" -v i="$i" \
            'BEGIN{ printf("%.16g", a + i*(b-a)/(n-1)) }')
    fi
    LAMSCI=$(fmt_sci "$LAM")
    CASEDIR="${ROOT}/lambda_${LAMSCI}"

    # Resume: cases that already finished are skipped
    if [[ -f "${CASEDIR}/nematic_relaxation.dat" ]]; then
      echo ">> Case $((i+1))/$NCASE (lambda = $LAMSCI) already done - skipped"
      continue
    fi

    mkdir -p "$CASEDIR"
    cp -f "${ROOT}/simmsus.ex"    "${CASEDIR}/simmsus.ex"
    cp -f "${ROOT}/simconfig.dat" "${CASEDIR}/simconfig.dat"

    # Replaces only the value after the colon, preserving the key
    awk -v key="$LAMBDA_KEY" -v val="$LAMSCI" '
      {
        lead = $0
        sub(/[^ \t].*$/, "", lead)
        line = $0
        sub(/^[ \t]+/, "", line)
        if (index(line, key) == 1) { print lead key " " val; next }
        print
      }
    ' "${CASEDIR}/simconfig.dat" > "${CASEDIR}/simconfig.dat.tmp"
    mv "${CASEDIR}/simconfig.dat.tmp" "${CASEDIR}/simconfig.dat"

    echo ""
    echo ">> Case $((i+1))/$NCASE : lambda = $LAMSCI   ($(date))"
    T0=$(date +%s)

    set +e
    ( cd "$CASEDIR" && chmod +x simmsus.ex && ./simmsus.ex > run.log 2>&1 )
    STATUS=$?
    set -e

    T1=$(date +%s)
    echo "   finished with status $STATUS after $(( (T1-T0)/60 )) min"

    if [[ $STATUS -eq 0 && -f "${CASEDIR}/nematic_relaxation.dat" ]]; then
      awk -v lam="$LAMSCI" '!/^#/ && NF>0 { print lam, $0 }' \
          "${CASEDIR}/nematic_relaxation.dat" >> "$SUMMARY"
      tail -n 1 "$SUMMARY" | awk '{ printf("   tau_M_dyn = %s   De_mag_dyn = %s\n", $2, $3) }'
    else
      echo "   WARNING: case failed or nematic_relaxation.dat missing - see ${CASEDIR}/run.log"
    fi
  done

  # Final plot of tau_M^dyn(lambda)
  if command -v gnuplot > /dev/null 2>&1; then
    ( cd "$ROOT" && gnuplot "${ROOT}/plot_tau_vs_lambda.gnu" ) \
      && echo ">> Plot: ${ROOT}/tau_vs_lambda.png" \
      || echo ">> WARNING: gnuplot failed"
  else
    echo ">> gnuplot not found - plot with: gnuplot plot_tau_vs_lambda.gnu"
  fi

  echo ""
  echo "=============================================="
  echo " Sweep finished: $(date)"
  echo " Summary: $SUMMARY"
  echo "=============================================="
}

if [[ "${1:-}" == "--run" ]]; then
  run_sweep "${2%/}"
  exit 0
fi

# ----------------------------------------------------------------------
# Interactive part
# ----------------------------------------------------------------------
echo "=============================================="
echo " SIMMSUS - Sequential sweep in lambda"
echo "=============================================="
echo ""

DEF_EXE="${SCRIPT_DIR}/../../src/simmsus.ex"
DEF_CFG="${SCRIPT_DIR}/simconfig.dat"

read -rp "Executable compiled with 'make openacc' [${DEF_EXE}]: " EXE
EXE="${EXE:-$DEF_EXE}"
read -rp "Base simconfig.dat [${DEF_CFG}]: " CFG
CFG="${CFG:-$DEF_CFG}"

[[ -f "$EXE" ]] || { echo "ERROR: executable not found: $EXE"; exit 1; }
[[ -f "$CFG" ]] || { echo "ERROR: simconfig.dat not found: $CFG"; exit 1; }
grep -Fq "$LAMBDA_KEY" "$CFG" || { echo "ERROR: LAMBDA line not found in $CFG"; exit 1; }

if ! grep -Eq "PARALLEL MODE.*: *OPENACC" "$CFG"; then
  echo "WARNING: PARALLEL MODE in $CFG is not OPENACC"
fi
if ! command -v nvidia-smi > /dev/null 2>&1; then
  echo "WARNING: nvidia-smi not found - is this the GPU machine?"
fi

echo ""
while :; do
  read -rp "Number of simulations (integer >= 1): " NCASE
  [[ "$NCASE" =~ ^[0-9]+$ && "$NCASE" -ge 1 ]] && break
  echo "Invalid value."
done
while :; do
  read -rp "Minimum lambda: " LMIN
  is_real "$LMIN" && break
  echo "Invalid value."
done
if [[ "$NCASE" -gt 1 ]]; then
  while :; do
    read -rp "Maximum lambda: " LMAX
    is_real "$LMAX" && break
    echo "Invalid value."
  done
else
  LMAX="$LMIN"
fi

echo ""
echo "Lambda values:"
for ((i=0; i<NCASE; i++)); do
  if [[ "$NCASE" -eq 1 ]]; then LAM="$LMIN"; else
    LAM=$(awk -v a="$LMIN" -v b="$LMAX" -v n="$NCASE" -v i="$i" \
          'BEGIN{ printf("%.16g", a + i*(b-a)/(n-1)) }')
  fi
  echo "  $((i+1))) $(fmt_sci "$LAM")"
done
echo ""
read -rp "Start the sweep? [y/n]: " ANS
[[ "${ANS,,}" == y* ]] || { echo "Aborted."; exit 0; }

STAMP=$(date +"%Y%m%d_%H%M%S")
ROOT="${SCRIPT_DIR}/sweep_lambda_${STAMP}"
mkdir -p "$ROOT"

cp -f "$EXE" "${ROOT}/simmsus.ex"
cp -f "$CFG" "${ROOT}/simconfig.dat"
cat > "${ROOT}/sweep.info" <<EOF
NCASE=${NCASE}
LMIN=${LMIN}
LMAX=${LMAX}
EOF

cat > "${ROOT}/plot_tau_vs_lambda.gnu" <<'EOF'
set terminal pngcairo size 900,650 enhanced font "Helvetica,16"
set output "tau_vs_lambda.png"
set xlabel "{/Symbol l}"
set ylabel "{/Symbol t}_M^{dyn}"
set grid
set key off
set mxtics 2
set mytics 2
plot "tau_vs_lambda.dat" using 1:2 with linespoints pt 7 ps 1.5 lw 2
EOF

nohup bash "$SCRIPT_PATH" --run "$ROOT" > "${ROOT}/sweep.log" 2>&1 &
PID=$!

echo ""
echo "=============================================="
echo " Sweep started in background (PID $PID)"
echo " Folder : $ROOT"
echo " Follow : tail -f ${ROOT}/sweep.log"
echo " Resume : $SCRIPT_PATH --run $ROOT"
echo "=============================================="
