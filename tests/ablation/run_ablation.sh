#!/usr/bin/env bash
# ======================================================================
# SIMMSUS - ablation campaign: effect of each correction on mean
# properties of the suspension
#
# Runs every executable bin/B*.ex (see build_binaries.sh) on every case,
# one simulation after the other, detached from the terminal (nohup).
# Finished runs are skipped, so the same command resumes the campaign.
#
# Cases (derived from the validation suites, N = 500, 100 realizations):
#   M1_phi*     dipolar validation (Brownian, no HI, lambda=1, alpha=1),
#               phi = 0.05, 0.10, 0.15, 0.20
#   M2_lambda*  phi = 0.15, lambda = 1, 3, 5 (strong coupling)
#   S1_phi*     sedimentation validation (HI), phi = 0.05, 0.10, 0.20
#
# Usage:
#   ./run_ablation.sh            starts (or resumes) the campaign
#   ./run_ablation.sh --quick    tiny version (N=64, 4 realizations,
#                                SERIAL) to test the pipeline
# Environment: BINS="B0 B4" and CASES="M1_phi0.05 S1_phi0.10" restrict
# the campaign.
# ======================================================================

set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/../.." && pwd)"
SEED=20261215

QUICK=0
WORKER=0
for a in "$@"; do
  case "$a" in
    --quick)  QUICK=1 ;;
    --worker) WORKER=1 ;;
  esac
done
RUNS="${HERE}/runs"
[[ $QUICK -eq 1 ]] && RUNS="${HERE}/runs_quick"

ALL_BINS=(B0 B1 B2 B3 B4)
read -r -a BINS_SEL <<< "${BINS:-${ALL_BINS[*]}}"

DIPOLAR="${REPO}/validation/DIPOLAR_INTERACTIONS_VALIDATION/simconfig.dat"
HYDRO="${REPO}/validation/HYDRODYNAMIC_INTERACTIONS_VALIDATION/simconfig.dat"

# id | base | modifications (key=value;...)
CASE_TABLE=(
  "M1_phi0.05|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=5.0000E-02"
  "M1_phi0.10|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=1.0000E-01"
  "M1_phi0.15|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=1.5000E-01"
  "M1_phi0.20|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=2.0000E-01"
  "M2_lambda1|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=1.5000E-01;LAMBDA=1.0000E+00"
  "M2_lambda3|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=1.5000E-01;LAMBDA=3.0000E+00"
  "M2_lambda5|${DIPOLAR}|VOLUME FRACTION OF PARTICLES=1.5000E-01;LAMBDA=5.0000E+00"
  "S1_phi0.05|${HYDRO}|VOLUME FRACTION OF PARTICLES=5.0000E-02"
  "S1_phi0.10|${HYDRO}|VOLUME FRACTION OF PARTICLES=1.0000E-01"
  "S1_phi0.20|${HYDRO}|VOLUME FRACTION OF PARTICLES=2.0000E-01"
)

# Replaces the value after the colon of the line starting with <key>
set_key () {
  local file="$1" key="$2" val="$3"
  awk -v key="$key" -v val="$val" '
    {
      line = $0; sub(/^[ \t]+/, "", line)
      if (index(line, key) == 1) { sub(/:.*$/, ": " val); print; next }
      print
    }' "$file" > "${file}.tmp" && mv "${file}.tmp" "$file"
}

make_config () {
  local base="$1" mods="$2" out="$3" parallel="$4"
  cp "$base" "$out"
  IFS=';' read -r -a pairs <<< "$mods"
  for p in "${pairs[@]}"; do set_key "$out" "${p%%=*}" "${p#*=}"; done
  set_key "$out" "PARALLEL MODE" "$parallel"
  if [[ $QUICK -eq 1 ]]; then
    set_key "$out" "NUMBER OF PARTICLES"    "00064"
    set_key "$out" "NUMBER OF REALIZATIONS" "00004"
    set_key "$out" "SIMULATION TIME"        "5.0000E-01"
  fi
  # Seed line (absent in the validation files: optional entry)
  if grep -q "RANDOM SEED" "$out"; then
    set_key "$out" "RANDOM SEED" "$SEED"
  else
    printf '\n- RANDOM NUMBER GENERATOR\n\n RANDOM SEED (0 = SYSTEM CLOCK).........: %s\n' "$SEED" >> "$out"
  fi
}

# ----------------------------------------------------------------------
if [[ $WORKER -eq 0 ]]; then
  for B in "${BINS_SEL[@]}"; do
    [[ -x "${HERE}/bin/${B}.ex" ]] || { echo "ERROR: ${HERE}/bin/${B}.ex not found (run build_binaries.sh)"; exit 1; }
  done
  mkdir -p "$RUNS"
  nohup bash "${HERE}/run_ablation.sh" --worker "$@" > "${RUNS}/ablation.log" 2>&1 &
  echo "Ablation campaign started in background (PID $!)"
  echo "Follow : tail -f ${RUNS}/ablation.log"
  echo "Results: python3 ${HERE}/analyze_ablation.py ${RUNS}"
  exit 0
fi

PARALLEL="OPENACC"
[[ $QUICK -eq 1 ]] && PARALLEL="SERIAL"

echo "Ablation campaign started: $(date)"
for entry in "${CASE_TABLE[@]}"; do
  IFS='|' read -r CASE BASE MODS <<< "$entry"
  if [[ -n "${CASES:-}" && " ${CASES} " != *" ${CASE} "* ]]; then continue; fi

  for B in "${BINS_SEL[@]}"; do
    DIR="${RUNS}/${CASE}/${B}"
    if [[ -f "${DIR}/DONE" ]]; then
      echo ">> ${CASE} ${B}: already done - skipped"
      continue
    fi
    rm -rf "$DIR"; mkdir -p "$DIR"
    make_config "$BASE" "$MODS" "${DIR}/simconfig.dat" "$PARALLEL"

    echo ">> ${CASE} ${B}: started $(date +%H:%M:%S)"
    T0=$(date +%s)
    if ( cd "$DIR" && "${HERE}/bin/${B}.ex" > run.log 2>&1 ); then
      # Large raw files are not needed by the analysis
      rm -f "${DIR}"/velocity*.plt "${DIR}"/position*
      touch "${DIR}/DONE"
      echo "   finished in $(( ($(date +%s) - T0) / 60 )) min"
    else
      echo "   ERROR: simulation failed, see ${DIR}/run.log"
    fi
  done
done
echo "Ablation campaign finished: $(date)"
echo "Analysis: python3 ${HERE}/analyze_ablation.py ${RUNS}"
