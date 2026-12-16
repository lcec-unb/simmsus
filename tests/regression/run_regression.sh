#!/usr/bin/env bash
# ======================================================================
# SIMMSUS - regression tests
#
# Runs every case of cases/ (short simulations with a fixed random seed)
# and compares the outputs with the references stored in reference/.
#
# Usage:
#   ./run_regression.sh [--exe <simmsus.ex>] [--mode <mode>] [--tol <tol>]
#                       [--update] [case ...]
#
#   --exe     executable to test (default: ../../src/simmsus.ex)
#   --mode    SERIAL, OPENMP or OPENACC: replaces the PARALLEL MODE of the
#             cases (the references are always those of the SERIAL runs)
#   --tol     numerical tolerance instead of byte-identical comparison (other
#             compilers and parallel modes; see compare_outputs.py)
#   --update  regenerates the references with the given executable (gfortran,
#             SERIAL)
#             (only after a deliberate change of the physics!)
# ======================================================================

set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXE="${HERE}/../../src/simmsus.ex"
TOL=""
MODE=""
UPDATE=0
CASES=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --exe)    EXE="$(realpath "$2")"; shift 2 ;;
    --tol)    TOL="$2"; shift 2 ;;
    --mode)   MODE="$2"; shift 2 ;;
    --update) UPDATE=1; shift ;;
    *)        CASES+=("$1"); shift ;;
  esac
done

case "$MODE" in
  ""|SERIAL|OPENMP|OPENACC) ;;
  *) echo "ERROR: unknown mode: $MODE"; exit 1 ;;
esac
if [[ $UPDATE -eq 1 && -n "$MODE" && "$MODE" != SERIAL ]]; then
  echo "ERROR: references are generated in SERIAL mode"; exit 1
fi
[[ -x "$EXE" ]] || { echo "ERROR: executable not found: $EXE"; exit 1; }
if [[ ${#CASES[@]} -eq 0 ]]; then
  for d in "${HERE}"/cases/*/; do CASES+=("$(basename "$d")"); done
fi

# Outputs that do not depend on the dynamics are not compared
EXCLUDE='typical_initial_lattice.plt|run.log|simconfig.dat'

FAILED=0
for c in "${CASES[@]}"; do
  echo ">> ${c}${MODE:+ (${MODE})}"
  WORK=$(mktemp -d)
  cp "${HERE}/cases/${c}/simconfig.dat" "$WORK/"
  if [[ -n "$MODE" ]]; then
    sed -i "s/^\( PARALLEL MODE .*OPENACC): \).*/\1${MODE}/" "$WORK/simconfig.dat"
    grep -q "^ PARALLEL MODE .*OPENACC): ${MODE}\$" "$WORK/simconfig.dat" \
      || { echo "  FAIL     could not set PARALLEL MODE"; FAILED=1; continue; }
  fi
  ( cd "$WORK" && "$EXE" > run.log 2>&1 ) || { echo "  FAIL     simulation crashed (see $WORK/run.log)"; FAILED=1; continue; }

  REF="${HERE}/reference/${c}.tar.gz"
  if [[ $UPDATE -eq 1 ]]; then
    mkdir -p "${HERE}/reference"
    ( cd "$WORK" && ls | grep -v -E "^(${EXCLUDE})$" | tar czf "$REF" -T - )
    echo "  reference updated: $REF"
  else
    [[ -f "$REF" ]] || { echo "  FAIL     no reference for this case (run with --update)"; FAILED=1; continue; }
    mkdir "$WORK/ref"
    tar xzf "$REF" -C "$WORK/ref"
    if [[ -n "$TOL" ]]; then
      python3 "${HERE}/compare_outputs.py" "$WORK/ref" "$WORK" --tol "$TOL" || FAILED=1
    else
      python3 "${HERE}/compare_outputs.py" "$WORK/ref" "$WORK" || FAILED=1
    fi
  fi
  rm -rf "$WORK"
done

if [[ $UPDATE -eq 0 ]]; then
  [[ $FAILED -eq 0 ]] && echo "REGRESSION: OK" || echo "REGRESSION: FAILED"
fi
exit $FAILED
