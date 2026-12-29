#!/usr/bin/env bash
# Runs all the sweeps of this campaign, one after the other, on the GPU.
#
#   ./run_all.sh start     starts (or resumes) in the background
#   ./run_all.sh status    shows what is done and what is running
#
# It can be started again at any time, for example after a power cut: finished
# simulations are skipped, and an interrupted one starts again from t = 0.
# It keeps running after the terminal is closed. Messages go to sweep_bin/all.log.
#
# Executables: sweep_bin/simmsus_B16.ex (tag ablation-B16) and
# sweep_bin/simmsus_B17.ex (tag ablation-B17, Brownian noise corrected for the
# hydrodynamic interactions); sweep_bin/simmsus_B17_ov020.ex and _ov005.ex are
# ablation-B17 with target_overlap = 0.2 and 0.05 in src/time_step.f90.

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
SELF="$PWD/$(basename "${BASH_SOURCE[0]}")"
LOG=sweep_bin/all.log
ALL="1.0 5.0 3.2222 1.8889 4.1111 2.3333 4.5556 1.4444 3.6667 2.7778"
FRACTIONS="0.15 0.30 0.05 0.20 0.10 0.25"
# alpha = 5 at lambda = 3, phi = 0.15 is the case phi_0.1500 of the sweeps in phi
ALPHAS="15 1 7 2 10 3"

# name | executable | hydrodynamic interactions | lambdas | phis | N | realizations | at a time
# [| alphas (sweep in the Langevin parameter; without it, alpha of simconfig.dat)
#  | sweep whose time steps are used, divided by the last field (DT_FROM and
#    SUBSTEPS of run.sh; without them, automatic time step) | substeps]
STAGES=(
  "sweep_lambda_B16_hi|B16|TRUE|$ALL|0.15|128|50|3"
  "sweep_lambda_B16_nohi|B16|FALSE|$ALL|0.15|128|50|3"
  "sweep_lambda_B17_hi|B17|TRUE|$ALL|0.15|128|50|3"
  "sweep_phi_B17_hi|B17|TRUE|3|$FRACTIONS|128|50|3"
  "sweep_phi_B17_nohi|B17|FALSE|3|$FRACTIONS|128|50|3"
  "sweep_lambda_B17_hi_N500|B17|TRUE|5.0|0.15|500|10|1"
  "sweep_lambda_B17_nohi_N500|B17|FALSE|5.0|0.15|500|10|1"
  "sweep_alpha_B17_nohi|B17|FALSE|3|0.15|128|50|3|$ALPHAS"
  "sweep_alpha_B17_hi|B17|TRUE|3|0.15|128|50|3|$ALPHAS"
  # lambda = 3 at phi = 0.30 with HI is the case phi_0.3000 of sweep_phi_B17_hi
  "sweep_lambda_B17_hi_phi030|B17|TRUE|1.0 5.0 3.2222 1.8889 4.1111 2.3333|0.30|128|50|3"
  # Contact: B17 with an expected overlap of 0.2 (soft) and 0.05 (stiff) radius
  # instead of 0.1 (target_overlap, src/time_step.f90), against sweep_lambda_B16_nohi
  "sweep_contact_soft_B17_nohi|B17_ov020|FALSE|1.0 5.0 3.2222 1.8889 4.1111|0.15|128|50|3||sweep_lambda_B16_nohi|1"
  "sweep_contact_stiff_B17_nohi|B17_ov005|FALSE|5.0 3.2222 4.1111|0.15|128|50|3||sweep_lambda_B16_nohi|4"
)

status () {
  local s name exe hi lambdas phis n r jobs alphas dt_from substeps total done
  date
  for s in "${STAGES[@]}"; do
    IFS='|' read -r name exe hi lambdas phis n r jobs alphas dt_from substeps <<< "$s"
    total=$(( $(wc -w <<< "$lambdas") * $(wc -w <<< "$phis") * $(wc -w <<< "${alphas:-x}") ))
    done=$(ls "$name"/*/finished 2>/dev/null | wc -l)
    printf '%-28s %2d of %2d finished\n' "$name" "$done" "$total"
  done
  echo "running now:"
  local p d t
  for p in $(pgrep -x "simmsus.*"); do
    d=$(readlink "/proc/$p/cwd")
    t=$(tail -n 60 "$d/nematic_tensor.plt" 2>/dev/null | awk 'NF >= 8 {t = $1} END {printf "%.1f", t}')
    echo "  ${d#"$PWD"/}   t = $t of $(awk -F': ' '/SIMULATION TIME/ {print $2 + 0}' "$d/simconfig.dat")"
  done
  if flock -n sweep_bin/lock true; then
    echo "run_all.sh is NOT running (start it with: ./run_all.sh start)"
  else
    echo "run_all.sh is running"
  fi
}

run_all () {
  exec 9> sweep_bin/lock
  flock -n 9 || { echo "run_all.sh is already running"; exit 1; }
  echo "$(date): start"
  # Simulations started before by run.sh: wait for them
  while pgrep -f "^bash \./run\.sh sweep_" > /dev/null; do sleep 60; done
  if ! nvidia-smi > /dev/null 2>&1; then
    echo "$(date): ERROR: the graphics card does not answer (nvidia-smi)"; exit 1
  fi

  local s name exe hi lambdas phis n r jobs alphas dt_from substeps failed=0
  for s in "${STAGES[@]}"; do
    IFS='|' read -r name exe hi lambdas phis n r jobs alphas dt_from substeps <<< "$s"
    if [[ ! -x sweep_bin/simmsus_$exe.ex ]]; then
      echo "$(date): ERROR: sweep_bin/simmsus_$exe.ex not found, stopped before $name"; exit 1
    fi
    echo "$(date): $name"
    SIMMSUS_EXE="$PWD/sweep_bin/simmsus_$exe.ex" MODE=OPENACC JOBS="$jobs" HI="$hi" \
      LAMBDAS="$lambdas" PHIS="$phis" ALPHAS="$alphas" N="$n" REALIZATIONS="$r" \
      DT_FROM="$dt_from" SUBSTEPS="${substeps:-1}" ./run.sh "$name" 9>&- || failed=1
    python3 -B analyze_relaxation.py "$name" 9>&- || failed=1
  done
  echo "$(date): end"
  (( failed )) && echo "WARNING: something failed, see the messages above and run ./run_all.sh start again"
}

case "${1:-}" in
  start)
    mkdir -p sweep_bin
    if ! flock -n sweep_bin/lock true; then echo "already running"; exit 0; fi
    setsid nohup "$SELF" run >> "$LOG" 2>&1 < /dev/null &
    sleep 2; tail -n 3 "$LOG" ;;
  run)    run_all ;;
  status) status ;;
  *)      sed -n '2,14p' "$SELF" ;;
esac
