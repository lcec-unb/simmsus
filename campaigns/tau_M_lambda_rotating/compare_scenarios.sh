#!/usr/bin/env bash
# Copies the relaxation tables of the lambda sweeps to results/ and draws the
# comparison between the scenarios: without hydrodynamic interactions (B16),
# with them and the old Brownian noise (B16), and with them and the noise that
# satisfies the fluctuation-dissipation theorem (B17). Then the same for the
# sweeps in the volume fraction at lambda = 3, with and without HI (B17).
# Run analyze_relaxation.py on each sweep first.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p results
for s in B16_nohi B16_hi B17_hi; do
  d="sweep_lambda_$s/analysis"
  [[ -f "$d/relaxation.dat" ]] || { echo "missing $d/relaxation.dat"; exit 1; }
  cp "$d/relaxation.dat" "results/relaxation_lambda_$s.dat"
  cp "$d/components.dat" "results/components_lambda_$s.dat"
done
LC_ALL=C.UTF-8 gnuplot plot_scenarios.gnu
for s in B17_nohi B17_hi; do
  d="sweep_phi_$s/analysis"
  [[ -f "$d/relaxation.dat" ]] || { echo "missing $d/relaxation.dat"; exit 1; }
  cp "$d/relaxation.dat" "results/relaxation_phi_$s.dat"
  cp "$d/components.dat" "results/components_phi_$s.dat"
done
LC_ALL=C.UTF-8 gnuplot plot_phi.gnu
ls results
