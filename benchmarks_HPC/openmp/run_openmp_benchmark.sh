#!/usr/bin/env bash

set -euo pipefail

mkdir -p results

export OMP_PROC_BIND=true
export OMP_PLACES=cores

for nt in 1 2 4 8 16 32; do
  echo "========================================"
  echo "Running SIMMSUS OpenMP benchmark"
  echo "OMP_NUM_THREADS = ${nt}"
  echo "========================================"

  export OMP_NUM_THREADS=$nt

  ./simmsus.ex | tee results/log_openmp_${nt}.txt

  echo
done
