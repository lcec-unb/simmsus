#!/usr/bin/env bash

set -euo pipefail

mkdir -p logs

echo "========================================"
echo "SIMMSUS OpenACC Benchmark"
echo "========================================"

date

nvidia-smi

/usr/bin/time -v ./simmsus.ex \
  2>&1 | tee logs/openacc_benchmark.log

echo
echo "========================================"
echo "Benchmark finalizado"
echo "========================================"
