#!/bin/bash
# One command: bash run_all.sh  (dev + multiome; see PLAN.md). Caches gene matrices in cache/.
set -euo pipefail
cd "$(dirname "$0")"; PY=${PY:-python3}  # interpreter with requirements.txt installed; export OMP_NUM_THREADS=8
$PY test_ga.py
$PY build.py
$PY evaluate.py
$PY decide.py
