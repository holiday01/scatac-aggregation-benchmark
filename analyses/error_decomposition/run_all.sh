#!/bin/bash
# One command: bash run_all.sh  (dev + multiome; see PLAN.md)
set -euo pipefail
cd "$(dirname "$0")"; PY=${PY:-python3}  # interpreter with requirements.txt installed; export OMP_NUM_THREADS=8
$PY test_ed.py
$PY decompose.py
$PY decide.py
