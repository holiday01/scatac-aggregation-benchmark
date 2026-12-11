#!/bin/bash
# One command: bash run_all.sh   (dev data only; see PLAN.md)
set -euo pipefail
cd "$(dirname "$0")"; PY=${PY:-python3}  # interpreter with requirements.txt installed; export OMP_NUM_THREADS=4
$PY test_common.py
$PY 01a_alpha_crosscell.py
$PY 01b_thinning.py --workers 8
$PY 02_simulate.py
$PY 03_compare_dev.py
$PY 04_decide.py
