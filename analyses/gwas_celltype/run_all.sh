#!/bin/bash
# run after fetch_gwas.py: analysis, decision, figures
set -e
cd "$(dirname "$0")"
PY=${PY:-python3}  # interpreter with requirements.txt installed
$PY test_gw.py
$PY run.py
$PY decide.py
$PY figures.py
echo ALL_DONE
