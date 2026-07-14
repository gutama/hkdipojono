#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1}
WORKERS=${WORKERS:-8}
python pra_experiments.py --stage hva
python pra_experiments.py --stage adapt
python pra_experiments.py --stage shots --workers "$WORKERS"
python pra_experiments.py --stage figures
