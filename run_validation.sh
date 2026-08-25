#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1}
python ga_qc_operator_improved.py
python msta_bridge.py
python msta_dirac.py
python msta_pool_study.py
python vqe_tfim_rotor_better.py
python adapt_vqe_noisy_better_v2.py --seeds 3
python review_noisy_better.py
