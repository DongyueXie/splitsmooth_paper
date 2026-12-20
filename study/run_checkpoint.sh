#!/bin/bash
# 50-repetition checkpoint of the main grid (3,600 datasets, 28,800 fits).
# Single-threaded numerics in every fit.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
exec Rscript run.R --arms main --reps 1:50 --workers ${WORKERS:-12} --timeout 600
