#!/bin/bash
# 50-repetition checkpoint of the main grid and the NB sensitivity (4000 datasets,
# 40,000 fits). Single-threaded numerics in every fit.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
exec Rscript run.R --arms main,nb --reps 1:50 --workers ${WORKERS:-12} --timeout 600
