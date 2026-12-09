#!/bin/bash
# Main grid + NB sensitivity for a range of repetitions (default 51:100).
# Single-threaded numerics in every fit. Resumable: finished datasets are skipped.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
exec Rscript run.R --arms main,nb --reps ${REPS:-51:100} --workers ${WORKERS:-12} --timeout 600
