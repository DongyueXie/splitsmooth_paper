#!/bin/bash
# Sequence-length arm (60 cells x 10 reps; n = 1024 reuses the main grid), with the
# design's timeout rule. Waits until no main/NB runner is active so timings are
# not taken on a saturated machine. Single-threaded numerics in every fit.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
while pgrep -f -- "--file=run.R --args --arms main" > /dev/null; do sleep 60; done
exec Rscript run.R --arms length --reps 1:10 --workers ${WORKERS:-8} --timeout 600
