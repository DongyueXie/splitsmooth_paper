#!/bin/bash
# Real-data pipeline as reported in the paper. Resumable; finished fits are skipped.
# Usage (from realdata/): bash run_all.sh [data|fit|score|gtex|all]   (default all)
#   data   download ENCODE alignments (~3 GB) and annotation, count read starts,
#          select the 1,024-bin windows (writes counts/, units/)
#   fit    ten methods on replicate 1 of the 400 windows (writes fits/)
#   score  held-out replicate-2 scores and chromosome bootstrap (writes results/)
#   gtex   GTEx inputs and fits (writes gtex/inputs, gtex/fits, gtex/gtex_fit_table.csv)
# Set PYTHON to the interpreter with numpy and pysam, WORKERS for parallel fits.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
stage=${1:-all}
if [ "$stage" = data ] || [ "$stage" = all ]; then
  bash download.sh
  mkdir -p counts
  $PY count_bins.py raw/ENCFF172KOJ.bam 25 counts/ctcf_rep1
  $PY count_bins.py raw/ENCFF265ZSP.bam 25 counts/ctcf_rep2
  $PY count_bins.py raw/ENCFF652TXG.bam 100 counts/h3k27me3_rep1
  $PY count_bins.py raw/ENCFF508LLH.bam 100 counts/h3k27me3_rep2
  $PY select_units.py ctcf 25
  $PY select_units.py h3k27me3 100
fi
if [ "$stage" = fit ] || [ "$stage" = all ]; then
  Rscript run_real.R --marks h3k27me3,ctcf --scale window --workers ${WORKERS:-8} --timeout 600
fi
if [ "$stage" = score ] || [ "$stage" = all ]; then
  Rscript score_real.R
fi
if [ "$stage" = gtex ] || [ "$stage" = all ]; then
  $PY gtex_prep.py
  Rscript gtex_run.R --workers ${WORKERS:-4}
fi
echo "done: $stage"
