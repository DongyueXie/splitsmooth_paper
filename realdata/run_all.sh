#!/bin/bash
# Real-data pipeline as reported in the paper. Resumable; finished fits are skipped.
# Usage (from realdata/): bash run_all.sh [data|fit|gtex|all]   (default all)
#   data   download ENCODE replicate-1 alignments and annotation, count read starts,
#          select the representative 1,024-bin windows (writes counts/, units/)
#   fit    eight methods on the two representative ChIP-seq windows (writes fits/)
#   gtex   GTEx inputs and fits for EEF2, FTH1, and FTL (writes gtex/inputs, gtex/fits, gtex/gtex_fit_table.csv)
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
  $PY count_bins.py raw/ENCFF652TXG.bam 100 counts/h3k27me3_rep1
  $PY select_units.py ctcf 25
  $PY select_units.py h3k27me3 100
fi
if [ "$stage" = fit ] || [ "$stage" = all ]; then
  Rscript run_real.R --marks h3k27me3,ctcf --scale window \
    --units h3k27me3_window_top_quartile_chr19_31334400,ctcf_window_top_quartile_chr3_186803200 \
    --workers ${WORKERS:-8} --timeout 600
fi
if [ "$stage" = gtex ] || [ "$stage" = all ]; then
  $PY gtex_prep.py
  Rscript gtex_run.R --genes EEF2,FTH1,FTL --workers ${WORKERS:-4}
fi
echo "done: $stage"
