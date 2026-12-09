# Reproduction materials: Smoothing over-dispersed count data via Gaussian splitting

This repository contains the code and stored outputs needed to reproduce the
numerical results in the paper "Smoothing over-dispersed count data via Gaussian
splitting": the scripts that ran the simulation study and the sequencing-data
analyses, and the stored results those scripts produced. The R package
`splitsmooth` is maintained separately at https://github.com/DongyueXie/splitsmooth
(a tarball of `0.1.0` is also included here).

There are two main ways to reproduce the results: a quick installation check that
refits one simulated dataset against the stored results, or a full rerun of the
simulation study and real-data pipelines from scratch.

## Contents

```
README.md                  this file
install_R_packages.R       installs the R packages used (see "Software")
requirements.txt           Python packages for the ChIP-seq preprocessing
splitsmooth_0.1.0.tar.gz   built R package tarball (source at github.com/DongyueXie/splitsmooth, tag v0.1.0)
study/                     simulation study
  R/generator.R            test signals and the Poisson-lognormal / NB generators
  R/grid.R                 the three arms (main, NB, sequence length) and seeds
  R/load_results.R         helpers to reload per-dataset fit files
  run.R                    fits the ten methods to every dataset (resumable)
  run_checkpoint.sh        main + NB arms, repetitions 1-50
  run_main.sh              main + NB arms, repetitions 51-100
  run_length.sh            sequence-length arm, repetitions 1-10
  aggregate.R              per-fit metrics -> summaries used by the paper
  reproduce_one.R          quick check: refit one dataset, compare with stored rows
  results/                 stored summaries (see "Stored results")
realdata/                  ChIP-seq (ENCODE) and RNA-seq coverage (GTEx)
  run_all.sh               the full real-data pipeline, by stage
  download.sh              ENCODE alignments and annotation, md5-checked
  count_bins.py            read starts per bin
  select_units.py          exclusion mask, window selection, held-out counts
  run_real.R               fits the ten methods to replicate 1 of every window
  score_real.R             held-out replicate-2 scores and chromosome bootstrap
  gtex_prep.py, gtex_run.R GTEx inputs and fits
  meta/ annot/ units/ fits/ results/ gtex/   inputs and stored outputs
```

## Software

The results were computed on Linux (Debian 11, x86_64, 16 cores) with R 4.0.4 and
these packages:

| package   | version | source |
|-----------|---------|--------|
| splitsmooth | 0.1.0 | github.com/DongyueXie/splitsmooth (tag v0.1.0; tarball included) |
| smashr    | 1.3-12  | github.com/stephenslab/smashr, commit e06efa41a3a523833fc0ee743a34cb02da0f26a7 |
| ashr      | 2.2-69  | CRAN build |
| mixsqp    | 0.3-54  | CRAN |
| mgcv      | 1.8-41  | CRAN |
| Rcpp      | 1.1.2   | CRAN |
| testthat  | 3.1.0   | CRAN (tests only) |
| ggplot2, patchwork, scales | 3.4.2, 1.1.2, 1.2.1 | CRAN (figures only) |

`install_R_packages.R` installs the CRAN dependencies (with `Rcpp >= 1.1` from
current CRAN, as required by the pinned `smashr` commit), `smashr` from the pinned
commit, and `splitsmooth` from the included tarball (or
`remotes::install_github("DongyueXie/splitsmooth@v0.1.0")`):

```bash
Rscript install_R_packages.R ~/R/splitsmooth-lib
export R_LIBS=~/R/splitsmooth-lib
```

All scripts load packages from the default library path, so setting `R_LIBS` (or
installing into the default library) is all that is needed. On R >= 4.1 current
CRAN versions also work; competitor results (SMASH-Poisson in particular) can then
differ in the last digits.

The ChIP-seq preprocessing uses Python 3.10 with numpy 1.26.4 and
pysam 0.24.1 (`pip install -r requirements.txt`).

## Quick check: verify an installation

```bash
cd study && Rscript reproduce_one.R
```

This regenerates one simulated dataset from its seed, fits all ten methods and
compares each RMSE with the stored row in `study/results/simulation_metrics.csv`
(about half a minute). Another dataset can be named, e.g.
`Rscript reproduce_one.R nb_c003_r017`. With the software above every method
agrees with the stored value to a relative difference below 1e-9 (the splitting
methods to machine precision); a different BLAS, compiler or package version shows
up as larger differences.

## Rerun everything

Every fit runs single-threaded (`OMP_NUM_THREADS=1`) in a forked child with a time
limit, so that the recorded times are comparable; the scripts run several fits in
parallel (`WORKERS`). Runs are resumable: a dataset or window whose output file
exists is skipped. Times below are wall-clock on the 16-core machine.

### Simulation study

```bash
cd study
bash run_checkpoint.sh         # main + NB, reps 1-50   (4,000 datasets, ~3.7 h with 12 workers)
bash run_main.sh               # main + NB, reps 51-100 (4,000 datasets, ~3.6 h with 12 workers)
bash run_length.sh             # length arm, reps 1-10  (600 datasets, ~20 h with 8 workers)
Rscript aggregate.R            # summaries in results/
```

Each dataset is stored as `results/fits/<dataset_id>.rds` (design row, counts, true
log intensity, per-method rows and every fitted curve); the full set is about 2 GB
and is not included here. `aggregate.R` rebuilds every CSV in `results/` from those
files, and `R/load_results.R` reloads them for new metrics or plots. Seeds are
fixed by the design (`R/grid.R`), so the data are regenerated exactly; fitted
values are deterministic given the software, while recorded times depend on the
machine. Timings in the paper's length table come from the length arm run with 8
workers on an otherwise quiet machine.

### Sequencing data

```bash
cd realdata
bash run_all.sh                # or one stage: data | fit | score | gtex
```

`data` downloads the four ENCODE alignments (about 3 GB; md5 checked against the
portal metadata in `meta/`), the ENCODE exclusion list and the UCSC hg38 gap table,
counts read starts per bin (25 bp for CTCF, 100 bp for H3K27me3) and selects the
windows. `fit` fits the ten methods to replicate 1 of the 400 windows (4,000 fits,
about 75 min with 8 workers). `score` computes the held-out replicate-2 deviance and
the chromosome bootstrap. `gtex` prepares and fits the 21 GTEx coverage intervals.

The archive already contains the selected windows (`units/`), the window fits
(`fits/`) and the GTEx fits (`gtex/fits/`), so `score` and the paper can be rerun
without the download. To refit, delete `fits/*.rds` or `gtex/fits/*.rds` first;
`results/*manifest.md5` record checksums of the fit files used in the paper. The
selection also lists 100,000-bin regions (`units/*region*`); their fits are not
part of the paper's analysis, and `run_real.R --scale region --timeout 3600` runs
them.

## Data sources

ChIP-seq: ENCODE, GRCh38, ENCODE4 pipeline filtered alignments. CTCF experiment
ENCSR000EGM (replicate 1 ENCFF172KOJ, replicate 2 ENCFF265ZSP); H3K27me3 experiment
ENCSR000EWB (replicate 1 ENCFF652TXG, replicate 2 ENCFF508LLH). Exclusion list
ENCFF356LFX; assembly gaps from the UCSC hg38 `gap` table. Checksums in
`realdata/meta/download_md5.txt`.

GTEx: 21 processed base-level coverage intervals (GRCh37) from
https://github.com/DongyueXie/gsmash/tree/main/data/CoverageCounts at commit
0b844a1, run column GTEXAdipose_SRR1069097. The raw files are included in
`realdata/gtex/raw/` (checksums in `realdata/meta/gtex_md5.txt`); exon coordinates
are from Ensembl GRCh37 (`realdata/meta/ensembl37_*.json`).
