# Sequencing data

All fits use `splitsmooth::fit_smoother`; the ChIP-seq preprocessing uses Python
with numpy and pysam. Run the scripts from this directory; `run_all.sh` chains them.

## Files and order of operations

1. `download.sh`: ENCODE GRCh38 filtered alignments (md5 checked against the portal
   metadata in `meta/*.json`), the ENCODE GRCh38 exclusion list ENCFF356LFX and the
   UCSC hg38 `gap` table. Checksums in `meta/download_md5.txt`.
2. `count_bins.py BAM BIN OUT`: filtered 5' read starts per disjoint bin on chr1-22
   (MAPQ >= 30; unmapped, secondary, supplementary, QC-fail and duplicate-flagged
   reads dropped; all four libraries are single-end). Output `counts/<mark>_rep{1,2}.npz`
   and filter tallies in `.json`.
3. `select_units.py MARK BIN`: exclusion mask, window selection on replicate 1 only,
   exposures, one input file per unit in `units/<mark>/` (`y_train`, `y_test`,
   `excluded`), the unit table `units/<mark>_units.csv` and `units/<mark>_selection.json`.
4. `run_real.R --marks h3k27me3,ctcf --scale window`: the ten methods on replicate 1;
   `fits/<unit_id>.rds` keeps the counts, mask, per-method rows and all curves.
5. `score_real.R`: replicate-2 prediction scores and the chromosome bootstrap, written
   to `results/real_unit_scores.csv`, `real_summary.csv` and `real_paired.csv`.
6. GTEx: `gtex_prep.py` (inputs, gene list, exon annotation, zoom range) and
   `gtex_run.R` (fits, `gtex/gtex_fit_table.csv`, quick-look figures).

## Analysis choices

* Files: ENCODE4 ChIP-seq pipeline for both marks and both replicates. CTCF
  ENCSR000EGM, replicate 1 ENCFF172KOJ, replicate 2 ENCFF265ZSP (36 bp single-end);
  H3K27me3 ENCSR000EWB, replicate 1 ENCFF652TXG, replicate 2 ENCFF508LLH (28 bp
  single-end). The H3K27me3 files are flagged by ENCODE for read depth (12.7M and
  21.1M filtered reads), which makes them a sparser count regime; they are used as
  is. Count totals equal the portal's filtered-read totals.
* Bins: 25 bp (CTCF) and 100 bp (H3K27me3). A bin is excluded if it overlaps the
  exclusion list or an assembly gap.
* Windows: 1,024 bins, tiled from each chromosome start; eligible only when no bin is
  excluded. Per mark, 100 windows are chosen uniformly (smallest md5 of
  "chrom:start-end") and 100 from the windows whose replicate-1 count is in the top
  quartile (threshold in the selection JSON), in the same hash order.
* Exposure: replicate count over autosomal non-excluded bins outside every selected
  unit of that mark. Fits use exposure 1; the prediction rescales.
* Prediction for replicate 2: m = s2 A u, with u the fitted curve, s2 the replicate-2
  exposure and A = sum of replicate-1 counts / (s1 sum u) over the window's bins.
* Scores: Poisson deviance per bin over the central 512 bins; the summary's
  predicted/observed total ratio is pooled per method and stratum.
* Bootstrap: 2,000 paired resamples of chromosomes (seed 20261206).
* Method order within a unit is random, seeded by the unit hash.

The selection also lists ten 100,000-bin regions per mark (`units/*region*`). They
enter the exposure calculation but their fits are not part of the paper's analysis.

## GTEx

The 21 processed coverage intervals (GRCh37) come from
https://github.com/DongyueXie/gsmash/tree/main/data/CoverageCounts at commit
0b844a1 and are included in `gtex/raw/` (md5 in `meta/gtex_md5.txt`); the run column
is GTEXAdipose_SRR1069097. Bases absent from the processed matrix are treated as
unobserved, not as zero counts: every method is given the observed bases in genomic
order. Exons come from the Ensembl GRCh37 canonical transcript
(`meta/ensembl37_*.json`); the zoom panel is the exon boundary nearest the interval
midpoint, plus and minus 400 bp. The unidentified chr20 interval is fitted but
reported separately.

## Stored results

`units/`, `fits/` (400 window fits), `results/` and `gtex/fits/` are the outputs
used in the paper; `results/fits_manifest.md5` and `results/gtex_fits_manifest.md5`
are their checksums. To refit, delete the fit files first (finished units are
skipped).
