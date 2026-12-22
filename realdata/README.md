# Sequencing data

All fits use `splitsmooth::fit_smoother`; the ChIP-seq preprocessing uses Python
with numpy and pysam. Run the scripts from this directory; `run_all.sh` chains them.

## Files and order of operations

1. `download.sh`: ENCODE GRCh38 filtered replicate-1 alignments (md5 checked
   against portal metadata in `meta/*.json`), the ENCODE GRCh38 exclusion list
   ENCFF356LFX, and the UCSC hg38 `gap` table.
2. `count_bins.py BAM BIN OUT`: filtered 5' read starts per disjoint bin on chr1-22
   (MAPQ >= 30; unmapped, secondary, supplementary, QC-fail and duplicate-flagged
   reads dropped; single-end).
3. `select_units.py MARK BIN`: exclusion mask and top-quartile window selection,
   writing unit inputs in `units/<mark>/`, `units/<mark>_units.csv`, and
   `units/<mark>_selection.json`.
4. `run_real.R --marks h3k27me3,ctcf --scale window --units ...`: fits the eight
   methods to the two representative ChIP-seq windows used in the paper; outputs
   are saved in `fits/<unit_id>.rds`.
5. GTEx: `gtex_prep.py` (inputs, gene list, exon annotation, zoom range) and
   `gtex_run.R --genes EEF2,FTH1,FTL` (fits in `gtex/fits/` and
   `gtex/gtex_fit_table.csv`).

## Stored results

This directory stores only the inputs and fitted outputs reported in the paper:

* **ChIP-seq (ENCODE K562, replicate 1, 8 methods):**
  - `h3k27me3_window_top_quartile_chr19_31334400` (100-bp bins, ENCFF652TXG, 12.7M filtered reads)
  - `ctcf_window_top_quartile_chr3_186803200` (25-bp bins, ENCFF172KOJ, 23.3M filtered reads)
* **GTEx RNA-seq coverage (adipose tissue, run `GTEXAdipose_SRR1069097`, GRCh37, 8 methods):**
  - `EEF2` (chr19, 15 exons, 9,376 observed bases)
  - `FTH1` (chr11, 4 exons, 3,376 bases)
  - `FTL` (chr19, 4 exons, 1,571 bases)

Checksums of the stored `.rds` fit files are in `results/fits_manifest.md5` and
`results/gtex_fits_manifest.md5`. To refit, delete the `.rds` files first
(finished units are skipped).
