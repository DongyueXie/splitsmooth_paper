# Simulation study

All fits go through the `splitsmooth` package (`fit_smoother(y, method)`); no method
code is sourced. Run the scripts from this directory.

* `R/generator.R`: the six test signals, truth exp(b) with b = log max(0.01, C f / max f),
  the Poisson-lognormal generator (Gaussian log residual with variance sigma2) and the
  negative binomial generator (centred log-gamma residual with variance v), and
  `make_dataset(cell)`.
* `R/grid.R`: the three arms and their seeds. Main grid: 72 cells (6 shapes x 3 count
  scales C = 10, 100, 1000 x 4 values of sigma2 = 0, 0.1, 0.5, 1), n = 1024, seeds
  12e6 + 1000 cell + rep. NB arm: 8 cells, seeds 13e6 + ... . Sequence length: 60
  cells (powers of two from 256 to 131,072 and n = 100,000, at C = 10 and
  sigma2 = 0.5; n = 1024 is taken from the main grid), seeds 14e6 + ... .
* `run.R --arms main,nb --reps 1:50 --workers 12 [--timeout 600]`: generates each
  dataset once, fits the ten methods in a per-dataset random order, each in a forked
  child with a time limit, and writes one `results/fits/<dataset_id>.rds` per
  dataset; progress goes to `results/progress.log`. For the length arm
  (`--arms length --reps 1:10`) it runs n by n in the listed order and applies the
  timeout rule: a method that times out on each of the first three datasets at some n
  is not run on the rest of that n or at any larger n (status `not_run`).
* `run_checkpoint.sh`, `run_main.sh`, `run_length.sh`: the three runs behind the
  paper (repetitions 1-50 and 51-100 of the main and NB arms, and the length arm),
  with single-threaded numerics in every fit.
* `aggregate.R [--reps a:b] [--results dir]`: from the fit files to
  `simulation_metrics.csv` (one row per fit), `simulation_summary.csv` (mean RMSE,
  Monte Carlo standard error, MAE, time, status and convergence counts per method and
  cell), `simulation_paired_comparisons.csv` (paired method differences within
  cell), `sigma2_summary.csv`, `length_summary.csv` and `length_rmse_by_shape.csv`,
  plus two quick-look figures.
* `R/load_results.R`: `load_rows()`, `load_fit(id)` and `map_fits(f)` to compute new
  metrics or plots from the stored fit files (see the header of that file).
* `reproduce_one.R [dataset_id]`: regenerates one dataset, refits it and compares
  with the stored rows.

## Stored results

`results/` holds the summaries used by the paper and the per-fit table
`simulation_metrics.csv`. The per-dataset fit files (`results/fits/*.rds`, about
2 GB: counts, true log intensity, per-method rows and every fitted curve to 7
significant figures) are not included; `run.R` regenerates them, and
`results/fits_manifest.csv` lists the original files with their sizes and md5 sums
(fit files store run times, so a rerun gives different checksums even when every
fitted value agrees).

Per-fit times in the main and NB arms were measured with 12 fits in parallel; the
timing comparison reported in the paper uses the length arm, run with 8 workers on
an otherwise idle machine.
