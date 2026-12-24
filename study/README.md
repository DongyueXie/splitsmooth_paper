# Simulation study

All fits go through the `splitsmooth` package (`fit_smoother(y, method)`); no method
code is sourced. Run the scripts from this directory.

* `R/generator.R`: the six test signals, truth exp(b) with b = log max(0.01, C f / max f),
  the Poisson-lognormal generator (Gaussian log residual with variance sigma2), and
  `make_dataset(cell)`.
* `R/grid.R`: the two arms and their seeds. Main grid: 72 cells (6 shapes x 3 count
  scales C = 10, 100, 1000 x 4 values of sigma2 = 0, 0.1, 0.5, 1), n = 1024, seeds
  12e6 + 1000 cell + rep. Sequence length: 60
  cells (powers of two from 256 to 131,072 and n = 100,000, at C = 10 and
  sigma2 = 0.5; n = 1024 is taken from the main grid), seeds 14e6 + ... .
* `run.R --arms main --reps 1:50 --workers 12 [--timeout 600]`: generates each
  dataset once, fits the eight methods in a per-dataset random order, each in a forked
  child with a time limit, and writes one `results/fits/<dataset_id>.rds` per
  dataset; progress goes to `results/progress.log`. For the length arm
  (`--arms length --reps 1:10`) it runs n by n in the listed order and applies the
  timeout rule: a method that times out on each of the first three datasets at some n
  is not run on the rest of that n or at any larger n (status `not_run`).
* `run_checkpoint.sh`, `run_main.sh`, `run_length.sh`: the three runs behind the
  paper (repetitions 1-50 and 51-100 of the main arm, and the length arm),
  with single-threaded numerics in every fit.
* `aggregate.R [--reps a:b] [--results dir]`: from the fit files to
  `simulation_metrics.csv` (one row per fit), `simulation_summary.csv` (mean RMSE,
  Monte Carlo standard error, MAE, time, status and convergence counts per method and
  cell), `simulation_paired_comparisons.csv` (paired method differences within
  cell), `sigma2_summary.csv`, `length_summary.csv` and `length_rmse_by_shape.csv`,
  plus two quick-look figures.
* `R/load_results.R`: `load_rows()`, `load_fit(id)` and `map_fits(f)` to compute new
  metrics or plots from the stored fit files (see the header of that file).
* `reproduce_one.R [dataset_id]`: regenerates one dataset, fits all eight methods,
  and compares with `results/simulation_metrics.csv` if present locally.

## Generated outputs

Running `run.R` writes per-dataset fit files to `results/fits/<dataset_id>.rds`
(about 2 GB for the full study), and `aggregate.R` builds the summary CSVs in
`results/`. Generated files in `results/` are gitignored and not committed to
the repository.

Per-fit times in the main arm were measured with 12 fits in parallel; the
timing comparison reported in the paper uses the length arm, run with 8 workers on
an otherwise idle machine.
