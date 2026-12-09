# Load stored simulation output for re-analysis (new metrics, new plots).
#
# Every dataset is stored once as results/fits/<dataset_id>.rds, a list with
#   cell          design row (arm, generator, cell, rep, seed, shape, n, C, noise, ...)
#   data          y (counts), b (true log intensity; truth = exp(b)), eps (residual, 7 s.f.),
#                 theta (NB size; NA for PLN)
#   rows          one row per method: status, error, rmse, mae, seconds, cpu_seconds,
#                 sigma2_hat, converged, iterations, cap_hit, elbo, worst_relative_drop,
#                 negative_fraction, theta, basis_K, basis_cap_flag, order
#   curves        n x 10 matrix of fitted intensities (7 s.f.), one column per method,
#                 NA where the fit failed, timed out or was not run
#   method_order, r_version, rng, splitsmooth (package version)
# The dataset can also be regenerated exactly with make_dataset(cell).
#
#   source("R/load_results.R")
#   rows <- load_rows()                                  # all per-fit rows
#   x <- load_fit("main_c001_r001"); x$truth; x$curves   # one dataset
#   d <- map_fits(function(x) colMeans(abs(log(x$curves) - log(x$truth))), arm = "main")
study_dir <- if (exists("study_dir")) study_dir else normalizePath(".")  # source() from study/
fit_files <- function(arm = NULL, dir = file.path(study_dir, "results/fits")) {
  f <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
  if (!is.null(arm)) f <- f[sub("_c\\d+_r\\d+\\.rds$", "", basename(f)) %in% arm]
  f
}
load_fit <- function(id, dir = file.path(study_dir, "results/fits")) {
  x <- readRDS(file.path(dir, paste0(id, ".rds"))); x$truth <- exp(x$data$b); x
}
load_rows <- function(arm = NULL, ...) do.call(rbind, lapply(fit_files(arm, ...), function(f) readRDS(f)$rows))
# Apply f(x) to every stored dataset (x as from load_fit) and bind the results with
# the design columns; f may return a named vector (one row) or a data frame.
map_fits <- function(f, arm = NULL, cores = 1L, ...) {
  files <- fit_files(arm, ...)
  out <- parallel::mclapply(files, function(p) {
    x <- readRDS(p); x$truth <- exp(x$data$b); r <- f(x)
    r <- if (is.data.frame(r)) r else as.data.frame(as.list(r))
    cbind(x$cell[rep(1, nrow(r)), c("dataset_id", "arm", "generator", "cell", "rep", "shape", "n", "C", "noise")],
          r, row.names = NULL)
  }, mc.cores = cores)
  do.call(rbind, out)
}
