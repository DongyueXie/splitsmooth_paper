# Level 2 check: regenerate one simulated dataset from its seed, fit the eight methods
# and compare each RMSE with the stored row in results/simulation_metrics.csv.
# Usage (from study/): Rscript reproduce_one.R [dataset_id]   (default main_c015_r001)
suppressMessages({ library(splitsmooth); loadNamespace("smashr"); loadNamespace("ashr"); invisible(loadNamespace("mgcv")) })
source("R/generator.R"); source("R/grid.R")
args <- commandArgs(TRUE)
id <- if (length(args)) args[1] else "main_c015_r001"
arm <- sub("_c\\d+_r\\d+$", "", id); rep <- as.integer(sub(".*_r", "", id))
cell <- datasets(arm, rep); cell <- cell[cell$dataset_id == id, ]
stopifnot(nrow(cell) == 1L)
stored <- read.csv("results/simulation_metrics.csv", stringsAsFactors = FALSE)
stored <- stored[stored$dataset_id == id, ]
d <- make_dataset(cell)
cat(sprintf("%s: %s, n = %d, C = %g, %s noise %g, seed %d\n", id, cell$shape, cell$n, cell$C,
            cell$generator, cell$noise, cell$seed))
methods <- setdiff(smoother_methods(), c("split_haar_collapsed", "split_sym8_collapsed"))
out <- do.call(rbind, lapply(methods, function(m) {
  a <- list(y = d$y, method = m)
  if (m %in% c("nb_gam", "adaptive_nb_gam")) a$seed <- cell$seed
  r <- do.call(fit_smoother, a)
  rmse <- if (identical(r$status, "ok")) sqrt(mean((r$fitted - d$truth)^2)) else NA_real_
  s <- stored$rmse[stored$method == m]
  data.frame(method = m, rmse_now = rmse, rmse_stored = s, rel_diff = abs(rmse - s)/s,
             seconds = r$seconds)
}))
print(format(out, digits = 6), row.names = FALSE)
cat(sprintf("largest relative difference: %.2g\n", max(out$rel_diff, na.rm = TRUE)))
