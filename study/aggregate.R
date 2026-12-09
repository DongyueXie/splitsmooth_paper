# Aggregate study fits (results/fits/*.rds) into the planned result files:
#   results/simulation_metrics.csv           one row per attempted fit
#   results/simulation_summary.csv           one row per method x cell
#   results/simulation_paired_comparisons.csv method pairs within cell (shared finite datasets)
#   results/sigma2_summary.csv               true vs estimated sigma2 (splitting, lik_exp)
#   results/figure1_accuracy_runtime.{pdf,png} n=1024, C=10, sigma2=0.5, six shape panels
# Usage: Rscript aggregate.R [--reps 1:50] [--results dir]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- commandArgs(TRUE); i <- match("--reps", args)
reps <- if (is.na(i)) NULL else eval(parse(text = args[i + 1L]))
j <- match("--results", args)
res_dir <- if (is.na(j)) file.path(here, "results") else args[j + 1L]
files <- list.files(file.path(res_dir, "fits"), pattern = "\\.rds$", full.names = TRUE)
rows <- do.call(rbind, lapply(files, function(f) readRDS(f)$rows))
if (!is.null(reps)) rows <- rows[rows$rep %in% reps, ]
methods <- c("split_haar_split", "split_haar_collapsed", "split_sym8_split", "split_sym8_collapsed",
             "smash", "vst", "lik_exp", "two_step", "nb_gam", "adaptive_nb_gam")
rows$method <- factor(rows$method, methods)
out <- function(x, f) write.csv(x, file.path(res_dir, f), row.names = FALSE)
out(rows, "simulation_metrics.csv")

key <- c("arm", "generator", "shape", "n", "C", "noise")
mcse <- function(x) sd(x)/sqrt(length(x))
summ <- do.call(rbind, lapply(split(rows, c(rows[key], list(rows$method)), drop = TRUE), function(g) {
  ok <- g$status == "ok" & is.finite(g$rmse)
  data.frame(g[1, key], method = g$method[1], requested = nrow(g), finite = sum(ok),
             errors = sum(g$status == "error"), timeouts = sum(g$status == "timeout"),
             not_run = sum(g$status == "not_run"),
             rmse = mean(g$rmse[ok]), rmse_mcse = mcse(g$rmse[ok]),
             rmse_lo = mean(g$rmse[ok]) - 1.96*mcse(g$rmse[ok]),
             rmse_hi = mean(g$rmse[ok]) + 1.96*mcse(g$rmse[ok]),
             mae = mean(g$mae[ok]), mae_mcse = mcse(g$mae[ok]),
             seconds = mean(g$seconds, na.rm = TRUE), cpu_seconds = mean(g$cpu_seconds, na.rm = TRUE),
             converged = sum(g$converged %in% TRUE), cap_hits = sum(g$cap_hit %in% TRUE),
             iterations = mean(g$iterations, na.rm = TRUE),
             worst_relative_drop = suppressWarnings(min(g$worst_relative_drop, na.rm = TRUE)),
             sigma2_hat = mean(g$sigma2_hat, na.rm = TRUE), stringsAsFactors = FALSE)
}))
summ <- summ[order(summ$arm, match(summ$shape, c("sblocks","cblocks","heavi","angles","bursts","spike")),
                   summ$C, summ$noise, summ$method), ]
summ$worst_relative_drop[!is.finite(summ$worst_relative_drop)] <- NA
summ$sigma2_hat[is.nan(summ$sigma2_hat)] <- NA
out(summ, "simulation_summary.csv")

# Paired differences (method A - method B) on shared finite datasets, within cell.
split_m <- methods[1:4]; comp_m <- methods[5:10]
pairs <- rbind(expand.grid(a = comp_m, b = split_m, stringsAsFactors = FALSE),
               data.frame(a = c("split_sym8_split", "split_sym8_collapsed", "split_haar_collapsed",
                                "split_sym8_collapsed"),
                          b = c("split_haar_split", "split_haar_collapsed", "split_haar_split",
                                "split_sym8_split")))
cells <- split(rows, rows[key], drop = TRUE)
paired <- do.call(rbind, lapply(cells, function(g) {
  w <- tapply(ifelse(g$status == "ok", g$rmse, NA), list(g$dataset_id, g$method), mean)
  do.call(rbind, lapply(seq_len(nrow(pairs)), function(k) {
    a <- pairs$a[k]; b <- pairs$b[k]
    if (!all(c(a, b) %in% colnames(w))) return(NULL)
    d <- w[, a] - w[, b]; d <- d[is.finite(d)]
    data.frame(g[1, key], method_a = a, method_b = b, shared = length(d), mean_diff = mean(d),
               mcse = mcse(d), lo = mean(d) - 1.96*mcse(d), hi = mean(d) + 1.96*mcse(d),
               a_better = sum(d < 0), stringsAsFactors = FALSE)
  }))
}))
out(paired, "simulation_paired_comparisons.csv")

# sigma2: true vs estimated (PLN cells; NB "true" is the log-residual variance v).
s2 <- rows[rows$method %in% c(split_m, "lik_exp") & rows$status == "ok", ]
s2sum <- do.call(rbind, lapply(split(s2, c(s2[key], list(s2$method)), drop = TRUE), function(g)
  data.frame(g[1, key], method = g$method[1], n_fits = nrow(g), true = g$noise[1],
             mean_hat = mean(g$sigma2_hat), bias = mean(g$sigma2_hat - g$noise[1]),
             rmse = sqrt(mean((g$sigma2_hat - g$noise[1])^2)),
             at_floor = sum(g$sigma2_hat <= 1e-8), stringsAsFactors = FALSE)))
out(s2sum, "sigma2_summary.csv")

# Figure 1: accuracy vs runtime, n=1024, C=10, sigma2=0.5, six panels.
f1 <- summ[summ$arm == "main" & summ$C == 10 & summ$noise == 0.5, ]
for (dev in c("pdf", "png")) if (nrow(f1)) {
  if (dev == "pdf") pdf(file.path(res_dir, "figure1_accuracy_runtime.pdf"), width = 11, height = 7)
  else png(file.path(res_dir, "figure1_accuracy_runtime.png"), width = 11, height = 7, units = "in", res = 110)
  op <- par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), oma = c(5, 0, 0, 0))
  col <- c("#1b9e77", "#0b6e4f", "#d95f02", "#a6400a", "#7570b3", "#e7298a", "#66a61e",
           "#e6ab02", "#00a0c6", "#222222"); names(col) <- methods
  pch <- c(16, 17, 16, 17, 15, 15, 15, 15, 18, 18); names(pch) <- methods
  for (sh in c("sblocks", "cblocks", "heavi", "angles", "bursts", "spike")) {
    g <- f1[f1$shape == sh, ]
    if (!nrow(g)) next
    plot(g$seconds, g$rmse, log = "x", col = col[as.character(g$method)], pch = pch[as.character(g$method)],
         cex = 1.4, xlab = "mean full-fit time (s)", ylab = "mean RMSE", main = sh,
         ylim = range(c(g$rmse_lo, g$rmse_hi), na.rm = TRUE))
    segments(g$seconds, g$rmse_lo, g$seconds, g$rmse_hi, col = col[as.character(g$method)])
  }
  par(op); par(fig = c(0, 1, 0, 0.07), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
  legend("center", legend = methods, col = col, pch = pch, ncol = 5, bty = "n", cex = 0.9)
  dev.off()
}
# Sequence-length arm: n = 1024 reuses main-grid reps 1-10 at C = 10, sigma2 = 0.5.
len <- rows[rows$arm == "length" | (rows$arm == "main" & rows$C == 10 & rows$noise == 0.5 & rows$rep <= 10), ]
if (any(rows$arm == "length")) {
  len_sum <- do.call(rbind, lapply(split(len, list(len$n, len$method), drop = TRUE), function(g) {
    ok <- g$status == "ok" & is.finite(g$rmse)
    data.frame(n = g$n[1], method = g$method[1], requested = nrow(g), finite = sum(ok),
               errors = sum(g$status == "error"), timeouts = sum(g$status == "timeout"),
               not_run = sum(g$status == "not_run"),
               seconds = if (any(g$status != "not_run")) mean(g$seconds[g$status != "not_run"]) else NA,
               rmse = if (any(ok)) mean(g$rmse[ok]) else NA, rmse_mcse = if (sum(ok) > 1) mcse(g$rmse[ok]) else NA,
               converged = sum(g$converged %in% TRUE), cap_hits = sum(g$cap_hit %in% TRUE),
               iterations = mean(g$iterations, na.rm = TRUE), stringsAsFactors = FALSE)
  }))
  len_sum <- len_sum[order(len_sum$method, len_sum$n), ]
  out(len_sum, "length_summary.csv")
  ls_by_shape <- aggregate(rmse ~ n + shape + method, len[len$status == "ok", ], mean)
  out(ls_by_shape, "length_rmse_by_shape.csv")
  col2 <- c("#1b9e77", "#0b6e4f", "#d95f02", "#a6400a", "#7570b3", "#e7298a", "#66a61e",
            "#e6ab02", "#00a0c6", "#222222"); names(col2) <- methods
  for (dev in c("pdf", "png")) {
    if (dev == "pdf") pdf(file.path(res_dir, "figure2_length.pdf"), width = 11, height = 5)
    else png(file.path(res_dir, "figure2_length.png"), width = 11, height = 5, units = "in", res = 110)
    op <- par(mfrow = c(1, 2), mar = c(4, 4.5, 2.5, 1), oma = c(4, 0, 0, 0))
    ns <- sort(unique(len_sum$n))
    for (what in c("seconds", "rmse")) {
      v <- len_sum[[what]]
      plot(NA, xlim = range(ns), ylim = range(v[is.finite(v) & v > 0]), log = "xy", xlab = "n",
           ylab = if (what == "seconds") "mean full-fit time (s)" else "mean RMSE",
           main = if (what == "seconds") "Time (timeouts at elapsed time)" else "Accuracy (finite fits only)")
      for (m in methods) { g <- len_sum[len_sum$method == m & is.finite(len_sum[[what]]), ]
        lines(g$n, g[[what]], col = col2[m], type = "b", cex = 0.8,
              pch = ifelse(g$finite < g$requested, 1, 16)) }  # open = incomplete (timeouts/not run)
      if (what == "seconds") abline(h = 600, lty = 3)
    }
    par(op); par(fig = c(0, 1, 0, 0.12), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
    legend("center", legend = c(methods, "incomplete (open)"), col = c(col2, "grey40"), lwd = c(rep(2, 10), NA),
           pch = c(rep(NA, 10), 1), ncol = 6, bty = "n", cex = 0.8)
    dev.off()
  }
}
cat(sprintf("%d fits from %d datasets; statuses: %s\n", nrow(rows), length(unique(rows$dataset_id)),
            paste(names(table(rows$status)), table(rows$status), collapse = ", ")))
