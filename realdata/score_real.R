# Score held-out replicate-2 prediction for every fitted ChIP-seq unit.
# Prediction (paper, Section 7): A = sum Y_train / sum(s_train u), m = s_test A u,
# with u the method's nonnegative fitted curve and s the replicate's genome-wide usable
# library size outside all selected units. Sums for A run over the unit's non-excluded bins.
# Scored bins: central 512 of 1024 (windows) or central 90,000 of 100,000 (regions),
# excluding blacklisted/gap bins. Scores: Poisson deviance per scored bin, MAE of 8-bin
# group totals, predicted/observed total ratio. All-zero training -> flat rate 1e-8 (flagged).
# Outputs: results/real_unit_scores.csv, real_summary.csv, real_paired.csv, real_times.csv
#          (or results/real_example_scores.csv when --units is given)
# Usage: Rscript score_real.R [--boot 2000] [--units unit1,unit2]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- commandArgs(TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1L] }
B <- as.integer(opt("boot", "2000"))
only_units <- opt("units", NULL)
dir.create(file.path(here, "results"), showWarnings = FALSE)
read_expo <- function(mark) {
  txt <- paste(readLines(file.path(here, "units", paste0(mark, "_selection.json")), warn = FALSE), collapse = "")
  c(rep1 = as.numeric(sub('.*"rep1": *([0-9.]+).*', "\\1", txt)),
    rep2 = as.numeric(sub('.*"rep2": *([0-9.]+).*', "\\1", txt)))
}
dev_bin <- function(y, m) { m <- pmax(m, 1e-8); 2 * (ifelse(y > 0, y * log(y / m), 0) - y + m) }
methods <- c("split_haar_split", "split_sym8_split",
             "smash", "vst", "lik_exp", "two_step", "nb_gam", "adaptive_nb_gam")
split_m <- methods[1:2]

files <- list.files(file.path(here, "fits"), "\\.rds$", full.names = TRUE)
if (!is.null(only_units)) {
  keep_u <- paste0(strsplit(only_units, ",")[[1]], ".rds")
  files <- files[basename(files) %in% keep_u]
  stopifnot(length(files) > 0L)
}
ex_cache <- list()
scores <- do.call(rbind, lapply(files, function(f) {
  x <- readRDS(f); n <- length(x$y_train); s <- read_expo(x$mark)
  centre <- if (x$unit$scale == "window") 257:768 else 5001:95000
  keep <- !x$excluded; score_idx <- centre[keep[centre]]
  grp <- split(score_idx, (seq_along(centre) - 1L) %/% 8L)[unique((match(score_idx, centre) - 1L) %/% 8L) + 1L]
  grp <- grp[vapply(grp, length, 1L) == 8L]                       # complete 8-bin groups only
  do.call(rbind, lapply(methods, function(m) {
    r <- x$rows[x$rows$method == m, ]; u <- x$curves[, m]
    zero_train <- sum(x$y_train[keep]) == 0
    ok <- r$status == "ok" && all(is.finite(u))
    if (ok) {
      u <- pmax(u, 0)
      mt <- if (zero_train) rep(1e-8, n) else s[["rep2"]] * (sum(x$y_train[keep]) / (s[["rep1"]] * sum(u[keep]))) * u
      ok <- all(is.finite(mt))
    }
    y <- x$y_test
    data.frame(unit_id = x$unit$unit_id, mark = x$mark, scale = x$unit$scale, stratum = x$unit$stratum,
               chrom = x$unit$chrom, method = m, status = if (ok) "ok" else if (r$status == "ok") "nonfinite" else r$status,
               zero_train = zero_train, seconds = r$seconds, sigma2_hat = r$sigma2_hat,
               deviance = if (ok) mean(dev_bin(y[score_idx], mt[score_idx])) else NA_real_,
               mae8 = if (ok) mean(vapply(grp, function(g) abs(sum(mt[g]) - sum(y[g])), 0)) else NA_real_,
               total_ratio = if (ok) sum(mt[score_idx]) / sum(y[score_idx]) else NA_real_,
               scored_bins = length(score_idx), test_total = sum(y[score_idx]),
               pred_total = if (ok) sum(mt[score_idx]) else NA_real_, stringsAsFactors = FALSE)
  }))
}))
if (!is.null(only_units)) {
  write.csv(scores, file.path(here, "results/real_example_scores.csv"), row.names = FALSE)
  cat(sprintf("%d units, %d method fits; statuses: %s\n", length(files), nrow(scores),
              paste(names(table(scores$status)), table(scores$status), collapse = ", ")))
  quit(save = "no", status = 0L)
}
write.csv(scores, file.path(here, "results/real_unit_scores.csv"), row.names = FALSE)

key <- c("mark", "scale", "stratum")
summ <- do.call(rbind, lapply(split(scores, c(scores[key], list(scores$method)), drop = TRUE), function(g) {
  ok <- g$status == "ok"
  data.frame(g[1, key], method = g$method[1], units = nrow(g), finite = sum(ok), timeouts = sum(g$status == "timeout"),
             errors = sum(g$status %in% c("error", "nonfinite")), deviance = mean(g$deviance[ok]),
             mae8 = mean(g$mae8[ok]),
             # pooled over units (per-unit ratios are infinite when a window has no test reads)
             total_ratio = sum(g$pred_total[ok]) / sum(g$test_total[ok]),
             seconds = mean(g$seconds), seconds_max = max(g$seconds), sigma2_hat = mean(g$sigma2_hat, na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
summ$sigma2_hat[is.nan(summ$sigma2_hat)] <- NA
summ <- summ[order(summ$mark, summ$scale, summ$stratum, match(summ$method, methods)), ]
write.csv(summ, file.path(here, "results/real_summary.csv"), row.names = FALSE)

# Paired differences (other - splitting) in deviance on units where both are finite.
# Windows: 2000 paired chromosome-bootstrap resamples (percentile 95% interval).
# Regions: every region's difference and the number of regions the splitting method wins.
set.seed(20261206)
paired <- list(); per_region <- list()
for (k in split(scores, scores[key], drop = TRUE)) for (b in split_m) for (a in setdiff(methods, b)) {
  A <- k[k$method == a, ]; Bm <- k[k$method == b, ]; j <- merge(A, Bm, by = "unit_id")
  j <- j[j$status.x == "ok" & j$status.y == "ok", ]
  if (!nrow(j)) next
  d <- j$deviance.x - j$deviance.y; ch <- j$chrom.x
  lo <- hi <- NA_real_
  if (k$scale[1] == "window" && B > 0) {
    chs <- unique(ch); idx <- split(seq_along(d), ch)
    bs <- replicate(B, { s <- sample(chs, replace = TRUE); mean(d[unlist(idx[s])]) })
    lo <- unname(quantile(bs, 0.025)); hi <- unname(quantile(bs, 0.975))
  }
  paired[[length(paired) + 1]] <- data.frame(k[1, key], method_a = a, method_b = b, shared = nrow(j),
    mean_diff = mean(d), boot_lo = lo, boot_hi = hi, b_wins = sum(d > 0), stringsAsFactors = FALSE)
  if (k$scale[1] == "region") per_region[[length(per_region) + 1]] <- data.frame(mark = k$mark[1], unit_id = j$unit_id,
    method_a = a, method_b = b, dev_a = j$deviance.x, dev_b = j$deviance.y, diff = d, stringsAsFactors = FALSE)
}
write.csv(do.call(rbind, paired), file.path(here, "results/real_paired.csv"), row.names = FALSE)
if (length(per_region)) write.csv(do.call(rbind, per_region), file.path(here, "results/real_region_differences.csv"), row.names = FALSE)
cat(sprintf("%d units, %d method fits; statuses: %s\n", length(files), nrow(scores),
            paste(names(table(scores$status)), table(scores$status), collapse = ", ")))
