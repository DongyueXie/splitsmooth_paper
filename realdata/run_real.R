# Fit all eight methods to replicate 1 of each selected ChIP-seq unit.
# One file per unit: fits/<unit_id>.rds with the unit row, train/test counts,
# exclusion mask, per-method rows and every fitted curve. Resumable.
# Usage: Rscript run_real.R --marks ctcf,h3k27me3 --scale window --workers 8 --timeout 600
suppressMessages({ library(splitsmooth); loadNamespace("smashr"); loadNamespace("ashr"); loadNamespace("mgcv") })
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- commandArgs(TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1L] }
marks <- strsplit(opt("marks", "ctcf,h3k27me3"), ",")[[1]]
scale <- opt("scale", "window"); workers <- as.integer(opt("workers", "8"))
timeout <- as.numeric(opt("timeout", if (scale == "region") "3600" else "600"))
only <- opt("units", NULL)
methods <- setdiff(smoother_methods(), c("split_haar_collapsed", "split_sym8_collapsed"))
dir.create(file.path(here, "fits"), showWarnings = FALSE); log_file <- file.path(here, "fits/progress.log")
invisible(splitsmooth:::.vst_inverse(sqrt(2^17)))

is_win <- .Platform$OS.type == "windows"
run_fit <- function(y, method, seed) {
  a <- list(y = y, method = method); if (method %in% c("nb_gam", "adaptive_nb_gam")) a$seed <- seed
  t0 <- proc.time()[["elapsed"]]
  if (is_win) {
    return(tryCatch(do.call(fit_smoother, a), error = function(e)
      list(status = "error", error = conditionMessage(e), seconds = proc.time()[["elapsed"]] - t0)))
  }
  job <- parallel::mcparallel(do.call(fit_smoother, a), silent = TRUE)
  res <- parallel::mccollect(job, wait = FALSE, timeout = timeout)
  if (is.null(res)) {
    tools::pskill(job$pid, tools::SIGKILL); parallel::mccollect(job, wait = TRUE)
    return(list(status = "timeout", error = sprintf("exceeded %g s", timeout),
                seconds = proc.time()[["elapsed"]] - t0))
  }
  r <- res[[1]]
  if (inherits(r, "try-error") || !is.list(r))
    return(list(status = "error", error = as.character(r), seconds = proc.time()[["elapsed"]] - t0))
  r
}
get1 <- function(r, k, na = NA) if (!is.null(r[[k]]) && length(r[[k]]) == 1L) r[[k]] else na

run_unit <- function(u, mark) {
  f_out <- file.path(here, "fits", paste0(u$unit_id, ".rds"))
  if (file.exists(f_out)) return("skip")
  d <- read.csv(file.path(here, "units", mark, paste0(u$unit_id, ".csv.gz")))
  seed <- strtoi(substr(u$hash, 1, 7), 16L)
  set.seed(seed); ord <- sample(methods)
  curves <- matrix(NA_real_, nrow(d), length(methods), dimnames = list(NULL, methods)); rows <- list()
  for (k in seq_along(ord)) {
    m <- ord[k]; r <- run_fit(d$y_train, m, seed); ok <- identical(r$status, "ok")
    if (ok) curves[, m] <- r$fitted
    rows[[m]] <- data.frame(unit_id = u$unit_id, mark = mark, scale = u$scale, stratum = u$stratum,
      chrom = u$chrom, method = m, order = k, status = r$status, error = get1(r, "error", ""),
      seconds = get1(r, "seconds"), cpu_seconds = get1(r, "cpu_seconds"), sigma2_hat = get1(r, "sigma2"),
      converged = get1(r, "converged"), iterations = get1(r, "iterations"), cap_hit = get1(r, "cap_hit"),
      elbo = get1(r, "elbo"), worst_relative_drop = get1(r, "worst_relative_drop"),
      negative_fraction = get1(r, "negative_fraction"), theta = get1(r, "theta"),
      basis_K = get1(r, "basis_K"), stringsAsFactors = FALSE)
  }
  rows <- do.call(rbind, rows[methods])
  saveRDS(list(unit = u, mark = mark, y_train = d$y_train, y_test = d$y_test, excluded = d$excluded == 1L,
               rows = rows, curves = signif(curves, 7), method_order = ord, timeout = timeout,
               r_version = R.version.string, splitsmooth = as.character(packageVersion("splitsmooth"))), f_out)
  st <- table(factor(rows$status, c("ok", "error", "timeout")))
  cat(sprintf("%s %s ok=%d error=%d timeout=%d\n", format(Sys.time(), "%m-%d %H:%M:%S"), u$unit_id,
              st[["ok"]], st[["error"]], st[["timeout"]]), file = log_file, append = TRUE)
  "done"
}

todo <- do.call(rbind, lapply(marks, function(mk) {
  u <- read.csv(file.path(here, "units", paste0(mk, "_units.csv")), stringsAsFactors = FALSE); u$mark <- mk
  u[u$scale == scale, ] }))
if (!is.null(only)) todo <- todo[todo$unit_id %in% strsplit(only, ",")[[1]], ]
cat(sprintf("%s start: %d %s units (%s), %d workers, timeout %gs\n", format(Sys.time()), nrow(todo), scale,
            paste(marks, collapse = ","), workers, timeout), file = log_file, append = TRUE)
worker_fn <- function(i)
  tryCatch(run_unit(todo[i, ], todo$mark[i]), error = function(e) {
    cat(sprintf("%s FAILED %s\n", todo$unit_id[i], conditionMessage(e)), file = log_file, append = TRUE); "failed" })
res <- unlist(if (is_win || workers <= 1L) lapply(seq_len(nrow(todo)), worker_fn) else
  parallel::mclapply(seq_len(nrow(todo)), worker_fn, mc.cores = workers, mc.preschedule = FALSE))
cat(sprintf("%s finished: %d done, %d failed\n", format(Sys.time()), sum(res == "done"), sum(res == "failed")),
    file = log_file, append = TRUE)
