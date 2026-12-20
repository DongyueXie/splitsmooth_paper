# Study runner: generate each dataset once and fit all eight methods through
# splitsmooth::fit_smoother, in a per-dataset random order, each fit in a forked
# child with a time limit. One .rds per dataset (resumable).
# Usage: Rscript run.R --arms main --reps 1:50 --workers 12 [--timeout 600]
#        Rscript run.R --arms length --reps 1:10 --workers 8 [--ns 256,512] [--out dir]
# The length arm runs n by n in the design's order and applies the timeout rule:
# a method that times out on each of the first three datasets at some n (rep 1 of
# the first three shapes) is not run on the rest of that n or at any larger n;
# those rows are recorded with status "not_run".
suppressMessages({ library(splitsmooth); loadNamespace("smashr"); loadNamespace("ashr"); loadNamespace("mgcv") })
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R/generator.R")); source(file.path(here, "R/grid.R"))

args <- commandArgs(TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1L] }
arms <- strsplit(opt("arms", "main"), ",")[[1]]
reps <- eval(parse(text = opt("reps", "1:50")))
workers <- as.integer(opt("workers", "12"))
timeout <- as.numeric(opt("timeout", "600"))
methods <- setdiff(smoother_methods(), c("split_haar_collapsed", "split_sym8_collapsed"))

out_dir <- opt("out", file.path(here, "results"))
len_ns <- if (is.null(opt("ns", NULL))) unique(grid_length()$n) else as.integer(strsplit(opt("ns", ""), ",")[[1]])
dir.create(file.path(out_dir, "fits"), recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "progress.log")

# VST inverse table: built once here (shared setup cost, recorded) and inherited
# by every forked fit; large enough for the highest count scale.
vst_t0 <- proc.time()[["elapsed"]]
invisible(splitsmooth:::.vst_inverse(sqrt(2^17)))
vst_setup <- proc.time()[["elapsed"]] - vst_t0

run_fit <- function(y, method, seed) {
  a <- list(y = y, method = method)
  if (method %in% c("nb_gam", "adaptive_nb_gam")) a$seed <- seed
  t0 <- proc.time()[["elapsed"]]
  job <- parallel::mcparallel(do.call(fit_smoother, a), silent = TRUE)
  res <- parallel::mccollect(job, wait = FALSE, timeout = timeout)
  if (is.null(res)) {
    tools::pskill(job$pid, tools::SIGKILL); parallel::mccollect(job, wait = TRUE)
    return(list(status = "timeout", error = sprintf("exceeded %g s", timeout),
                seconds = proc.time()[["elapsed"]] - t0, fitted = rep(NA_real_, length(y))))
  }
  r <- res[[1]]
  if (inherits(r, "try-error") || !is.list(r))
    return(list(status = "error", error = as.character(r), seconds = proc.time()[["elapsed"]] - t0,
                fitted = rep(NA_real_, length(y))))
  r
}

get1 <- function(r, k, na = NA) if (!is.null(r[[k]]) && length(r[[k]]) == 1L) r[[k]] else na

run_dataset <- function(cell, active = methods, stop_note = character()) {
  f_out <- file.path(out_dir, "fits", paste0(cell$dataset_id, ".rds"))
  if (file.exists(f_out)) return(invisible("skip"))
  t_start <- proc.time()[["elapsed"]]
  d <- make_dataset(cell)
  set.seed(cell$seed + 500000000L); ord <- sample(methods)
  rows <- list(); curves <- matrix(NA_real_, cell$n, length(methods), dimnames = list(NULL, methods))
  for (k in seq_along(ord)) {
    m <- ord[k]
    r <- if (m %in% active) run_fit(d$y, m, cell$seed) else
      list(status = "not_run", error = unname(stop_note[m]), seconds = NA_real_)
    ok <- identical(r$status, "ok")
    curves[, m] <- if (ok) r$fitted else NA_real_
    rows[[m]] <- data.frame(
      dataset_id = cell$dataset_id, arm = cell$arm, generator = cell$generator, cell = cell$cell,
      rep = cell$rep, seed = cell$seed, shape = cell$shape, n = cell$n, C = cell$C,
      noise = cell$noise, method = m, order = k, status = r$status, error = get1(r, "error", ""),
      rmse = if (ok) sqrt(mean((r$fitted - d$truth)^2)) else NA_real_,
      mae = if (ok) mean(abs(r$fitted - d$truth)) else NA_real_,
      seconds = get1(r, "seconds"), cpu_seconds = get1(r, "cpu_seconds"),
      sigma2_hat = get1(r, "sigma2"), converged = get1(r, "converged"),
      iterations = get1(r, "iterations"), cap_hit = get1(r, "cap_hit"), elbo = get1(r, "elbo"),
      worst_relative_drop = get1(r, "worst_relative_drop"),
      negative_fraction = get1(r, "negative_fraction"), theta = get1(r, "theta"),
      basis_K = get1(r, "basis_K"), basis_cap_flag = get1(r, "basis_cap_flag"),
      stringsAsFactors = FALSE)
  }
  rows <- do.call(rbind, rows[methods])
  saveRDS(list(cell = cell, data = list(y = d$y, b = d$b, eps = signif(d$eps, 7), theta = d$theta),
               rows = rows, curves = signif(curves, 7), method_order = ord,
               r_version = R.version.string, rng = RNGkind(),
               splitsmooth = as.character(packageVersion("splitsmooth"))), f_out)
  st <- table(factor(rows$status, c("ok", "error", "timeout", "not_run")))
  cat(sprintf("%s %s %.0fs ok=%d error=%d timeout=%d%s\n", format(Sys.time(), "%H:%M:%S"),
              cell$dataset_id, proc.time()[["elapsed"]] - t_start, st[["ok"]], st[["error"]],
              st[["timeout"]], if (st[["not_run"]]) sprintf(" not_run=%d", st[["not_run"]]) else ""),
      file = log_file, append = TRUE)
  invisible("done")
}

todo <- do.call(rbind, lapply(arms, datasets, reps = reps))
todo <- todo[todo$arm != "length" | todo$n %in% len_ns, ]
todo <- todo[!file.exists(file.path(out_dir, "fits", paste0(todo$dataset_id, ".rds"))), ]
cat(sprintf("%s start: %d datasets to fit (%s, reps %s), %d workers, timeout %gs, VST table %.1fs\n",
            format(Sys.time()), nrow(todo), paste(arms, collapse = ","), opt("reps", "1:50"),
            workers, timeout, vst_setup), file = log_file, append = TRUE)
saveRDS(list(vst_setup_seconds = vst_setup, workers = workers, timeout = timeout,
             started = Sys.time(), host_cores = parallel::detectCores()),
        file.path(out_dir, sprintf("run_info_%s.rds", format(Sys.time(), "%Y%m%d_%H%M%S"))))
run_batch <- function(batch, active = methods, stop_note = character(), cores = workers)
  unlist(parallel::mclapply(seq_len(nrow(batch)), function(i)
    tryCatch(run_dataset(batch[i, ], active, stop_note), error = function(e) {
      cat(sprintf("%s %s FAILED %s\n", format(Sys.time(), "%H:%M:%S"), batch$dataset_id[i],
                  conditionMessage(e)), file = log_file, append = TRUE); "failed" }),
    mc.cores = cores, mc.preschedule = FALSE))

res <- character()
other <- todo[todo$arm != "length", ]
if (nrow(other)) res <- c(res, run_batch(other))
if ("length" %in% arms) {
  # n by n in grid order; the first three datasets of each n (rep 1, first three
  # shapes) decide the timeout rule. Stops are re-derived from saved files, so a
  # resumed run applies the same rule.
  all_len <- datasets("length", reps)
  stop_n <- setNames(rep(Inf, length(methods)), methods)
  for (nn in len_ns) {
    at_n <- all_len[all_len$n == nn, ]
    first3 <- head(at_n[order(at_n$rep, at_n$cell), ], 3)
    active <- methods[stop_n > nn]
    note <- setNames(sprintf("timeout rule: timed out on first three datasets at n=%.0f",
                             stop_n), methods)
    res <- c(res, run_batch(first3[first3$dataset_id %in% todo$dataset_id, ], active, note,
                            cores = min(workers, 3L)))
    f3 <- lapply(file.path(out_dir, "fits", paste0(first3$dataset_id, ".rds")), readRDS)
    for (m in active) {
      st <- vapply(f3, function(z) z$rows$status[z$rows$method == m], "")
      if (all(st == "timeout")) {
        stop_n[m] <- nn
        cat(sprintf("%s timeout rule: %s stopped at n=%d\n", format(Sys.time()), m, nn),
            file = log_file, append = TRUE)
      }
    }
    active <- methods[stop_n > nn]
    note <- setNames(sprintf("timeout rule: timed out on first three datasets at n=%.0f",
                             stop_n), methods)
    rest <- at_n[!(at_n$dataset_id %in% first3$dataset_id) & at_n$dataset_id %in% todo$dataset_id, ]
    if (nrow(rest)) res <- c(res, run_batch(rest, active, note))
  }
}
cat(sprintf("%s finished: %d done, %d failed\n", format(Sys.time()), sum(res == "done"),
            sum(res == "failed")), file = log_file, append = TRUE)
