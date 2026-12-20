# GTEx gene-coverage fits: all eight methods per gene interval (run GTEXAdipose_SRR1069097),
# inputs and gene list fixed by gtex_prep.py before fitting. One file per gene in
# gtex/fits/<gene>.rds (positions, counts, rows, every curve). Then figures and a table.
# Usage: Rscript gtex_run.R [--genes EEF2,FTH1] [--workers 4] [--timeout 600]
suppressMessages({ library(splitsmooth); loadNamespace("smashr"); loadNamespace("ashr"); loadNamespace("mgcv") })
here <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "gtex")
args <- commandArgs(TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1L] }
workers <- as.integer(opt("workers", "4")); timeout <- as.numeric(opt("timeout", "600"))
spec_txt <- paste(readLines(file.path(here, "gene_list.json"), warn = FALSE), collapse = "\n")
genes_all <- sub("\\.csv$", "", list.files(file.path(here, "inputs"), "\\.csv$"))
genes <- if (is.null(opt("genes", NULL))) genes_all else strsplit(opt("genes", ""), ",")[[1]]
methods <- setdiff(smoother_methods(), c("split_haar_collapsed", "split_sym8_collapsed")); dir.create(file.path(here, "fits"), showWarnings = FALSE)
invisible(splitsmooth:::.vst_inverse(sqrt(2^17)))
is_win <- .Platform$OS.type == "windows"
run_fit <- function(y, method) {
  a <- list(y = y, method = method); if (method %in% c("nb_gam", "adaptive_nb_gam")) a$seed <- 20261206L
  t0 <- proc.time()[["elapsed"]]
  if (is_win) {
    return(tryCatch(do.call(fit_smoother, a), error = function(e)
      list(status = "error", error = conditionMessage(e), seconds = proc.time()[["elapsed"]] - t0)))
  }
  job <- parallel::mcparallel(do.call(fit_smoother, a), silent = TRUE)
  res <- parallel::mccollect(job, wait = FALSE, timeout = timeout)
  if (is.null(res)) { tools::pskill(job$pid, tools::SIGKILL); parallel::mccollect(job, wait = TRUE)
    return(list(status = "timeout", error = sprintf("exceeded %g s", timeout), seconds = proc.time()[["elapsed"]] - t0)) }
  r <- res[[1]]; if (inherits(r, "try-error") || !is.list(r))
    return(list(status = "error", error = as.character(r), seconds = proc.time()[["elapsed"]] - t0)); r
}
get1 <- function(r, k, na = NA) if (!is.null(r[[k]]) && length(r[[k]]) == 1L) r[[k]] else na
fit_gene <- function(g) {
  f_out <- file.path(here, "fits", paste0(g, ".rds")); if (file.exists(f_out)) return("skip")
  d <- read.csv(file.path(here, "inputs", paste0(g, ".csv")))
  curves <- matrix(NA_real_, nrow(d), length(methods), dimnames = list(NULL, methods)); rows <- list()
  for (m in methods) { r <- run_fit(d$y, m); if (identical(r$status, "ok")) curves[, m] <- r$fitted
    rows[[m]] <- data.frame(gene = g, method = m, status = r$status, error = get1(r, "error", ""),
      seconds = get1(r, "seconds"), sigma2_hat = get1(r, "sigma2"), converged = get1(r, "converged"),
      iterations = get1(r, "iterations"), cap_hit = get1(r, "cap_hit"), theta = get1(r, "theta"),
      basis_K = get1(r, "basis_K"), stringsAsFactors = FALSE) }
  saveRDS(list(gene = g, pos = d$pos, y = d$y, rows = do.call(rbind, rows), curves = signif(curves, 7),
               run = "GTEXAdipose_SRR1069097", timeout = timeout, splitsmooth = as.character(packageVersion("splitsmooth"))), f_out)
  "done"
}
res <- if (is_win || workers <= 1L) lapply(genes, fit_gene) else
  parallel::mclapply(genes, fit_gene, mc.cores = workers, mc.preschedule = FALSE)

# Table: time and fitted dispersion per gene and method (no accuracy ranking).
fits <- lapply(file.path(here, "fits", paste0(genes, ".rds")), function(f) if (file.exists(f)) readRDS(f))
fits <- Filter(Negate(is.null), fits)
tab <- do.call(rbind, lapply(fits, function(x) cbind(x$rows, n_observed = length(x$y), total_count = sum(x$y))))
tab$identified <- tab$gene != "Counts"
tab$gene[tab$gene == "Counts"] <- "chr20 interval (unidentified)"
write.csv(tab, file.path(here, "gtex_fit_table.csv"), row.names = FALSE)

# Figures: EEF2 (main), FTH1/FTL (supplement): counts, exons, five curves; full interval + zoom.
num <- function(key, g) { blk <- regmatches(spec_txt, regexpr(sprintf('"%s": \\{[^}]*?"zoom": \\[[^]]*\\]', g), spec_txt))
  as.numeric(strsplit(sub(sprintf('.*"%s": \\[\\s*([^]]*)\\].*', key), "\\1", blk), ",\\s*")[[1]]) }
exons <- function(g) { blk <- sub(sprintf('.*"%s": \\{', g), "", spec_txt); blk <- sub('"zoom".*', "", blk)
  e <- regmatches(blk, gregexpr("\\[\\s*(\\d+),\\s*(\\d+)\\s*\\]", blk))[[1]]
  m <- do.call(rbind, lapply(e, function(s) as.numeric(regmatches(s, gregexpr("\\d+", s))[[1]]))); m }
five <- c("split_haar_split", "split_sym8_split", "smash", "vst", "adaptive_nb_gam")
cols <- c(split_haar_split = "#1b9e77", split_sym8_split = "#d95f02",
          smash = "#7570b3", vst = "#e7298a", lik_exp = "#66a61e",
          two_step = "#e6ab02", nb_gam = "#00a0c6", adaptive_nb_gam = "#222222")
draw <- function(x, show, xlim = range(x$pos), main = x$gene) {
  ex <- exons(x$gene); sel <- x$pos >= xlim[1] & x$pos <= xlim[2]
  yl <- c(0, max(c(x$y[sel], x$curves[sel, show]), na.rm = TRUE) * 1.08)
  plot(x$pos[sel], x$y[sel], type = "h", col = "grey55", xlab = sprintf("chr position (GRCh37), %s", x$gene),
       ylab = "base coverage count", main = main, ylim = yl, xlim = xlim)
  if (length(ex)) rect(ex[, 1], -yl[2] * 0.03, ex[, 2], 0, col = "grey20", border = NA)
  # Competitor curves semi-transparent so the counts stay visible where a curve tracks them closely;
  # splitting curves drawn last and opaque.
  for (m in rev(show)) lines(x$pos[sel], x$curves[sel, m], col = if (grepl("^split", m)) cols[m] else adjustcolor(cols[m], 0.45),
                             lwd = if (grepl("^split", m)) 1.8 else 0.9)
}
for (g in intersect(c("EEF2", "FTH1", "FTL"), genes_all)) {
  f <- file.path(here, "fits", paste0(g, ".rds")); if (!file.exists(f)) next; x <- readRDS(f); z <- num("zoom", g)
  for (dev in c("pdf", "png")) for (set in c("five", "all")) {
    show <- if (set == "five") five else methods
    fn <- file.path(here, sprintf("gtex_%s_%s.%s", g, set, dev))
    if (dev == "pdf") pdf(fn, width = 11, height = 7.5) else png(fn, width = 11, height = 7.5, units = "in", res = 110)
    layout(matrix(c(1, 2, 3), 3), heights = c(1, 1, 0.28)); par(mar = c(4, 4.2, 2.5, 1))
    draw(x, show); abline(v = z, lty = 3)
    draw(x, show, xlim = z, main = sprintf("%s: exon-boundary zoom (%d-%d)", g, z[1], z[2]))
    par(mar = c(0, 0, 0, 0)); plot.new()
    legend("center", legend = c("counts", show), col = c("grey55", cols[show]),
           lwd = c(4, rep(2, length(show))), ncol = min(6, length(show) + 1), bty = "n", cex = 0.85)
    dev.off()
  }
}
cat(sprintf("%d genes fitted; statuses: %s\n", length(fits), paste(names(table(tab$status)), table(tab$status), collapse = ", ")))
