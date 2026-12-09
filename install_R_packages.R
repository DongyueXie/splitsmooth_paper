# Installs the R packages used for the paper into a library and then splitsmooth
# from the tarball in this archive (or from GitHub tag v0.1.0). CRAN packages
# come from a dated snapshot that still supports R 4.0, except Rcpp (>= 1.1.0 is
# required by the pinned smashr commit); smashr comes from the pinned GitHub commit.
# Usage (from the archive root): Rscript install_R_packages.R [library_dir]
# Then: export R_LIBS=<library_dir>
args <- commandArgs(TRUE)
lib <- if (length(args)) args[1] else .libPaths()[1]
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
snapshot <- "https://packagemanager.posit.co/cran/2023-06-01"
latest <- "https://packagemanager.posit.co/cran/latest"
options(repos = c(CRAN = snapshot))
cran <- c("ashr", "mixsqp", "mgcv", "testthat", "ggplot2", "patchwork", "scales", "remotes")
need <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) install.packages(need, lib = lib)
if (!requireNamespace("Rcpp", quietly = TRUE) || packageVersion("Rcpp") < "1.1.0")
  install.packages("Rcpp", lib = lib, repos = c(CRAN = latest))
if (!requireNamespace("smashr", quietly = TRUE))
  remotes::install_github("stephenslab/smashr@e06efa41a3a523833fc0ee743a34cb02da0f26a7",
                          lib = lib, upgrade = "never", dependencies = TRUE)
if (file.exists("splitsmooth_0.1.0.tar.gz")) {
  install.packages("splitsmooth_0.1.0.tar.gz", lib = lib, repos = NULL, type = "source")
} else {
  remotes::install_github("DongyueXie/splitsmooth@v0.1.0", lib = lib, upgrade = "never")
}
for (p in c("splitsmooth", "smashr", "Rcpp", cran))
  cat(sprintf("%-12s %s\n", p, as.character(packageVersion(p))))
