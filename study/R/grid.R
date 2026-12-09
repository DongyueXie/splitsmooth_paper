# Cells and seeds of the three simulation arms.
shapes <- c("sblocks", "cblocks", "heavi", "angles", "bursts", "spike")

grid_main <- function() {        # 72 cells: shape, then C, then sigma2 (fastest)
  g <- expand.grid(noise = c(0, 0.1, 0.5, 1), C = c(10, 100, 1000), shape = shapes,
                   stringsAsFactors = FALSE)[, c("shape", "C", "noise")]
  data.frame(arm = "main", generator = "PLN", cell = seq_len(nrow(g)), g, n = 1024L,
             base = 12000000, stringsAsFactors = FALSE)
}

grid_nb <- function() {          # 8 cells: shape (bursts, heavi), then C, then v (fastest)
  g <- expand.grid(noise = c(0.1, 1), C = c(10, 1000), shape = c("bursts", "heavi"),
                   stringsAsFactors = FALSE)[, c("shape", "C", "noise")]
  data.frame(arm = "nb", generator = "NB", cell = seq_len(nrow(g)), g, n = 1024L,
             base = 13000000, stringsAsFactors = FALSE)
}

grid_length <- function() {      # 60 cells: n in the listed order, then shape
  ns <- c(256L, 512L, 2048L, 4096L, 8192L, 16384L, 32768L, 65536L, 131072L, 100000L)
  g <- expand.grid(shape = shapes, n = ns, stringsAsFactors = FALSE)
  data.frame(arm = "length", generator = "PLN", cell = seq_len(nrow(g)), shape = g$shape,
             C = 10, noise = 0.5, n = g$n, base = 14000000, stringsAsFactors = FALSE)
}

# Datasets of an arm for replicates reps: one row per dataset.
datasets <- function(arm, reps) {
  g <- switch(arm, main = grid_main(), nb = grid_nb(), length = grid_length())
  d <- merge(g, data.frame(rep = reps), by = NULL)
  d$seed <- d$base + 1000*d$cell + d$rep
  d$dataset_id <- sprintf("%s_c%03d_r%03d", d$arm, d$cell, d$rep)
  d[order(d$rep, d$cell), ]
}
