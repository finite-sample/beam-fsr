# Usage: Rscript R/run.R [cores] [extended]
suppressMessages(source("R/sim.R"))
source("R/design.R")

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1]) else 1L
extended <- length(args) == 2 && args[2] == "extended"
stopifnot(cores > 0, length(args) < 2 || extended)
outdir <- file.path("results/raw", if (extended) "extended" else "core")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Earlier checkpoints omit the intercept. Reuse a cell only if both the
# code and the requested draws match.
version <- tools::md5sum(c("R/sim.R", "R/methods.R", "R/design.R", "R/run.R", "renv.lock"))
grid <- design()
cells <- lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  f <- file.path(outdir, sprintf("cell_%d.rds", g$seed))
  methods <- core
  if (extended) {
    methods <- c(methods, "bag_fsr", "csr")
    if (g$p == 20) methods <- c(methods, "best_subset", "bicreg")
  }
  cell <- if (file.exists(f)) readRDS(f)
  if (!identical(cell$version, version)) {
    draws <- run_cell(g[keys], g$reps, g$seed, cores, extended = extended)
    check_draws(draws, g, methods)
    tmp <- tempfile(tmpdir = outdir)
    saveRDS(list(version = version, draws = draws), tmp)
    cell <- readRDS(tmp)
    stopifnot(identical(draws, cell$draws), file.rename(tmp, f))
  }
  check_draws(cell$draws, g, methods)
  message(sprintf("%d/%d %s", i, nrow(grid), basename(f)))
  cell$draws
})

# Optional comparisons have different columns at the two dimensions.
if (extended) {
  for (p in unique(grid$p)) {
    write.csv(do.call(rbind, cells[grid$p == p]),
              file.path(outdir, sprintf("risks_p%d.csv", p)), row.names = FALSE)
  }
} else {
  risks <- do.call(rbind, cells)
  check_draws(risks)
  tmp <- tempfile(tmpdir = "results")
  write.csv(risks, tmp, row.names = FALSE)
  check_draws(read.csv(tmp))
  stopifnot(file.rename(tmp, "results/risks.csv"))
}
