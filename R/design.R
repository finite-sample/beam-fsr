# At p = 100 only the evenly spaced signal was studied. Keep seeds local
# to each p as in the original grid.
design <- function() {
  grid <- function(p, patterns, reps) {
    g <- expand.grid(n = 100, p = p, rho = c(0, 0.35, 0.7),
                     snr = c(0.05, 0.25, 1, 6), beta_type = patterns)
    data.frame(g, reps = reps, seed = 1000 * p + seq_len(nrow(g)))
  }
  rbind(grid(20, 1:2, 100), grid(100, 1, 50))
}

core <- c("fsr", "beam_best", "beam_avg", "beam_bic", "relaxed_lasso")
keys <- c("n", "p", "rho", "snr", "beta_type")

check_draws <- function(x, grid = design(), methods = core) {
  expected <- grid[rep(seq_len(nrow(grid)), grid$reps), keys]
  expected$rep <- sequence(grid$reps)
  stopifnot(identical(names(x), c(names(expected), methods)),
            nrow(x) == nrow(expected),
            all(x[names(expected)] == expected),
            all(is.finite(as.matrix(x[methods]))), all(x[methods] >= 1))
  invisible(x)
}
