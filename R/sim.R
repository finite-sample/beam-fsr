library(bestsubset)
source("R/methods.R")

# Relative test error, exact for a fresh draw from the simulation design:
# Predictors have mean zero and the true intercept is zero. A fitted
# intercept adds its square to MSE even for the intercept-only fit.
rte <- function(b, d) {
  e <- b[-1] - d$beta
  as.numeric(1 + (b[1]^2 + crossprod(e, d$Sigma %*% e)) / d$sigma^2)
}

# One replication of the Hastie, Tibshirani & Tibshirani (2020) design:
# training and validation sets of size n; every path is tuned on validation.
one_rep <- function(n, p, rho, snr, beta_type, width = 10, B = 50,
                    kmax = min(p, 50), extended = FALSE) {
  d <- sim.xy(n, p, nval = n, rho = rho, s = 5, beta.type = beta_type,
              snr = snr)
  colnames(d$x) <- colnames(d$xval) <- paste0("X", seq_len(p))
  tuned <- function(path) rte(pick(path, d$xval, d$yval), d)

  fs <- beam_path(d$x, d$y, 1, kmax)
  bp <- beam_path(d$x, d$y, width, kmax)
  out <- c(
    fsr = tuned(fs$best),
    beam_best = tuned(bp$best),
    beam_avg = tuned(bp$avg),
    beam_bic = tuned(bp$bic),
    relaxed_lasso = tuned(relaxed_lasso_path(d$x, d$y))
  )
  if (!extended) return(out)
  out <- c(out,
           bag_fsr = tuned(bag_fsr(d$x, d$y, B, kmax)),
           csr = tuned(csr_path(d$x, d$y, kmax)))
  # bicreg uses its own posterior weights, without validation tuning.
  if (p <= 30) {
    out <- c(out,
             best_subset = tuned(best_subset_path(d$x, d$y)$path),
             bicreg = rte(bicreg_coef(d$x, d$y), d))
  }
  out
}

# All replications of one grid cell. Replication r always draws from the r-th
# L'Ecuyer-CMRG stream after set.seed(seed), whichever worker runs it, so the
# results do not depend on the number of cores. (mclapply's own seeding gives
# each worker one stream, so a replication's data would depend on which
# worker it landed on.)
run_cell <- function(g, reps, seed, cores, ...) {
  set.seed(seed, kind = "L'Ecuyer-CMRG")
  streams <- Reduce(function(s, r) parallel::nextRNGStream(s), seq_len(reps),
                    accumulate = TRUE, .Random.seed)[-1]
  res <- parallel::mclapply(seq_len(reps), function(r) {
    assign(".Random.seed", streams[[r]], envir = globalenv())
    one_rep(g$n, g$p, g$rho, g$snr, g$beta_type, ...)
  }, mc.cores = cores)
  if (!all(vapply(res, is.numeric, logical(1)))) stop("A simulation worker failed")
  cbind(g[rep(1, reps), ], rep = seq_len(reps), do.call(rbind, res), row.names = NULL)
}
