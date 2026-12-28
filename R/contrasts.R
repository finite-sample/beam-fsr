# Equal weight for each fixed (rho, beta_type) combination within p and SNR.
# Only repeated draws WITHIN a combination contribute Monte Carlo variance.
paired <- function(x, comparator) {
  delta <- x$beam_avg - x[[comparator]]
  groups <- split(delta, list(x$rho, x$beta_type), drop = TRUE)
  cell_means <- vapply(groups, mean, 0)
  variance <- vapply(groups, function(z) var(z) / length(z), 0)
  se <- sqrt(sum(variance)) / length(groups)
  data.frame(p = x$p[1], snr = x$snr[1], comparator = comparator,
             mean = mean(cell_means), se = se, half = qnorm(0.975) * se, n = nrow(x))
}
