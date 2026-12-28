suppressMessages(source("R/sim.R"))
source("R/design.R")

# A constant predictor of 10 has MSE 101 against equally likely outcomes -1, 1.
null <- list(beta = 0, Sigma = matrix(1), sigma = 1)
stopifnot(rte(c(0, 0), null) == 1, rte(c(10, 0), null) == 101)

# Enumerate all eight equally probable outcomes of a finite distribution
# with correlated predictors and noise variance four. Score predictions
# directly, without using the quadratic form.
z <- expand.grid(a = c(-1, 1), b = c(-1, 1), noise = c(-1, 1))
x <- cbind(z$a, z$a / 2 + sqrt(0.75) * z$b)
d <- list(beta = c(1, -2), Sigma = matrix(c(1, 0.5, 0.5, 1), 2), sigma = 2)
y <- x %*% d$beta + 2 * z$noise
for (b in list(c(0, d$beta), c(0, 0, 0), c(-3, 0, 0), c(4, 3, 1))) {
  direct <- mean((y - cbind(1, x) %*% b)^2) / 4
  stopifnot(isTRUE(all.equal(rte(b, d), direct)))
}

# With kmax = 0, forward stepwise predicts the training mean, not zero.
set.seed(12)
d <- sim.xy(60, 8, 60, rho = 0.35, snr = 1, beta.type = 2)
empty <- beam_path(d$x, d$y, 1, kmax = 0)$best[, 1]
stopifnot(isTRUE(all.equal(rte(empty, d), 2 + mean(d$y)^2 / d$sigma^2)))

# A replication's data must not depend on how many cores ran the cell.
g <- data.frame(n = 60, p = 8, rho = 0.35, snr = 1, beta_type = 2)
runs <- lapply(c(1, 2, 4), function(cores) {
  run_cell(g, reps = 5, seed = 7, cores = cores, width = 3, B = 5, extended = TRUE)
})
stopifnot(identical(runs[[1]], runs[[2]]), identical(runs[[1]], runs[[3]]))
stopifnot(!anyDuplicated(runs[[1]]$fsr))
fast <- run_cell(g, reps = 5, seed = 7, cores = 1, width = 3)
stopifnot(identical(fast, runs[[1]][names(fast)]))
check_draws(fast, data.frame(g, reps = 5))

cat("all simulation tests passed\n")
