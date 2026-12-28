source("R/design.R")
source("R/contrasts.R")

grid <- design()
stopifnot(nrow(grid) == 36, !anyDuplicated(grid[keys]), !anyDuplicated(grid$seed),
          sum(grid$reps[grid$p == 20]) == 2400, sum(grid$reps[grid$p == 100]) == 600,
          all(grid$beta_type[grid$p == 100] == 1))
risks <- read.csv("results/risks.csv")
check_draws(risks)
reject <- function(x) inherits(try(check_draws(x), silent = TRUE), "try-error")
stopifnot(reject(risks[-1, ]), reject(rbind(risks[2, ], risks[-1, ])),
          reject(transform(risks, beta_type = ifelse(p == 100, 2, beta_type))),
          reject(transform(risks, fsr = NA_real_)))

# Within-cell differences are (-1, 1) and (7, 11). Their respective means
# have variance estimates 1 and 4. The gap between cells is fixed by design.
example <- data.frame(p = 20, snr = 1, beta_type = 1, rho = c(0, 0, 0.7, 0.7),
                      beam_avg = c(4, 8, 107, 112), fsr = c(5, 7, 100, 101))
got <- paired(example, "fsr")
stopifnot(got$mean == 4.5, got$se == sqrt(5) / 2)

# Check every reported contrast directly from the committed draws.
summary_table <- read.csv("results/summary.csv")
stopifnot(nrow(summary_table) == 32, !anyDuplicated(summary_table[1:3]))
for (i in seq_len(nrow(summary_table))) {
  r <- summary_table[i, ]
  x <- risks[risks$p == r$p & risks$snr == r$snr, ]
  diff <- x$beam_avg - x[[r$comparator]]
  # Because the design is balanced, a fixed-effects regression gives
  # the same SE from its pooled residual variance divided by n.
  fit <- lm(diff ~ 0 + interaction(rho, beta_type), data = x)
  se <- sigma(fit) / sqrt(nrow(x))
  stopifnot(r$n == nrow(x), isTRUE(all.equal(mean(diff), r$mean)),
            isTRUE(all.equal(se, r$se)), isTRUE(all.equal(se * qnorm(0.975), r$half)))
}

cat("all reporting tests passed\n")
