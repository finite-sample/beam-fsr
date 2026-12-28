# Usage: Rscript R/report.R
suppressMessages(library(ggplot2))
source("R/design.R")
source("R/contrasts.R")

res <- read.csv("results/risks.csv")
check_draws(res)
methods <- c(fsr = "Forward stepwise", beam_best = "Best beam member",
             beam_bic = "BIC-weighted beam", relaxed_lasso = "Relaxed lasso")
summ <- do.call(rbind, lapply(split(res, list(res$p, res$snr)), function(x) {
  do.call(rbind, lapply(names(methods), function(m) paired(x, m)))
}))
write.csv(summ, "results/summary.csv", row.names = FALSE)

fmt_table <- function(pp) {
  s <- summ[summ$p == pp, ]
  snrs <- sort(unique(s$snr))
  head <- paste0("| Comparator | ", paste0("SNR ", snrs, collapse = " | "), " |")
  rule <- paste0("|---|", strrep("---|", length(snrs)))
  rows <- vapply(names(methods), function(m) {
    cells <- vapply(snrs, function(v) {
      r <- s[s$comparator == m & s$snr == v, ]
      sprintf("%+.4f ± %.4f", r$mean, r$half)
    }, "")
    paste0("| ", methods[[m]], " | ", paste(cells, collapse = " | "), " |")
  }, "")
  title <- sprintf("**p = %d** (%d paired draws per SNR)", pp, unique(s$n))
  c(title, "", head, rule, rows)
}

block <- c("<!-- results:start -->",
           "Each entry is the relative test error of the equal-weight beam average",
           "minus the comparator's error. Negative values favor the beam average.",
           "The ± gives the half-width of a pointwise 95% Monte Carlo interval.",
           "")
for (pp in sort(unique(summ$p))) block <- c(block, fmt_table(pp), "")
# At the weakest signal, compare with ignoring the predictors. Since the
# response variance is sigma^2 (1 + SNR), estimating its mean on n training
# observations multiplies the unconditional risk of zero by (1 + 1/n).
weak <- res[res$snr == min(res$snr), ]
zero <- 1 + unique(weak$snr)
mean_risk <- zero * (1 + 1 / unique(weak$n))
beam <- tapply(weak$beam_avg, weak$p, mean)
block <- c(block, "![Paired differences in relative test error](figures/rte.png)", "",
           sprintf("At SNR %g the beam average scores %.4f with 20 predictors and %.4f with 100.",
                   unique(weak$snr), beam["20"], beam["100"]),
           sprintf("Predicting the known population mean of zero scores %.4f.", zero),
           sprintf("Predicting the training mean has expected error %.4f, or (1 + SNR)(1 + 1/n).",
                   mean_risk),
           "<!-- results:end -->")

readme <- readLines("README.md")
a <- grep("<!-- results:start -->", readme, fixed = TRUE)
b <- grep("<!-- results:end -->", readme, fixed = TRUE)
stopifnot(length(a) == 1, length(b) == 1, a < b)
writeLines(c(readme[seq_len(a - 1)], block, readme[-seq_len(b)]), "README.md")

summ$label <- factor(methods[summ$comparator], levels = rev(methods))
summ$SNR <- paste("SNR", summ$snr)
summ$dimension <- paste(summ$p, "predictors")
summ$dimension <- factor(summ$dimension, levels = unique(summ$dimension))
g <- ggplot(summ, aes(mean, label)) +
  geom_vline(xintercept = 0, colour = "grey55") +
  geom_segment(aes(x = mean - half, xend = mean + half, yend = label),
               linewidth = 0.7, colour = "#276687") +
  geom_point(size = 2, colour = "#114263") +
  facet_grid(SNR ~ dimension, switch = "y") +
  labs(title = "When does averaging the beam lower prediction error?",
       subtitle = "Negative values favor the equal-weight beam average.",
       x = "Relative test error of beam average minus comparator", y = NULL,
       caption = "Points show paired means. Lines show pointwise 95% Monte Carlo intervals.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        strip.text = element_text(face = "bold"),
        strip.text.y.left = element_text(angle = 0),
        strip.placement = "outside",
        axis.text = element_text(colour = "grey20"),
        plot.title.position = "plot",
        plot.caption.position = "plot",
        plot.caption = element_text(hjust = 0))
ggsave("figures/rte.png", g, width = 9, height = 7, dpi = 150, bg = "white")
