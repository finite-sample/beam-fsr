## Beam-averaged forward stepwise regression

Forward stepwise regression commits to one variable at a time. Beam search keeps the `w` best subsets at each size instead of one. This repo asks what to *do* with that beam:

- **Pick its best member.** Use the subset that fits the training data best at each size.
- **Average its members.** A variable's coefficient in the average is its inclusion frequency times its mean coefficient in the models that include it. For example, a variable in three of ten models with a mean coefficient of 2 gets a coefficient of 0.6.

Averaging can help when several models fit almost equally well and make different predictions. For any outcome, the average squared error of the members equals the squared error of their average prediction plus the variance of their predictions (dividing by the number of members). This guarantees an improvement over the mean error of the members whenever they disagree. Whether the average beats the member with the best training fit is an empirical question.

### Algorithm

Inputs: training data `(X, y)` with `p` predictors, a validation set, a beam width `w` (10 here).

1. **Start** with a beam holding the empty model (intercept only).
2. **Grow by one variable**, for `k = 1, 2, …`:
   - For every subset `S` in the beam and every variable `j` not in `S`, form `S ∪ {j}`.
   - Score each candidate by its training residual sum of squares (RSS).
   - Drop duplicates: `{x1, x3}` can be reached from `{x1}` and from `{x3}`.
   - Keep the `w` lowest-RSS candidates as the new beam.
3. **Turn the size-`k` beam into one model.** Fit OLS on each member, then either
   - take the lowest-RSS member (*beam, best member*),
   - average the members' coefficient vectors with equal weights, with a variable a member leaves out counting as 0 (*beam, average*), or
   - weight members by BIC, which for members of equal size is proportional to RSS^(−n/2) (*beam, BIC-weighted average*).
4. **Choose `k`** by validation error.

Width 1 is forward stepwise. With a beam wide enough to hold every subset, picking the best member gives best subset regression and averaging gives complete subset regression. The two search limits are tested against `leaps` (`tests/test_methods.R`).

### Prior art

The question here is narrower than whether model averaging works. Holding the forward search and its width fixed, does averaging the retained models improve prediction?

| Work | Search | Averages? | Difference from this repo |
|---|---|---|---|
| Madigan & Raftery (1994), Occam's window; `BMA::bicreg` | `leaps` exhaustive, or their up/down search | Yes, BIC weights | Not forward stepwise. `bicreg` is capped at about 30 predictors. Available in the extended run. |
| Hans, Dobra & West (2007), shotgun stochastic search | Stochastic add / delete / swap moves | Yes, posterior weights | Stochastic search, not a beam; Bayesian weights |
| Granger & Jeon (2004), thick modeling | None | Yes, trimmed mean of the top models | No search |
| Elliott, Gargano & Timmermann (2013), [complete subset regressions](https://doi.org/10.1016/j.jeconom.2013.04.017) | None: all `k`-subsets | Yes, equal weights | No search. Available in the extended run. |
| Feng & Liu (2020), nested model averaging on the solution path | Lasso / SLOPE path | Yes, across sizes on one path | Lists "step-wise regression, forward regression" as future work |
| [Beam search for feature selection](https://arxiv.org/abs/2203.04350); OKRidge (Liu et al. 2023) | Forward beam | No, best member only | No averaging |
| Xin & Zhu (2012), stochastic stepwise ensembles | Randomized stepwise | Selection frequencies, not predictions | Built for variable selection |
| Breiman (1994), *Bagging Predictors* §5 | Forward stepwise on bootstrap samples | Yes | Averages over resampled data, not over a beam. Available in the extended run. |
| Mentch & Zhou (2020), [randomized forward selection](https://jmlr.csail.mit.edu/papers/volume21/19-905/19-905.pdf#page=19) | Forward search on bootstrap samples with random candidate variables | Yes | Each search follows one path. Here one search retains several subsets at each size. |

### Results

The design is the Hastie, Tibshirani & Tibshirani (2020) simulation (`bestsubset::sim.xy`):

- Each draw has 100 training observations, 100 independent validation observations and five nonzero coefficients, each equal to one.
- With 20 predictors the signals are either evenly spaced or in the first five positions. With 100 predictors they are evenly spaced.
- Predictors have mean zero, unit variance and correlation ρ at a distance of one column, decaying as ρ to the power of the distance. We use ρ ∈ {0, 0.35, 0.7} and signal-to-noise ratios (SNRs) of 0.05, 0.25, 1 and 6.

Each method below picks its model size or tuning values on the validation set. The three beam methods share a width-10 search and may select different sizes. Forward and beam searches consider sizes from 0 to min(p, 50). Relaxed lasso tunes the penalty and the degree of relaxation.

Relative test error is the expected squared prediction error for a new observation divided by the noise variance σ². For a fitted intercept a and slopes b, true slopes β and predictor covariance Σ, it is exactly

**1 + [a² + (b − β)ᵀΣ(b − β)] / σ².**

The true intercept is zero. The true regression function scores 1. A fixed prediction of zero scores 1 + SNR. The fitted intercept-only model predicts the training mean and adds its square divided by σ².

We compare methods on the same draws, with 100 draws per setting at p = 20 and 50 at p = 100. Within each p and SNR, we average equally across the fixed combinations of correlation and coefficient pattern. The intervals measure simulation uncertainty from repeated draws within each combination.

<!-- results:start -->
Each entry is the relative test error of the equal-weight beam average
minus the comparator's error. Negative values favor the beam average.
The ± gives the half-width of a pointwise 95% Monte Carlo interval.

**p = 20** (600 paired draws per SNR)

| Comparator | SNR 0.05 | SNR 0.25 | SNR 1 | SNR 6 |
|---|---|---|---|---|
| Forward stepwise | -0.0166 ± 0.0022 | -0.0231 ± 0.0036 | -0.0025 ± 0.0044 | -0.0004 ± 0.0030 |
| Best beam member | -0.0161 ± 0.0021 | -0.0250 ± 0.0036 | -0.0049 ± 0.0045 | +0.0009 ± 0.0027 |
| BIC-weighted beam | -0.0040 ± 0.0015 | -0.0086 ± 0.0024 | -0.0032 ± 0.0030 | +0.0034 ± 0.0022 |
| Relaxed lasso | -0.0019 ± 0.0016 | +0.0208 ± 0.0029 | +0.0173 ± 0.0043 | +0.0028 ± 0.0036 |

**p = 100** (150 paired draws per SNR)

| Comparator | SNR 0.05 | SNR 0.25 | SNR 1 | SNR 6 |
|---|---|---|---|---|
| Forward stepwise | -0.0045 ± 0.0035 | -0.0338 ± 0.0074 | -0.0008 ± 0.0101 | +0.0031 ± 0.0050 |
| Best beam member | -0.0046 ± 0.0036 | -0.0402 ± 0.0096 | +0.0053 ± 0.0107 | +0.0042 ± 0.0042 |
| BIC-weighted beam | -0.0014 ± 0.0025 | -0.0085 ± 0.0043 | +0.0007 ± 0.0050 | +0.0075 ± 0.0036 |
| Relaxed lasso | -0.0079 ± 0.0042 | +0.0103 ± 0.0070 | -0.0005 ± 0.0152 | -0.0073 ± 0.0083 |

![Paired differences in relative test error](figures/rte.png)

At SNR 0.05 the beam average scores 1.0580 with 20 predictors and 1.0659 with 100.
Predicting the known population mean of zero scores 1.0500.
Predicting the training mean has expected error 1.0605, or (1 + SNR)(1 + 1/n).
<!-- results:end -->

### What the results say

Averaging beats picking the best beam member and ordinary forward stepwise on average at SNRs 0.05 and 0.25 in both dimensions. At SNR 0.05 it also edges out relaxed lasso, but predicting zero does better still. At SNR 0.25 relaxed lasso has lower error than the beam average in both dimensions. At SNR 6, BIC weighting beats equal weighting in both dimensions.

### Reproduce

```sh
Rscript -e 'renv::restore()'
for f in tests/test_*.R; do Rscript "$f"; done
Rscript R/report.R
```

The report rebuilds the tables, figure and [summary](results/summary.csv) from the [3,000 paired draws](results/risks.csv). To regenerate those draws, run `Rscript R/run.R 3` before the report. The argument sets the number of cores. Each replication uses its own random-number stream. The runner checks each saved cell against the design and simulation code before reusing it.

For additional comparisons run `Rscript R/run.R 3 extended`. This slower run writes separate files under `results/raw/extended/`. It adds bagged forward stepwise and complete subset regression (at most 500 sampled subsets per size), plus best subset and `bicreg` at p = 20. The latter uses its own posterior weights without validation tuning. The tables above cover the five methods in the default run.

The previous version of this repo (a Python notebook) chose variables by their test-set error and reported that same error. It has been removed; it is in the git history.
