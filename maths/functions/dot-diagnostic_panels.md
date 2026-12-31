<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Within-chain distributions and autocorrelations

`prepare_tt_plot()` separates the sampled coordinates by model
and chain before preparing diagnostic curves.

| | |
| --- | --- |
| Function | `.diagnostic_panels()` in [R/plot.R](../../R/plot.R) |
| Refers to | [`.parameter_panel()`](dot-parameter_panel.md) |
| Referred to by | none |
| Name also occurs in | `prepare_tt_plot()` |

## Model and estimand of a chain diagnostic

For a stationary retained chain $`X_1,\ldots,X_n`$ of one model,
the trace shows the reported parameter at each saved iteration.
The density estimates its marginal law. The lag $`k`$
autocorrelation estimates $`\mathrm{Corr}(X_t,X_{t+k})`$.

## Derivation

**Step 1.** Skip coordinates flagged as atoms by `BayesTools::bt_sample_masks()`.
Split rows by the chain from `BayesTools::bt_sample_info()`.
Use its iteration index for the trace.

**Step 2.** For density use `.display_grid()` and `.kernel_density()` as
in [`.parameter_panel()`](dot-parameter_panel.md), with equal weights within each chain.

**Step 3.** For autocorrelation center `x` at the chain mean. Dividing the
empirical lag covariance by the lag-zero covariance cancels
their common divisor $`n`$. `stats::acf()` returns

```math
\hat r_k=\frac{\sum_{t=1}^{n-k}(x_t-\bar x)(x_{t+k}-\bar x)}{\sum_{t=1}^n(x_t-\bar x)^2},\qquad 0\le k\le\min(\mathrm{lags},n-1).
```

## What must not change

Lags count retained draws. Never pair observations across chains
or apply posterior model probabilities to the diagnostics.

## Decisions

None recorded

## Checks

`tests/testthat/test-plots.R` and `tests/testthat/test-maths-s2-acf.R`
