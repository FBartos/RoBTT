<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior means of effect and precision share

Report two coefficients for `print.RoBTT()`.

| | |
| --- | --- |
| Function | `coef.RoBTT()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`tt_samples()`](tt_samples.md) |
| Referred to by | [`tt_samples()`](tt_samples.md) |
| Name also occurs in | none |

## Model and estimand of the coefficients

Report the full ensemble posterior mean of $`X=(\delta,\rho)`$.

## Derivation

Summing $`\sum_{mi}a_{mi}X_{mi}`$ with the weights of [`tt_samples()`](tt_samples.md)
gives the mean columns from `BayesTools::bt_summary()` on these
two coordinates with no requested quantiles.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R`
