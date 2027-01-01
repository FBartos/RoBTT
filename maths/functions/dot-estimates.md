<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Weighted posterior moments and quantiles

[`summary.RoBTT()`](summary.RoBTT.md) uses the same estimators for all population selections.

| | |
| --- | --- |
| Function | `.estimates()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`summary.RoBTT()`](summary.RoBTT.md), [`tt_samples()`](tt_samples.md) |
| Referred to by | [`summary.RoBTT()`](summary.RoBTT.md) |
| Name also occurs in | `summary.RoBTT()` |

## Model and estimand of posterior estimates

For any reported coordinate with values $`x_i`$ and normalized
row masses $`a_i`$ from [`tt_samples()`](tt_samples.md), the empirical posterior gives

```math
\bar x=\sum_i a_i x_i,\quad s=\sqrt{\sum_i a_i(x_i-\bar x)^2},\quad F(t)=\sum_{i:x_i\le t}a_i.
```

For $`0<p\le1`$ report $`Q(p)=\inf\{t:F(t)\ge p\}`$,
with $`Q(0)`$ the smallest supported value. Positive Normal
mass gives an infinite mean of $`\nu`$ and an undefined SD.

## Derivation

1. Prepend the median probability to `probs` and remove duplicates.
   Pass `samples` and `requested` to `BayesTools::bt_summary()`
   for population moments and inverse empirical CDF values.
2. Take the first quantile as `Median`. Match each requested
   probability numerically to restore its original position.

## What must not change

Use the complete weighted sample, including atoms. Quantiles of a
mixture generally differ from averages of component quantiles.

## Decisions

None recorded

## Checks

`tests/testthat/test-review.R` and `tests/testthat/test-ensemble.R`
