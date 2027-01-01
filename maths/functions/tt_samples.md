<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Project a joint posterior population

[`summary.RoBTT()`](summary.RoBTT.md), [`coef.RoBTT()`](coef.RoBTT.md), [`predict.RoBTT()`](predict.RoBTT.md) and posterior
panels use the population constructed by [`.assemble()`](dot-assemble.md).

| | |
| --- | --- |
| Function | `tt_samples()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.assemble()`](dot-assemble.md), [`coef.RoBTT()`](coef.RoBTT.md), [`predict.RoBTT()`](predict.RoBTT.md), [`summary.RoBTT()`](summary.RoBTT.md) |
| Referred to by | [`.estimates()`](dot-estimates.md), [`.parameter_panel()`](dot-parameter_panel.md), [`RoBTT()`](RoBTT.md), [`coef.RoBTT()`](coef.RoBTT.md), [`predict.RoBTT()`](predict.RoBTT.md) |
| Name also occurs in | `.parameter_panel()`, `coef.RoBTT()`, `predict.RoBTT()` |

## Model and estimand of posterior rows

For component posterior probabilities $`p_m`$, draw counts
$`D_m`$ and joint values $`X_{mi}`$, the empirical law on
an event $`E`$ of positive mass assigns row $`(m,i)`$ weight

```math
a_{mi}=\frac{\mathbf{1}_{m\in E}p_m}{D_m\sum_{k\in E}p_k}.
```

The event includes all models by default. A parameter name selects
its declared alternative. A family name selects that likelihood.

## Derivation

1. Divide the model probability equally among its rows. Restrict
   to the event and divide by its total mass as above.
2. `BayesTools::bt_samples()` receives the saved `population`,
   `quantities`, validated `event`, `n` and `seed`. A NULL count
   keeps the weighted population. A count requests a resample
   with the same allocation for every column.

## What must not change

Condition before resampling. Every occurrence includes the same
source model, chain and iteration for both groups. Normal rows
report $`\nu=\infty`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
