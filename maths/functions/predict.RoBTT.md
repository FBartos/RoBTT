<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint posterior prediction for both groups

Generate the next retained observation in each group or return the
corresponding joint inputs from [`tt_samples()`](tt_samples.md).

| | |
| --- | --- |
| Function | `predict.RoBTT()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.predict_group()`](dot-predict_group.md), [`tt_samples()`](tt_samples.md) |
| Referred to by | [`.predict_group()`](dot-predict_group.md), [`tt_samples()`](tt_samples.md) |
| Name also occurs in | none |

## Model and estimand of a predictive pair

Let $`E`$ select a declared alternative, a family or all models.
Write $`f_{gm}^W`$ for the density of group $`g`$ in model
$`m`$ truncated to its fitted window, including when its endpoints
were estimated from the original sample. Conditional independence gives

```math
p(y'_1,y'_2\mid y,E)=\sum_{m\in E}P(m\mid y,E)\int f_{1m}^W(y'_1\mid\theta)f_{2m}^W(y'_2\mid\theta)\,dP(\theta\mid y,m).
```

## Derivation

1. Resample `n` entire rows from the event with [`tt_samples()`](tt_samples.md),
   requesting both means, both SDs and the common df.
2. For `response` call [`.predict_group()`](dot-predict_group.md) separately for each group
   on those same rows. Attach `BayesTools::bt_sample_info()` of
   the sample to identify the shared source.

## What must not change

A pair shares model, chain and iteration. Only the two observation
errors are drawn independently given the row.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-target.R`
