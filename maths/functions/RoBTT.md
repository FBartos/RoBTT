<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fit the crossed two-group models

Construct the posterior population used by [`tt_samples()`](tt_samples.md).

| | |
| --- | --- |
| Function | `RoBTT()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.assemble()`](dot-assemble.md), [`.check_equal_groups()`](dot-check_equal_groups.md), [`.check_student_ties()`](dot-check_student_ties.md), [`.observations()`](dot-observations.md), [`.plan()`](dot-plan.md), [`tt_samples()`](tt_samples.md) |
| Referred to by | [`.assemble()`](dot-assemble.md), [`.check_equal_groups()`](dot-check_equal_groups.md), [`.check_student_ties()`](dot-check_student_ties.md), [`.observations()`](dot-observations.md), [`.plan()`](dot-plan.md), [`paired::model`](paired__model.md), [`update.RoBTT()`](update.RoBTT.md) |
| Name also occurs in | `.assemble()`, `.diagnostic_panels()`, `.load_worker()`, `is.RoBTT()`, `inst/stan/include/license.stan`, `inst/stan/paired.stan` |

## Model and estimand of the fitted population

Independent Normal or Student groups have a standardized mean
difference, a precision share and a common tail family. Given the
retained data and finite positive component evidences, the target
joint law of model and parameters is

```math
P(m,d\theta\mid y)=\frac{w_m L_m(y\mid\theta)\,d\Pi_m(\theta)}{\sum_k w_k\int L_k(y\mid t)\,d\Pi_k(t)}.
```

## Derivation

1. [`.observations()`](dot-observations.md) resolves the retained sample. A finite endpoint
   selects the truncated defaults in [`.plan()`](dot-plan.md) and removes an
   unspecified Student alternative. [`.check_equal_groups()`](dot-check_equal_groups.md) and
   [`.check_student_ties()`](dot-check_student_ties.md) screen for improper posteriors.
2. `.fit_models()` samples each conditional posterior and estimates
   its normalizer. [`.assemble()`](dot-assemble.md) combines these with the model
   probabilities from `.weights()`.

## What must not change

All candidates use the same retained observations and windows.
Separate chain warnings from model inclusion.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
