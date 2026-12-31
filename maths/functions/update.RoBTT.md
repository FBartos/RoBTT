<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Revise prior model probabilities or repeat component fits

Update the posterior population of [`RoBTT()`](RoBTT.md).

| | |
| --- | --- |
| Function | `update.RoBTT()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.assemble()`](dot-assemble.md), [`RoBTT()`](RoBTT.md) |
| Referred to by | [`.assemble()`](dot-assemble.md) |
| Name also occurs in | none |

## Model and estimand of a reweighted fit

For the original models, data and parameter priors, new relative
model weights $`a_m\ge0`$ give posterior probabilities
$`p'_m=a_m Z_m/\sum_k a_k Z_k`$, with component evidences $`Z_m`$.

## Derivation

1. Normalize `prior_weights` of positive total mass to
   $`w'_m=a_m/\sum_k a_k`$, or keep the saved probabilities.
2. A non-NULL `chains`, `iter`, `warmup`, `thin` or `control`, or any
   explicit `seed` (including NULL), requests a fresh fit of all models.
   Otherwise, with no new weights and `refit_failed = TRUE`, retry
   only models flagged by `.component_issues()` under the revised checks.
   Upgrading from `min` to `all` requires refitting every model and,
   for retries, specifying `refit_failed = TRUE` explicitly.
3. Pass the resulting records and probabilities to [`.assemble()`](dot-assemble.md).
   The common prior normalizer cancels in the posterior ratio.

## What must not change

Changing only model weights leaves every conditional posterior and
evidence estimate intact, including those now given zero weight.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
