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

1. Divide `prior_weights` by their maximum and then by the sum of
   the scaled weights. The maximum cancels, giving
   $`w'_m=a_m/\sum_k a_k`$. Otherwise keep the saved probabilities.
2. Only requested refits replace component results. Pass `weights`
   and `results` to [`.assemble()`](dot-assemble.md). The normalizer of the prior
   weights cancels in the posterior ratio.

## What must not change

Changing only model weights leaves every conditional posterior and
evidence estimate intact, including those now given zero weight.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
