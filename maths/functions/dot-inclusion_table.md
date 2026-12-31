<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inclusion probabilities and counts

`check_setup()` reports prior probabilities. [`summary.RoBTT()`](summary.RoBTT.md)
adds posterior probabilities and Bayes factors.

| | |
| --- | --- |
| Function | `.inclusion_table()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.bayes_factor()`](dot-bayes_factor.md), [`summary.RoBTT()`](summary.RoBTT.md) |
| Referred to by | [`.bayes_factor()`](dot-bayes_factor.md), [`summary.RoBTT()`](summary.RoBTT.md) |
| Name also occurs in | `check_setup()`, `summary.RoBTT()` |

## Model and estimand of hypothesis inclusion

For each tested parameter let $`A`$ contain the models declaring
its alternative. With prior and posterior probabilities $`w_m,p_m`$
the inclusion probabilities are

```math
P(A)=\sum_{m\in A}w_m,\qquad P(A\mid y)=\sum_{m\in A}p_m.
```

The implementation counts every model in $`A`$, including those
with zero prior weight. The public help of
[`summary.RoBTT()`](summary.RoBTT.md) describes its table columns.

## Derivation

1. Sum the role flags in `active` for the count. `only_present` keeps
   axes with at least one positive prior weight in the alternative.
2. Sum `weights` and, if fitted, `posterior` over that mask. Use
   [`.bayes_factor()`](dot-bayes_factor.md) on the same partition. `.model_table()` uses
   singleton masks and the individual probabilities instead.

## What must not change

Membership is by declaration even for a point alternative or a
continuous null. Filtering displayed axes leaves the weights intact.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-compatibility.R`
