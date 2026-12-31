<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Select populations for posterior inference

Supply model, hypothesis, parameter or diagnostic tables.

| | |
| --- | --- |
| Function | `summary.RoBTT()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.bayes_factor()`](dot-bayes_factor.md), [`.estimates()`](dot-estimates.md), [`.inclusion_table()`](dot-inclusion_table.md) |
| Referred to by | [`.estimates()`](dot-estimates.md), [`.inclusion_table()`](dot-inclusion_table.md), [`interpret.RoBTT()`](interpret.RoBTT.md), [`tt_samples()`](tt_samples.md) |
| Name also occurs in | `.summary_record()` |

## Model and estimand of conditional summaries

For the joint two-group ensemble write $`F_m`$ for the posterior
CDF of a quantity in model $`m`$. On the selected models $`E`$
the posterior CDF is

```math
F_E(t)=\frac{\sum_{m\in E}p_m F_m(t)}{\sum_{m\in E}p_m}.
```

The ensemble uses all models, including nulls. A conditional row
uses the alternative of that parameter. Individual summaries
describe a component fit in isolation, even if later given zero weight.

## Derivation

1. [`.inclusion_table()`](dot-inclusion_table.md) identifies the present alternatives. For
   these coordinates and optional group means and SDs, pass the
   full population to `BayesTools::bt_samples()`.
2. For a conditional row pass `id` as both quantity and event.
   For an individual model pass its own `source` and requested
   coordinates. Send each projection and `probs` to [`.estimates()`](dot-estimates.md).
3. Model comparisons use [`.bayes_factor()`](dot-bayes_factor.md). Diagnostic tables
   reproduce stored parameter and bridge diagnostics.

## What must not change

Group estimates use the untruncated means and SDs inferred from
the retained data. Conditional estimates leave group rows unchanged.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-compatibility.R`
