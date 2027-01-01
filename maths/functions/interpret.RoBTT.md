<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Interpret inclusion evidence and posterior estimates

Summarize the comparisons returned by [`summary.RoBTT()`](summary.RoBTT.md).

| | |
| --- | --- |
| Function | `interpret.RoBTT()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`summary.RoBTT()`](summary.RoBTT.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the reported comparison

For each alternative with positive prior mass, interpret the inclusion
log Bayes factor $`b=\log B_{10}`$ and report a posterior mean and
central 95% credible interval when available.

## Derivation

1. Among positive-weight models, `.is_standard_comparison()` uses
   the usual labels only if every null and no alternative has the
   reference law (a point at $`\delta=0`$ or $`\rho=1/2`$, or
   Normal errors). Otherwise name the declared roles.
2. Without a competing null, report no test. For finite $`b`$,
   `.interpret_bf_phrase()` treats numerical zero as no evidence.
   The sign gives direction. Evidence is strong for $`|b|>\log 10`$,
   moderate for $`\log 3<|b|\le\log 10`$ and weak otherwise.
3. Use the ensemble mean and quantiles at 0.025 and 0.975. If the
   mean of $`\nu`$ is unavailable or infinite, use its alternative
   row instead. Omit estimates whose selected mean is nonfinite.

## What must not change

Select the mean and both interval limits from the same population.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R` and `tests/testthat/test-ensemble.R`
