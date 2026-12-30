<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence for a set of models against its complement

[`.inclusion_table()`](dot-inclusion_table.md) compares declared roles. `.model_table()`
compares a single model with all the others.

| | |
| --- | --- |
| Function | `.bayes_factor()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.assemble()`](dot-assemble.md), [`.inclusion_table()`](dot-inclusion_table.md) |
| Referred to by | [`.inclusion_table()`](dot-inclusion_table.md), [`summary.RoBTT()`](summary.RoBTT.md) |
| Name also occurs in | `.inclusion_table()`, `.model_table()` |

## Model and estimand of the Bayes factor

For model prior probabilities $`w_m`$ and evidences $`Z_m`$
from [`.assemble()`](dot-assemble.md), let $`A`$ be the models selected by `active`.
The Bayes factor is the ratio of posterior to prior odds

```math
B_{10}=\frac{P(A\mid y)/P(A^c\mid y)}{P(A)/P(A^c)}.
```

## Derivation

**Step 1.** Substitute $`P(m\mid y)\propto w_m Z_m`$. The common
denominator cancels, leaving a ratio of conditional evidences

```math
B_{10}=\frac{Z(A)}{Z(A^c)},\qquad Z(S)=\frac{\sum_{m\in S} w_m Z_m}{\sum_{m\in S}w_m}.
```

**Step 2.** For `mass` equal to $`\log w_m`$, `marginal` subtracts the
log sum of prior masses from that for `mass + logml`.
`.logsum()` uses $`b+\log\sum_i\exp(x_i-b)`$ with `peak`
$`b=\max_i x_i`$, returning minus infinity for zero total.

**Step 3.** `contrast` is the difference of these log evidences.
Negate for `BF01` and exponentiate unless `logBF` is requested.

## What must not change

Preserve relative prior weights within each side. Return NA if
either side has zero prior probability.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-s2.R` and `tests/testthat/test-ensemble.R`
