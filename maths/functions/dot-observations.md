<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Retained data and Normal sufficient statistics

[`RoBTT()`](RoBTT.md) supplies these records to each model in the comparison.

| | |
| --- | --- |
| Function | `.observations()` in [R/specification.R](../../R/specification.R) |
| Refers to | [`.window()`](dot-window.md), [`RoBTT()`](RoBTT.md) |
| Referred to by | [`.window()`](dot-window.md), [`RoBTT()`](RoBTT.md) |
| Name also occurs in | `RoBTT()` |

## Model and estimand of the retained sample

For independent Normal or Student observations in group $`g`$,
condition on the interval from [`.window()`](dot-window.md). For the retained set
$`I_g`$ return `N`, `average` and `ss` given by

```math
n_g=|I_g|,\qquad \bar y_g=\sum_{i\in I_g}y_i/n_g,\qquad Q_g=\sum_{i\in I_g}(y_i-\bar y_g)^2.
```

Student models also need the retained individual observations.

## Derivation

**Step 1.** `keep` includes both endpoints. Count its complement in `removed`.
For supplied summaries use $`Q=(n-1)d^2`$ from the definition
of sample SD $`d`$, with $`Q=0`$ for a singleton.

**Step 2.** To check a bounded summary, measure distances from the nearer
endpoint in units of `width` $`w=U-L`$. Their mean is
$`p=\min(\bar y-L,U-\bar y)/w`$. At fixed sum $`np`$,
moving two interior values apart increases their sum of squares.
A maximizer thus has `k` ones, one remainder `r` if positive,
and zeros elsewhere, where $`k=\lfloor np\rfloor,\ r=np-k`$.

**Step 3.** Subtract the squared mean term and rescale to obtain `ss_max`.

```math
Q_{\max}=w^2[k+r^2-np^2]=\frac{w^2}{n}[k(n(1-2p)+k)+(n-1)r^2].
```

With one finite endpoint at distance $`a`$ from the mean,
concentrate the total distance $`na`$ in one value. This gives
$`Q_{\max}=(na)^2-na^2=n(n-1)a^2`$.

## What must not change

Summaries already describe retained data. The Normal likelihood uses
the raw sample density reconstructed from the summaries.

## Decisions

None recorded

## Checks

`maths/checks/paired.wl`, `tests/testthat/test-compatibility.R` and
`tests/testthat/test-target.R`
