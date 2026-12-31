<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Boundary check for a constant group

[`RoBTT()`](RoBTT.md) checks for possible divergence of the evidence before fitting.

| | |
| --- | --- |
| Function | `.check_equal_groups()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.plan()`](dot-plan.md), [`RoBTT()`](RoBTT.md) |
| Referred to by | [`RoBTT()`](RoBTT.md) |
| Name also occurs in | `RoBTT()` |

## Model and estimand of the boundary order

For $`n`$ identical observations in one group, consider the limit
in which its SD tends to zero while the other SD stays positive and
finite. Check the power of the evidence integral near that limit
under the prior laws in [`.plan()`](dot-plan.md). The section on
repeated values in the RoBTT help gives the untruncated Normal default
and an example of a restriction.

## Derivation

**Step 1.** Let $`e`$ be the other group's share of precision. The variance
formulas give $`v=2e\sigma_{\rm other}^2`$ and variance
$`v/[2(1-e)]`$ for the constant group. On this path the SD
is of order $`\sqrt e`$.

**Step 2.** At fixed shape, a peak of height of order $`e^{-n/2}`$
has location width of order $`\sqrt e`$. Integration against
a bounded location density gives at most order $`e^{-(n-1)/2}`$.
The peak attains this order if the density stays bounded away
from zero in a neighborhood of the peak.

**Step 3.** A density of order $`x^{r-1}`$ at distance $`x`$ from an
endpoint has boundary order $`r`$. `BayesTools::bt_law_end_asymp()`
takes the law and the relevant side. Use orders $`r`$ for
the share and $`s`$ for `sigma2`. Changing $`v`$ to other
variance at fixed $`e`$ contributes a factor $`2e`$. Thus
the local power integral converges when

```math
\int_0^\epsilon e^{r+s-1-(n-1)/2}\,de<\infty\quad\Longleftrightarrow\quad r+s>(n-1)/2.
```

**Step 4.** `order` uses zero for the inverse variance contribution and
infinity if variance is bounded away from zero. A fixed or
restricted share can exclude this path. For a singleton the
bound after location integration is $`O(1)`$.

## What must not change

Check the upper share endpoint for constant group one and the lower
for group two. Screen an unbounded location prior at the repeated
value separately, except for Normal models with fixed share.
This local calculation concerns one path to the boundary.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R`
