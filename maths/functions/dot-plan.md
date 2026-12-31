<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Cross the hypotheses and assign prior laws

[`RoBTT()`](RoBTT.md) and `check_setup()` use the same component definitions.

| | |
| --- | --- |
| Function | `.plan()` in [R/specification.R](../../R/specification.R) |
| Refers to | [`RoBTT()`](RoBTT.md) |
| Referred to by | [`.assemble()`](dot-assemble.md), [`.check_equal_groups()`](dot-check_equal_groups.md), [`RoBTT()`](RoBTT.md), [`kernel()`](kernel.md), [`paired::model`](paired__model.md) |
| Name also occurs in | `RoBTT()`, `check_setup()` |

## Model and estimand of the prior ensemble

A model $`m`$ chooses one declared role on each of three axes,
effect $`\delta`$, precision share $`\rho`$ and tail family.
Conditional on that model, the midpoint $`\mu`$, reference variance
$`v`$, effect, share and any Student excess $`h=\nu-2`$ have
independent scalar laws. For role weights $`w_{jm}`$,

```math
P(M=m)=\frac{\prod_j w_{jm}}{\sum_k\prod_j w_{jk}}.
```

Default alternatives are Cauchy with center zero and scale
$`1/\sqrt{2}`$, $`\mathrm{Beta}(1,1)`$ and rate-one exponential
on $`h`$. Default nulls fix zero effect, equal precision and
Normal errors. A truncated fit omits the Student alternative by
default. These are the defaults in the RoBTT help.

## Derivation

1. Without truncation the default common measure is
   $`d\mu\,dv/v`$ for $`v>0`$, up to shared constants.
   With truncation the defaults have joint density
   $`e^{-v}/[\pi(1+\mu^2)]`$ on that domain.
2. `.hypotheses()` drops NULL roles. `.check_law()` maps
   `prior_none()` to points at $`0`$ or $`1/2`$ for effect
   or share. On the tail axis it denotes the Normal family.
   Restrict proper laws to the intersection of their supports with
   $`0<\rho<1`$, $`v>0`$ or $`h>0`$ as applicable.
   `BayesTools::prior()` receives the family, parameters, intersected
   limits and unchanged weight for a normalized restricted law.
3. `grid` crosses roles with tail varying fastest. `active` records
   the alternative roles. `log_prior` sums their selected log weights
   including any Normal marker before dropping its coordinate.
4. `.weights()` subtracts the largest log weight from `lp` before
   exponentiating. The common multiplier cancels in `w/sum(w)`.

## What must not change

Role, presence of a point and likelihood family are distinct. A
fixed Student excess receives the same shift as a continuous one.
Only the three hypotheses contribute model weights.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R`, `tests/testthat/test-review.R`
and `tests/testthat/test-compatibility.R`
