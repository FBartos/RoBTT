<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Resolve the two retention windows

[`.observations()`](dot-observations.md) applies the limits. `check_setup()` only asks
whether the specification selects truncated defaults.

| | |
| --- | --- |
| Function | `.window()` in [R/specification.R](../../R/specification.R) |
| Refers to | [`.observations()`](dot-observations.md) |
| Referred to by | [`.observations()`](dot-observations.md) |
| Name also occurs in | `.observations()`, `check_setup()` |

## Model and estimand of retention limits

Each group retains values in a closed interval $`[L_g,U_g]`$.
Use the supplied endpoints, the whole line by default, or distances
of $`k`$ sample SDs from the original sample mean.

## Derivation

**Step 1.** For a common `sigma` concatenate both groups. For `sigma1` and
`sigma2` take each group separately. For the resulting `x` of
length $`n`$, `distance` computes

```math
\bar x=\sum_i x_i/n,\quad d^2=\sum_i(x_i-\bar x)^2/(n-1),\quad (L,U)=(\bar x-kd,\bar x+kd).
```

**Step 2.** Repeat a common interval in both rows of `bounds`. In setup,
a distance or any finite endpoint selects truncation.

## What must not change

Compute the endpoints once before removing observations. The common
sample SD includes between-group variation. Fitting and prediction
hold the estimated limits fixed.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
