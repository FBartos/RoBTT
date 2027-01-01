<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior density on the reporting scale

[`.parameter_panel()`](dot-parameter_panel.md) calls this for each continuous prior curve.

| | |
| --- | --- |
| Function | `.prior_density()` in [R/plot.R](../../R/plot.R) |
| Refers to | [`.parameter_panel()`](dot-parameter_panel.md), [`rho2logsdr`](rho2logsdr.md) |
| Referred to by | [`.parameter_panel()`](dot-parameter_panel.md), [`rho2logsdr`](rho2logsdr.md) |
| Name also occurs in | `.parameter_panel()` |

## Model and estimand of a transformed prior

If a parameter $`Z`$ has normalized prior density $`f`$ and
$`X=T(Z)`$ for increasing $`T`$, the display density is
$`dP(X\le x)/dx`$.

## Derivation

**Step 1.** Differentiate $`P(Z\le T^{-1}(x))`$. With `z` equal to
$`T^{-1}(x)`$, this gives $`f(z)/T'(z)`$.

**Step 2.** For Student degrees of freedom subtract two to recover the
excess. This translation and the identity have unit derivative.
For the log SD ratio, [`rho2logsdr`](rho2logsdr.md) gives

```math
z=(1+\exp(-2x))^{-1},\qquad f_X(x)=2z(1-z)f(z).
```

**Step 3.** Exponentiate `BayesTools::bt_log_density()` of `law` at valid
`z`, dividing by `jac` for the log ratio. The curve is zero
outside the open interval used for evaluation.

## What must not change

Transform the prior density with the inverse Jacobian. Point
probabilities are unchanged by a one-to-one transformation.

## Decisions

None recorded

## Checks

`maths/checks/paired.wl` and `tests/testthat/test-plots.R`
