<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log SD ratio and its derivative

[`.parameter_panel()`](dot-parameter_panel.md) and [`.prior_density()`](dot-prior_density.md) use this transformation.

| | |
| --- | --- |
| Descriptor | `rho2logsdr` in [R/specification.R](../../R/specification.R) |
| Refers to | [`.parameter_panel()`](dot-parameter_panel.md), [`.prior_density()`](dot-prior_density.md) |
| Referred to by | [`.parameter_panel()`](dot-parameter_panel.md), [`.prior_density()`](dot-prior_density.md) |
| Name also occurs in | `.parameter_panel()`, `.prior_density()`, `.quantity_support()` |

## Model and estimand of the log SD ratio

With group one's share of precision $`\rho`$, the ratio of
variances is $`\sigma_2^2/\sigma_1^2=\rho/(1-\rho)`$.

## Derivation

Taking half its log gives `fun`, solving for the share gives `inv`,
and differentiating with respect to the share gives `jac`.

```math
x=\log(\sigma_2/\sigma_1)=\tfrac12[\log\rho-\log(1-\rho)],\quad \rho=(1+e^{-2x})^{-1},\quad \frac{dx}{d\rho}=\frac{1}{2\rho(1-\rho)}.
```

## What must not change

The prior density on the new scale divides by this forward derivative.

## Decisions

None recorded

## Checks

`maths/checks/paired.wl` and `tests/testthat/test-plots.R`
