<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mixtures of densities and point masses

`prepare_tt_plot()` requests the posterior and optionally the prior
of a reported quantity on the selected scale.

| | |
| --- | --- |
| Function | `.parameter_panel()` in [R/plot.R](../../R/plot.R) |
| Refers to | [`.prior_density()`](dot-prior_density.md), [`rho2logsdr`](rho2logsdr.md), [`tt_samples()`](tt_samples.md) |
| Referred to by | [`.diagnostic_panels()`](dot-diagnostic_panels.md), [`.prior_density()`](dot-prior_density.md), [`rho2logsdr`](rho2logsdr.md) |
| Name also occurs in | `prepare_tt_plot()` |

## Model and estimand of a distribution panel

For the full ensemble or the alternative of `id`, let $`E`$
be the selected models. Write $`b_m`$ for the model probabilities
under the prior or posterior, $`C`$ for models with a continuous
quantity and $`x_m`$ for the fixed values in other models.
The target density and atom probabilities are

```math
a_m=\frac{b_m}{\sum_{k\in E}b_k},\quad f(x)=\sum_{m\in E\cap C}a_m f_m(x),\quad P(X=x)=\sum_{m\in E\setminus C}a_m\mathbf{1}_{x_m=x}.
```

For the log SD ratio apply the transformation in [`rho2logsdr`](rho2logsdr.md)
to the random variable before estimating the density.

## Derivation

1. [`tt_samples()`](tt_samples.md) selects the rows. `BayesTools::bt_sample_info()`
   supplies their model indices and conditional log model masses.
   Exponentiate these for `mass` under the posterior. Normalize
   `prior_weight` separately over the same models for the prior.
2. `BayesTools::bt_sample_masks()` identifies atoms. For continuous
   rows send values, posterior model mass divided by row count
   and overall support to `BayesTools::bt_distribution_range()`.
   `.display_grid()` extends its window half a width on each side,
   clips to support and uses 512 equally spaced points.
3. For each continuous model `.kernel_density()` passes its draws,
   grid and reflection limits to `BayesTools::bt_reflect_kde()`.
   Use law limits for delta and rho, add two for Student df, and
   use the nonnegative half-line for SDs and variance and the real
   line for locations and log ratios. These generic limits can put
   density outside a restricted midpoint, variance or log-ratio support.
   Weight the estimates and the analytical curves from [`.prior_density()`](dot-prior_density.md)
   by their respective model probabilities and sum pointwise.
4. `.point_masses()` sums weights at equal display positions.
   With only atoms, the panel places Normal $`\nu=\infty`$ at
   10.96 and labels the largest position `Inf`, merging a Student
   atom at 10.96 or mislabelling one above it.

## What must not change

Keep the continuous mass on its original probability scale.
Do not smooth atoms or use the display position of infinity in
posterior calculations.

## Decisions

None recorded

## Checks

`tests/testthat/test-plots.R` and `tests/testthat/test-review.R`
