# RoBTT

RoBTT compares two independent groups with Bayesian model averaging.
The hypotheses concern a standardized mean difference, unequal precision
and a Student sampling distribution. Each combination is fitted in one
compiled Stan program. Install the matched BayesTools rewrite first.

```r
library(RoBTT)
check_setup(models = TRUE)
fit <- RoBTT(
  x1 = c(-.3, .1, .4, .7, .2, .5),
  x2 = c(.1, .45, .6, .7, .95, .3),
  seed = 41L
)
summary(fit, conditional = TRUE, group_estimates = TRUE)
summary(fit, type = "models")
check_RoBTT(fit)
```

## Joint samples

```r
posterior <- tt_samples(fit, event = "student")
draws <- as.matrix(posterior)
rows <- BayesTools::bt_sample_info(posterior)
stopifnot(all(draws[, "nu"] > 2))
predict(fit, type = "response", n = 100L, seed = 18L)
```

The population stores the chain, iteration, component and mass of every row.
A group contrast and its denominator refer to the same occurrence.
The complete weighted population is the default. Set `n` to obtain a
joint resample for display or posterior prediction. Conditional summaries
use the explicit hypothesis roles. The Normal likelihood has an atom at
infinite degrees of freedom. In Student models the nu prior is on the
excess above two, including for fixed values.

## Models and evidence

BayesTools supplies prior laws, joint sample operations, normal and
Warp-III bridge sampling, convergence diagnostics for the bridge equation
and model weights. Stan supplies the normalized target and the free
parameter draws. No live Stan handles are required after fitting.
Untruncated defaults use common improper priors for the midpoint and
reference variance. Their arbitrary constants cancel in comparisons
within the same analysis. Use proper common priors when absolute
marginal likelihoods are required.

For summary data supply both means, SDs and group sizes with
`prior_nu = NULL`. Truncated raw data use the retained group sizes.
A truncated Student density and its interval probability use the same
scale. The Stan diagnostic table includes divergences and tree depth hits.
Inspect these before interpreting results. For difficult truncated
models, consider `control = set_control(adapt_delta = .99)` and
check whether diagnostics improve.

## Updating an analysis

A pure model-weight update reuses the fitted components. A supplied
sampling setting, including an explicit seed, requests a fresh fit.
With a fixed seed, repeated attempts on the same fit reproduce the same
retry, while a retry of the updated fit advances the affected streams
again. Omitted settings are inherited. Explicit `convergence_checks = NULL`
disables the extra thresholds and leaves Stan's warnings intact.

For a decisive comparison, probabilities below the floating-point
sampling resolution can generate a warning on resampling. Use the full
weighted population to inspect its log weights. An event-specific query
renormalizes weights before sampling.

## Detached plots

```r
panel <- prepare_tt_plot(fit, "rho", transform_rho = TRUE, prior = TRUE)
draw_tt_plot(panel)
draw_tt_plot(panel, "ggplot")
trace <- diagnostics_trace(fit, "delta", plot_type = "data")
```

The numerical panel can be serialized independently of the fit.
Atom probabilities are stored separately from continuous densities.
The shared BayesTools functions `bt_prepare_plot()` and `bt_draw_plot()`
use the same RoBTT routes.

## Migration checks

Fits from older releases must be refitted. Run the package tests on an
installed build and the four original-budget examples in
`tests/scenarios/rewrite/ttests.R` separately. The examples compare the
recorded reference tables without loading archived fit objects.
The historical vignettes and earlier snapshots remain reference material
for the coordinated release.
