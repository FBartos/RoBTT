<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal likelihoods and posterior model probabilities

[`RoBTT()`](RoBTT.md) and [`update.RoBTT()`](update.RoBTT.md) combine the component fits here.

| | |
| --- | --- |
| Function | `.assemble()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.plan()`](dot-plan.md), [`RoBTT()`](RoBTT.md), [`paired::model`](paired__model.md), [`update.RoBTT()`](update.RoBTT.md) |
| Referred to by | [`.bayes_factor()`](dot-bayes_factor.md), [`RoBTT()`](RoBTT.md), [`tt_samples()`](tt_samples.md), [`update.RoBTT()`](update.RoBTT.md) |
| Name also occurs in | `RoBTT()`, `update.RoBTT()` |

## Model and estimand of model averaging

For independent observations retained within the two group windows,
let $`L_m`$ be the Normal or Student likelihood in [`paired::model`](paired__model.md),
$`\Pi_m`$ the component prior from [`.plan()`](dot-plan.md) and $`w_m`$ the
prior model probability. Integrate over free parameters, evaluating
fixed coordinates at their declared values.

```math
Z_m=\int L_m(y\mid\theta)\,d\Pi_m(\theta),\qquad p_m=P(M=m\mid y)=\frac{w_m Z_m}{\sum_k w_k Z_k}.
```

The posterior of a quantity $`X`$ is the mixture
$`\sum_m p_m P(X\in\cdot\mid y,m)`$.

## Derivation

**Step 1.** Change variables to the free `z` in [`paired::model`](paired__model.md). With joint
log density $`\ell_m`$ including support Jacobians,

```math
Z_m=\int_{\mathbb R^{P_m}}\exp[\ell_m(z)]\,dz.
```

`.fit_component()` sends the complete posterior chains of `z`
and `.stan_target()` to `BayesTools::bt_bridge_draws()` with the
proposal method, iteration limit, repetitions and bridge seed.
`logml` collects the resulting estimates of $`\log Z_m`$.

**Step 2.** Bayes' rule gives unnormalized log probabilities
$`\log w_m+\log Z_m`$. `BayesTools::bt_model_weights()` takes
`logml`, `weights` and `status` for the probability table.

**Step 3.** `BayesTools::bt_ensemble()` takes the joint physical `sources`
and the same log masses. A draw among $`D_m`$ retained draws
of model $`m`$ carries mass $`p_m/D_m`$.

## What must not change

Common improper priors leave an arbitrary common factor in the
evidences. Only ratios within this analysis have meaning. Omit no
positive-weight component on account of a diagnostic warning.
Storage settings preserve the joint population.

## Decisions

None recorded

## Checks

`tests/testthat/test-target.R`, `tests/testthat/test-ensemble.R`
and `tests/testthat/test-compatibility.R`
