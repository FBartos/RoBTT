<!-- Generated from the code by maths-pages.R. -->
# Models, estimands and derivations of RoBTT

Edit the documentation above each definition in the source files.

**Refers to** and **Referred to by** link functions and descriptors named in documentation.
**Name also occurs in** searches by name. It does not identify calls.
It lists R functions whose bodies or defaults contain the symbol or exact string
(also with a `C_` prefix) and native files containing the unqualified word.
Pages of Stan blocks omit it.

## R/fit.R

| Name | Computes |
| --- | --- |
| [`.assemble()`](functions/dot-assemble.md) | Marginal likelihoods and posterior model probabilities |
| [`.check_equal_groups()`](functions/dot-check_equal_groups.md) | Boundary check for a constant group |
| [`.check_student_ties()`](functions/dot-check_student_ties.md) | Multiplicity limit for Student observations |
| [`RoBTT()`](functions/RoBTT.md) | Fit the crossed two-group models |
| [`update.RoBTT()`](functions/update.RoBTT.md) | Revise prior model probabilities or repeat component fits |

## R/plot.R

| Name | Computes |
| --- | --- |
| [`.parameter_panel()`](functions/dot-parameter_panel.md) | Mixtures of densities and point masses |
| [`.prior_density()`](functions/dot-prior_density.md) | Prior density on the reporting scale |
| [`.diagnostic_panels()`](functions/dot-diagnostic_panels.md) | Within-chain distributions and autocorrelations |

## R/predict.R

| Name | Computes |
| --- | --- |
| [`.predict_group()`](functions/dot-predict_group.md) | Draw a retained observation from one group |
| [`predict.RoBTT()`](functions/predict.RoBTT.md) | Joint posterior prediction for both groups |

## R/specification.R

| Name | Computes |
| --- | --- |
| [`.window()`](functions/dot-window.md) | Resolve the two retention windows |
| [`.observations()`](functions/dot-observations.md) | Retained data and Normal sufficient statistics |
| [`.plan()`](functions/dot-plan.md) | Cross the hypotheses and assign prior laws |
| [`rho2logsdr`](functions/rho2logsdr.md) | Log SD ratio and its derivative |

## R/summary.R

| Name | Computes |
| --- | --- |
| [`tt_samples()`](functions/tt_samples.md) | Project a joint posterior population |
| [`coef.RoBTT()`](functions/coef.RoBTT.md) | Posterior means of effect and precision share |
| [`.bayes_factor()`](functions/dot-bayes_factor.md) | Evidence for a set of models against its complement |
| [`.inclusion_table()`](functions/dot-inclusion_table.md) | Inclusion probabilities and counts |
| [`.estimates()`](functions/dot-estimates.md) | Weighted posterior moments and quantiles |
| [`summary.RoBTT()`](functions/summary.RoBTT.md) | Select populations for posterior inference |
| [`interpret.RoBTT()`](functions/interpret.RoBTT.md) | Interpret inclusion evidence and posterior estimates |

## inst/stan/paired.stan

| Name | Computes |
| --- | --- |
| [`kernel()`](functions/kernel.md) | Scalar prior log densities before truncation |
| [`interval_log_mass()`](functions/interval_log_mass.md) | Retention probability for one group |
| [`paired::model`](functions/paired__model.md) | Joint density of an independent two-group comparison |
