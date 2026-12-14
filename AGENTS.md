# RoBTT

Use the workspace guidance and the matched rewrite of BayesTools. Do not
load an earlier package to interpret a fitted object or recreate a missing
operation. Refit analyses from before schema 2.

- `R/specification.R` owns the data windows, prior laws, hypothesis roles
  and model order. The Normal limit is a family, with a constant at
  infinity only in reporting. Student models use the excess above two
  for both fixed and continuous priors.
- `inst/stan/paired.stan` owns the joint density. Preserve normalizing
  constants and support Jacobians. `R/stan.R` binds the free coordinates
  and translates the joint physical draws. A new Stan model requires a
  **clean** installation so the generated header is recompiled.
- `R/fit.R` owns fit and storage policy. The fitted population has a
  single immutable identity. Summaries, prediction and plots select from
  that population. An occurrence always contains both groups.
- Prepare all plotting data before opening a device. A renderer takes
  only the detached panel and display preferences.

Check the installed package with the source test suite. Run
`tests/scenarios/rewrite/ttests.R` separately. Historical plots, results
and vignettes are retained as release references. Run development checks
without building vignettes. Never approve new snapshots automatically.
