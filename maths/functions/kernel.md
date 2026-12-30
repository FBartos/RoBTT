<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar prior log densities before truncation

The transformed data and model blocks use the same `kernel()`.

| | |
| --- | --- |
| Stan function | `kernel()` in [inst/stan/paired.stan](../../inst/stan/paired.stan) |
| Refers to | [`.plan()`](dot-plan.md) |
| Referred to by | [`paired::model`](paired__model.md) |
| Name also occurs in | `inst/stan/paired.stan` |

## Model and estimand of a scalar prior

Each free coordinate has a law from [`.plan()`](dot-plan.md). For a proper base
density $`f`$ restricted to $`(a,b)`$, the target there is

```math
\log \pi(x)=\log f(x)-\log \int_a^b f(t)\,dt.
```

The common reference measures are $`d\mu`$ and $`dv/v`$.

## Derivation

**Step 1.** `kind` 1 to 4 use Normal, lognormal (log units), Cauchy and
Student densities with location and scale in `p` and Student df
in slot 3. Kinds 5 to 9 use gamma (shape, rate), inverse gamma
(shape, scale), uniform (limits), beta (shapes) and exponential
(rate). Each log density includes its base normalizer.

**Step 2.** At the prior median $`r`$ from `BayesTools::bt_quantile()`,
`.stan_data()` supplies `BayesTools::bt_log_density()` of the
restricted law. The missing constant is independent of $`x`$.

```math
\mathrm{adjustment}=\log\pi(r)-\log f(r),\qquad \log\pi(x)=\mathrm{adjustment}+\mathrm{kernel}(x).
```

**Step 3.** For kinds 10 and 11 the log kernels are zero and $`-\log v`$.
The references 0 and 1 give zero adjustment. For a beta density,
$`f_{a,b}(\rho)=f_{b,a}(1-\rho)`$ by symmetry of the beta
constant. Reflection retains the original adjustment.

## What must not change

Use the same reference constants across models. A point has mass
one and contributes no continuous density.

## Decisions

None recorded

## Checks

`tests/testthat/test-target.R` and `tests/testthat/test-maths-s2.R`
