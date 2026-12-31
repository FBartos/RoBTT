<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint density of an independent two-group comparison

The sampler and `.stan_target()` use the same density for each
component of [`RoBTT()`](RoBTT.md). Parameter definitions follow the RoBTT help.

| | |
| --- | --- |
| Stan block | `paired::model` in [inst/stan/paired.stan](../../inst/stan/paired.stan) |
| Refers to | [`.plan()`](dot-plan.md), [`RoBTT()`](RoBTT.md), [`interval_log_mass()`](interval_log_mass.md), [`kernel()`](kernel.md) |
| Referred to by | [`.assemble()`](dot-assemble.md) |

## Model and estimand of the joint target

Before exclusion the groups have means $`m_g`$, SDs $`\sigma_g`$
and independent observations $`Y_{gi}=m_g+s_g Z_{gi}`$.
The standardized errors have a common standard Normal or Student
law with density $`f`$ and CDF $`F`$. Treat the windows
$`[L_g,U_g]`$ and retained sizes $`n_g`$ as fixed inputs.
For SD-based windows the likelihood plugs in the limits estimated
from the original sample and omits the distribution of those limits.
The midpoint is $`\mu=(m_1+m_2)/2`$, the reference variance is
$`v=2/(\sigma_1^{-2}+\sigma_2^{-2})`$, and $`\rho`$ is group
one's fraction of total precision. The standardized effect is

```math
\delta=(m_2-m_1)/S,\qquad S^2=\frac{n_1\sigma_1^2+n_2\sigma_2^2}{n_1+n_2}.
```

For Student errors the excess is $`h=\nu-2>0`$.
The target with respect to the free coordinates `z` is

```math
\log\left[L(y\mid\theta)\prod_{j=1}^P \pi_j(T_j(z_j))\,|T'_j(z_j)|\right],
```

where $`L`$ is the retained data density, $`\pi_j`$ are the
independent priors from [`.plan()`](dot-plan.md), and $`T_j`$ maps to the
physical coordinate selected by `index`.

## Derivation

**Step 1.** Start `theta` at `reference` for fixed values. Its entries are
$`(\mu,v,\delta,\rho)`$ and, only for `K` equal to five, $`h`$.
With $`q(z)=1/(1+e^{-z})`$, finite limits give

```math
T(z)=a+(b-a)q(z),\qquad |T'(z)|=(b-a)q(z)q(-z).
```

Thus `rho_complement` is $`1-b+(b-a)q(-z)`$ for free rho.
For $`a+e^z`$ or $`b-e^z`$ the log absolute derivative is
$`z`$. The identity contributes zero. Add these terms to
the adjusted log priors from [`kernel()`](kernel.md).

**Step 2.** Split precision $`2/v`$ in fractions $`\rho,1-\rho`$.
Taking reciprocal square roots gives `group_sd` and hence `pooled`
by the definition of $`S`$. Solving for the two means gives

```math
\sigma_1^2=\frac{v}{2\rho},\quad \sigma_2^2=\frac{v}{2(1-\rho)},\quad m_{1,2}=\mu\mp\delta S/2.
```

These `group_mean` and SD values are derived quantities with no
additional prior or Jacobian.

**Step 3.** Normal errors have unit variance so $`s_g=\sigma_g`$. For Student
errors $`\mathrm{Var}(Z)=\nu/h`$, hence `s` is
$`\sigma_g\sqrt{h/\nu}`$. For $`r=(y-m_g)/s_g`$ the
Student log density of one observation before truncation is

```math
\log\frac{\Gamma((\nu+1)/2)}{\Gamma(\nu/2)\sqrt{\nu\pi}\,s_g}-\frac{\nu+1}{2}\log(1+r^2/\nu).
```

`student_t_lpdf` sums this over the group's segment of `y`.

**Step 4.** For Normal data the centered residuals sum to zero. With `average`
equal to $`\bar y_g`$ and `ss` equal to $`Q_g=\sum_i(y_{gi}-\bar y_g)^2`$,
expanding the squares gives the untruncated group log density

```math
-n_g[\log(2\pi)/2+\log s_g]-[Q_g+n_g(\bar y_g-m_g)^2]/(2s_g^2).
```

**Step 5.** Subtract the value returned by [`interval_log_mass()`](interval_log_mass.md) from each
retained observation's log density. The group correction is

```math
-n_g\log[F((U_g-m_g)/s_g)-F((L_g-m_g)/s_g)].
```

## What must not change

Use retained `N` as weights on variances. Add two to fixed and free
excess df alike. Keep all density constants for marginal likelihoods.
Apply the support Jacobian once. Removed counts contribute no factor.

## Decisions

None recorded

## Checks

`maths/checks/paired.wl`, `tests/testthat/test-target.R` and
`tests/testthat/test-maths-s2.R`
