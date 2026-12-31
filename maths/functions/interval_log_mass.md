<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Retention probability for one group

The likelihood uses this normalizer once per retained observation.

| | |
| --- | --- |
| Stan function | `interval_log_mass()` in [inst/stan/paired.stan](../../inst/stan/paired.stan) |
| Refers to | none |
| Referred to by | [`paired::model`](paired__model.md) |
| Name also occurs in | `inst/stan/paired.stan` |

## Model and estimand of window mass

For $`Y=\mu+sZ`$ with standard Normal or standard Student
$`Z`$ of CDF $`F`$, compute $`\log P(L\le Y\le U)`$.

## Derivation

**Step 1.** Set $`a=(L-\mu)/s,\ b=(U-\mu)/s`$. Symmetry gives

```math
P(L\le Y\le U)=F(b)-F(a)=F(-a)-F(-b).
```

**Step 2.** For two finite ends, use $`(-b,-a)`$ as `low` and `high` when
$`L\ge\mu`$, otherwise $`(a,b)`$. Apply `log_diff_exp(hi, lo)`
to their log CDFs in descending order. With only one finite end,
ignore the placeholder `low` and return $`\log F(-a)`$ for a
lower limit or $`\log F(b)`$ for an upper limit.

**Step 3.** For Student $`\nu=2+\mathrm{theta}_5`$, the density is even,
so $`f'(0)=0`$. Near zero `student_log_probability()` uses
$`F(x)=1/2+xf(0)+O(x^3)`$ before taking logs.

## What must not change

Use the likelihood scale, including the Student variance correction.
An unbounded window has log mass zero and bypasses this function.

## Decisions

None recorded

## Checks

`tests/testthat/test-target.R` and `tests/testthat/test-maths-s2.R`
