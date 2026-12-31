<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Draw a retained observation from one group

[`predict.RoBTT()`](predict.RoBTT.md) applies inverse probability sampling to each row.

| | |
| --- | --- |
| Function | `.predict_group()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`predict.RoBTT()`](predict.RoBTT.md) |
| Referred to by | [`predict.RoBTT()`](predict.RoBTT.md) |
| Name also occurs in | `predict.RoBTT()` |

## Model and estimand of a retained response

For one posterior draw, $`Y=\mu+sZ`$ has population SD $`\sigma`$.
The CDF $`F`$ of $`Z`$ is standard Student with $`\nu>2`$
or standard Normal for $`\nu=\infty`$. Given retention in
$`[L,U]`$, the CDF within the window is

```math
P(Y\le y\mid L\le Y\le U,\theta)=\frac{F((y-\mu)/s)-F((L-\mu)/s)}{F((U-\mu)/s)-F((L-\mu)/s)}.
```

## Derivation

**Step 1.** Divide `sigma` by the SD of $`Z`$ to get `scale`,
$`s=\sigma\sqrt{(\nu-2)/\nu}`$ for Student and
$`s=\sigma`$ for Normal. Standardize the limits to `lower`
and `upper`. When `lower` is nonnegative, symmetry permits
sampling $`-Z`$ between the negated, exchanged endpoints.

**Step 2.** On this working interval `lo, hi` set $`a=F(\mathrm{lo})`$
and $`b=F(\mathrm{hi})`$. Equating the conditional CDF to
`u` uniform on $`(0,1)`$ requires probability $`a+u(b-a)`$.
With `lp` and `hp` the log endpoints, `p` is

```math
\log b+\log[u+(1-u)\exp(\log a-\log b)].
```

**Step 3.** `stats::qt()` inverts the log probability. Undo `mirror` and return
$`\mu\pm sF^{-1}(\exp p)`$ using minus for reflected draws.

## What must not change

Use the same window and sampling scale as the fitted likelihood.
The supplied df already include the shift of two.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-s2.R` and `tests/testthat/test-target.R`
