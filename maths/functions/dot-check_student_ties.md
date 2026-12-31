<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Multiplicity limit for Student observations

[`RoBTT()`](RoBTT.md) screens the retained groups for a collapsing Student scale.

| | |
| --- | --- |
| Function | `.check_student_ties()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`RoBTT()`](RoBTT.md) |
| Referred to by | [`RoBTT()`](RoBTT.md) |
| Name also occurs in | `RoBTT()` |

## Model and estimand of the tie count

For a Student component let $`k`$ be the largest multiplicity in
a group of size $`n>1`$. The RoBTT help limits the fraction of ties
to two thirds, with a stricter bound when the other group consists
of one observation equal to a most frequent value.

## Derivation

**Step 1.** For scale $`s`$ tending to zero at a repeated location, each
matching observation contributes a factor of order $`s^{-1}`$.
At fixed nonzero distance the Student kernel contributes
$`s^{-1}(1+c/s^2)^{-(\nu+1)/2}=O(s^\nu)`$ for $`c>0`$.

**Step 2.** The limiting power as $`\nu`$ decreases to two is
$`2(n-k)-k`$. For comparable scales, a singleton at the same
peak adds a factor of order $`s^{-1}`$. The flag `joined` marks
a singleton matching a value with multiplicity `max_tie`.
Requiring a nonnegative power gives the count rule

```math
3k\le 2n-\mathbf{1}_{\rm joined}.
```

## What must not change

Apply the rule to every Student family, even with fixed degrees of freedom.
The screen can admit infinite evidence when distinct group means approach
distinct observed values as both scales collapse at $`\nu\downarrow 2`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R`
