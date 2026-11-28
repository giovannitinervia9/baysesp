# Values of the reference accuracy compatible with the data

Gives the smallest sensitivity and the smallest specificity of the
reference standard that are compatible with the data, when the reference
standard has the same accuracy in every response profile. Every pair of
values at or above these limits explains the data equally well; pairs
below them are excluded by the data.

## Usage

``` r
reference_bounds(fit, level = 0.95)
```

## Arguments

- fit:

  A model fitted with
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md):
  a saturated model with `reference = perfect()`, whose proportions of
  diseased among the verified are the proportions of positive reference
  results \\\rho_t\\. A model fitted with `reference = imperfect()`
  restricts \\\rho_t\\ to the values compatible with its reference
  standard, so it is not accepted.

- level:

  Probability of the credible intervals, a single number in (0, 1).
  Default `0.95`.

## Value

A data frame with two rows, `min Se[reference]` and `min Sp[reference]`,
and columns `quantity`, `mean`, `median`, `lower`, `upper` (equal-tailed
credible interval) and `identified` (always `TRUE`).

## Details

Let \\Se_R\\ and \\Sp_R\\ be the sensitivity and the specificity of the
reference standard, the same in every response profile \\t\\, and
\\\phi^{(1)}\_t = P(D = 1 \mid T = t, V = 1)\\ the proportion of
diseased among the verified subjects with profile \\t\\. Among these
subjects, the proportion of positive reference results is \$\$\rho_t =
Se_R\\ \phi^{(1)}\_t + (1 - Sp_R)(1 - \phi^{(1)}\_t),\$\$ a weighted
mean of \\Se_R\\ and \\1 - Sp_R\\, so it lies between them. The data
estimate \\\rho_t\\ for every profile with verified subjects, and a pair
\\(Se_R, Sp_R)\\ gives proportions of diseased between 0 and 1 in all of
them if and only if \$\$Se_R \ge \max_t \rho_t, \qquad Sp_R \ge 1 -
\min_t \rho_t,\$\$ over the profiles with verified subjects. This
rectangle is the identified set of \\(Se_R, Sp_R)\\: the data cannot
tell apart the pairs inside it. For example, if 85% of the verified
subjects positive to both tests are positive to the reference standard,
its sensitivity is at least 0.85: even among diseased subjects only, a
less sensitive reference standard would not give so many positive
results.

The two limits are computed from every posterior draw of \\\rho_t\\, and
their posterior is summarised by its mean and median and an equal-tailed
credible interval with probability `level`. The limits are identified:
they depend on the data alone. The rectangle is narrow when some profile
has almost only positive reference results and another almost only
negative ones, that is, when the tests separate the subjects well
(Gustafson, 2015).

## References

Gustafson, P. (2015). *Bayesian Inference for Partially Identified
Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca
Raton, FL.

## See also

[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md),
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md)

## Examples

``` r
# \donttest{
set.seed(1)
d <- simulate_study(n = 2000, prevalence = 0.2,
                    sensitivity = c(A = 0.9, B = 0.8),
                    specificity = c(A = 0.85, B = 0.95),
                    verification_prob = c(0.2, 0.9, 0.9, 1),
                    reference_sensitivity = 0.95, reference_specificity = 0.98)
d <- baysesp_data(d, tests = c("A", "B"), reference = "reference")
#> verified subjects (reference not NA): 962
# the proportions of positive reference results, from a fit with a perfect
# reference standard
fit <- baysesp(d, seed = 1)
reference_bounds(fit)
#>            quantity      mean    median     lower     upper identified
#> 1 min Se[reference] 0.9076786 0.9083907 0.8720840 0.9379495       TRUE
#> 2 min Sp[reference] 0.9740381 0.9750805 0.9526453 0.9892198       TRUE
# }
```
