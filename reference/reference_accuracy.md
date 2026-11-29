# Accuracy of the reference standard in each response profile

Gives the posterior sensitivity and specificity of the reference
standard in the subjects of each response profile, when they are allowed
to differ across profiles.

## Usage

``` r
reference_accuracy(fit, level = 0.95)
```

## Arguments

- fit:

  A model fitted with
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
  with `reference = imperfect(dependence = "test")` or
  `reference = imperfect(dependence = "profile")`.

- level:

  Probability of the equal-tailed credible intervals, a single number in
  (0, 1). Default `0.95`.

## Value

A data frame with two rows per response profile, `Se[reference](t)` and
`Sp[reference](t)`, with the profile written as `(0,1)`, and columns
`quantity`, `mean`, `median`, `lower`, `upper` (equal-tailed credible
interval) and `identified` (always `FALSE`).

## Details

Let \\T\\ be the response profile of the tests, \\D\\ the disease status
and \\R\\ the result of the reference standard. In the subjects with
profile \\t\\, the sensitivity of the reference standard is \\Se\_{R,t}
= P(R = 1 \mid D = 1, T = t)\\ and its specificity \\Sp\_{R,t} = P(R = 0
\mid D = 0, T = t)\\. They differ across profiles when the reference
standard and the tests are dependent given the disease, for example when
the cases that a test misses are also harder for the reference standard
(Dendukuri and Joseph, 2001):

- with `imperfect(dependence = "test")`, \\\mathrm{logit}\\Se\_{R,t} =
  \mu_1 + \sum_k \gamma\_{1,k} t_k\\ and \\\mathrm{logit}(1 - Sp\_{R,t})
  = \mu_0 + \sum_k \gamma\_{0,k} t_k\\, where \\\gamma\_{d,k}\\ is the
  log odds ratio between the reference standard and test \\k\\ in class
  \\d\\;

- with `imperfect(dependence = "profile")`, each profile has its own
  pair, drawn from a common distribution around a typical sensitivity
  and specificity.

The data do not identify these quantities: what is concluded about them
comes from the priors of
[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md)
(Gustafson, 2015). The sensitivity and specificity of the reference
standard over all subjects, \\\sum_t \theta\_{1,t} Se\_{R,t}\\ and
\\\sum_t \theta\_{0,t} Sp\_{R,t}\\, with \\\theta\_{d,t} = P(T = t \mid
D = d)\\, are the rows `Se[reference]` and `Sp[reference]` of
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md).

## References

Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the
conditional dependence between multiple diagnostic tests. *Biometrics*,
57(1), 158–167.
[doi:10.1111/j.0006-341X.2001.00158.x](https://doi.org/10.1111/j.0006-341X.2001.00158.x)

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
                    verification_prob = c(0.3, 0.9, 0.9, 1),
                    reference_sensitivity = c(0.85, 0.9, 0.9, 0.95),
                    reference_specificity = 0.98)
d <- baysesp_data(d, tests = c("A", "B"), reference = "reference")
#> verified subjects (reference not NA): 1080
m <- saturated(reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
                                     specificity_prior = prior_beta(0.98, 100),
                                     dependence = "test",
                                     dependence_prior = prior_normal(0, 0.5)))
fit <- baysesp(d, m, seed = 1)
reference_accuracy(fit)
#>             quantity      mean    median     lower     upper identified
#> 1 Se[reference](0,0) 0.9021068 0.9062646 0.8204579 0.9632704      FALSE
#> 2 Sp[reference](0,0) 0.9854105 0.9857896 0.9698071 0.9977403      FALSE
#> 3 Se[reference](1,0) 0.9234894 0.9276115 0.8423142 0.9780598      FALSE
#> 4 Sp[reference](1,0) 0.9878835 0.9896316 0.9676583 0.9984157      FALSE
#> 5 Se[reference](0,1) 0.9239254 0.9286907 0.8419833 0.9783491      FALSE
#> 6 Sp[reference](0,1) 0.9877393 0.9896331 0.9660620 0.9983293      FALSE
#> 7 Se[reference](1,1) 0.9421921 0.9426003 0.8923318 0.9861539      FALSE
#> 8 Sp[reference](1,1) 0.9898349 0.9921097 0.9672256 0.9988729      FALSE
# }
```
