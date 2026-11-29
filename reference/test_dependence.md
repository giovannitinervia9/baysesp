# Conditional dependence between the tests

Posterior summaries of the dependence between the tests given the
disease status, as estimated (or assumed) by the model. The accuracy
functions, such as
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md),
report the quantities of clinical interest; this function shows the
structure behind them: how strongly two tests tend to agree, beyond what
their sensitivities and specificities imply, among the diseased and
among the healthy.

## Usage

``` r
test_dependence(
  fit,
  measure = c("correlation", "covariance", "odds_ratio", "parameters"),
  level = 0.95
)
```

## Arguments

- fit:

  A fitted model, from
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md).

- measure:

  `"correlation"` (default), `"covariance"`, `"odds_ratio"` or
  `"parameters"`, see Details.

- level:

  Probability of the credible intervals.

## Value

A data frame of class `test_dependence`. For the three measures it has
the columns `class` (`"diseased"` or `"healthy"`), `pair`, `measure`,
`mean`, `median`, `lower`, `upper` and `identified` (as in
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md));
for `"parameters"` the columns `class`, `parameter`, `mean`, `median`,
`lower` and `upper`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it.

## Details

Every model gives the probability \\\theta\_{d,t}\\ of each response
profile \\t\\ among the subjects with disease status \\d\\. For two
tests \\j\\ and \\k\\, let \\p\_{j \mid d}\\ be the probability that
test \\j\\ is positive (the sensitivity for \\d = 1\\, one minus the
specificity for \\d = 0\\) and \\p\_{jk \mid d}\\ the probability that
both are positive. Then

- `"covariance"`: \\p\_{jk \mid d} - p\_{j \mid d} p\_{k \mid d}\\, the
  conditional covariance (Vacek, 1985), which is also the error made on
  the probability that both tests are positive when they are assumed
  independent;

- `"correlation"`: the covariance divided by \\\sqrt{p\_{j \mid d}(1 -
  p\_{j \mid d}) p\_{k \mid d}(1 - p\_{k \mid d})}\\; its largest
  possible value depends on the accuracies of the two tests;

- `"odds_ratio"`: \\p\_{11} p\_{00} / (p\_{10} p\_{01})\\, from the
  two-by-two table of the two tests; 1 means independence, and it does
  not depend on the accuracies.

These measures are computed in the same way for every model, so the
dependence estimated by
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
can be compared with the dependence that
[`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
or
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md)
imply. With `reference = imperfect()` the reference standard is treated
as one more test, with pairs `reference:A`, `reference:B` and so on,
computed from the probability \\s\_{d,t}\\ of a positive reference
result in each profile.

Some pairs are zero by assumption of the model: all the pairs of
`loglinear(interaction_order = 1)`, which assumes conditional
independence, and the reference pairs with `dependence = "none"` or with
known accuracy. They are kept, so that the rows are the same for every
model, and a note lists them.

`measure = "parameters"` returns instead the dependence parameters of
the model, on their own scale:

- [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
  with `interaction_order` of 2 or more: the interactions, log odds
  ratios between two tests given the other tests (and, from order 3, the
  higher-order terms);

- [`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md):
  the loadings and the latent correlations \\b_j b_k / \sqrt{(1 +
  b_j^2)(1 + b_k^2)}\\;

- `reference = imperfect(dependence = "test")`: the log odds ratios
  \\\gamma\_{d,k}\\ between the reference standard and each test;

- `reference = imperfect(dependence = "profile")`: the standard
  deviations \\\tau_d\\ of the reference accuracy across profiles (the
  values for each profile are given by
  [`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.md)).

[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
and `loglinear(interaction_order = 1)` have no dependence parameters, so
with a perfect reference standard they give an error.

## References

Vacek, P. M. (1985). The effect of conditional dependence on the
evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968.
[doi:10.2307/2530967](https://doi.org/10.2307/2530967)

Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the
conditional dependence between multiple diagnostic tests. *Biometrics*,
57(1), 158–167.
[doi:10.1111/j.0006-341X.2001.00158.x](https://doi.org/10.1111/j.0006-341X.2001.00158.x)

## See also

[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md),
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.md)

## Examples

``` r
# \donttest{
set.seed(1)
d <- simulate_study(n = 1000, prevalence = 0.2,
                    sensitivity = c(A = 0.9, B = 0.8),
                    specificity = c(A = 0.85, B = 0.95),
                    verification_prob = c(0.2, 0.9, 0.9, 1))
d <- baysesp_data(d, tests = c("A", "B"), reference = "reference", verified = "verified")
fit <- baysesp(d, seed = 1)
test_dependence(fit)
#> Conditional dependence between tests (correlation): saturated model, transparent parametrization
#>     class pair     measure   mean median  lower upper identified
#>  diseased  A:B correlation -0.091 -0.117 -0.190 0.136       TRUE
#>   healthy  A:B correlation -0.013 -0.016 -0.068 0.061       TRUE
test_dependence(fit, measure = "odds_ratio")
#> Conditional dependence between tests (odds_ratio): saturated model, transparent parametrization
#>     class pair    measure  mean median lower upper identified
#>  diseased  A:B odds_ratio 0.460  0.195 0.000 2.410       TRUE
#>   healthy  A:B odds_ratio 0.868  0.803 0.281 1.878       TRUE
# }
```
