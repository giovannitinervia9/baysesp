# Imperfect reference standard

`imperfect()` is the assumption that the reference standard can
misclassify: its result \\R\\ on a verified subject may differ from the
disease status \\D\\. Its accuracy is either known, given as two fixed
values, or uncertain, given as priors.

## Usage

``` r
imperfect(
  sensitivity = NULL,
  specificity = NULL,
  sensitivity_prior = NULL,
  specificity_prior = NULL,
  dependence = c("none", "test", "profile"),
  dependence_prior = NULL,
  heterogeneity_prior = NULL
)
```

## Arguments

- sensitivity, specificity:

  Known sensitivity and specificity of the reference standard: two
  single numbers in (0, 1\] with `sensitivity + specificity > 1`. With
  both equal to 1 the model fitted is the same as with
  `reference = perfect()`, but the results are still those of a
  reference standard with assumed accuracy (for example, no quantity is
  marked as identified): use `reference = perfect()` for a reference
  standard without errors. Default `NULL`, meaning that they are not
  given. Give both of them, or `sensitivity_prior` and
  `specificity_prior`, but not both pairs. Fixed values are allowed only
  with `dependence = "none"`.

- sensitivity_prior, specificity_prior:

  Priors on the sensitivity and on the specificity of the reference
  standard. Each is a prior on a probability, such as
  [`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.md)
  or
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md);
  priors on the real line are not accepted. Their meaning depends on
  `dependence` (see Details). Default `NULL`, meaning that they are not
  given.

- dependence:

  A single string: `"none"` (default), `"test"` or `"profile"`, the
  dependence between the reference standard and the tests given the
  disease (see Details).

- dependence_prior:

  Prior on the log odds ratios \\\gamma\_{d,k}\\ between the reference
  standard and each test. It must act on the real line, such as
  [`prior_normal()`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.md)
  or
  [`prior_student()`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.md).
  It has no default: it is required with `dependence = "test"` and not
  allowed otherwise. `prior_normal(0, 0.5)` is a possible starting
  point: with a sensitivity of 0.90 in the subjects with all tests
  negative, and the constraint \\\gamma\_{1,k} \ge \gamma\_{0,k}\\, it
  puts 95% of the sensitivity with one positive test between about 0.84
  and 0.97.

- heterogeneity_prior:

  Prior on \\\tau_1\\ and \\\tau_0\\, the standard deviations across
  profiles of the logit sensitivity and of the logit specificity of the
  reference standard. It must act on the real line, such as
  [`prior_normal()`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.md)
  or
  [`prior_student()`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.md),
  and is truncated to positive values, so `prior_normal(0, s)` is a
  half-normal. It has no default: it is required with
  `dependence = "profile"` and not allowed otherwise.
  `prior_normal(0, 0.5)` is a possible starting point: with a typical
  sensitivity of 0.90, \\\tau_1 = 0.5\\ puts the sensitivity of 95% of
  the profiles between about 0.77 and 0.96.

## Value

An object of class `imperfect`.

## Details

Let \\T\\ be the response profile of the tests, \\D\\ the disease status
and \\R\\ the result of the reference standard. The accuracy of the
reference standard in the subjects with profile \\t\\ is \$\$s\_{1,t} =
P(R = 1 \mid D = 1, T = t), \qquad s\_{0,t} = P(R = 1 \mid D = 0, T =
t),\$\$ so that its sensitivity is \\s\_{1,t}\\ and its specificity
\\1 - s\_{0,t}\\. The reference standard is assumed better than chance
in every profile, \\s\_{1,t} \> s\_{0,t}\\; without this, the labels
"diseased" and "healthy" could be exchanged.

`dependence` states how \\s\_{d,t}\\ varies across profiles:

- `"none"`: the reference standard is conditionally independent of the
  tests given the disease, so \\s\_{1,t} = Se_R\\ and \\s\_{0,t} = 1 -
  Sp_R\\ for every profile (Joseph et al., 1995). The constraint is
  \\Se_R + Sp_R \> 1\\. `sensitivity_prior` is the prior on \\Se_R\\ and
  `specificity_prior` the prior on \\Sp_R\\.

- `"test"`: the log odds of a positive reference result depend on each
  test result, \$\$\mathrm{logit}\\s\_{d,t} = \mu_d + \sum\_{k=1}^K
  \gamma\_{d,k} t_k,\$\$ where \\\gamma\_{d,k}\\ is the log odds ratio
  between the reference standard and test \\k\\ in class \\d\\
  (Dendukuri and Joseph, 2001). `sensitivity_prior` is the prior on
  \\\mathrm{expit}(\mu_1)\\, the sensitivity in the subjects with all
  tests negative, `specificity_prior` the prior on \\1 -
  \mathrm{expit}(\mu_0)\\, the specificity in the same subjects, and
  `dependence_prior` the prior on each \\\gamma\_{d,k}\\. The constraint
  \\s\_{1,t} \> s\_{0,t}\\ is imposed through \\\mu_1 \> \mu_0\\ and
  \\\gamma\_{1,k} \ge \gamma\_{0,k}\\.

- `"profile"`: each profile has its own sensitivity \\Se\_{R,t}\\ and
  specificity \\Sp\_{R,t}\\, drawn from a common distribution:
  \$\$\mathrm{logit}\\Se\_{R,t} \sim N(m_1, \tau_1^2), \qquad
  \mathrm{logit}\\Sp\_{R,t} \sim N(m_0, \tau_0^2),\$\$ the second
  truncated to \\Sp\_{R,t} \> 1 - Se\_{R,t}\\. `sensitivity_prior` is
  the prior on \\\mathrm{expit}(m_1)\\, the typical sensitivity,
  `specificity_prior` the prior on \\\mathrm{expit}(m_0)\\, the typical
  specificity, and `heterogeneity_prior` the prior on \\\tau_1\\ and
  \\\tau_0\\, truncated to positive values. The deviations of the
  profiles from the typical values are exchangeable: a dependence with a
  direction is expressed by `dependence = "test"`.

The data identify, for each profile with verified subjects, only the
proportion of positive reference results among them, \\\rho_t =
s\_{0,t} + (s\_{1,t} - s\_{0,t})\\\phi^{(1)}\_t\\, where
\\\phi^{(1)}\_t\\ is the proportion of diseased among the verified
subjects with profile \\t\\. The accuracy of the reference standard is
therefore not identified: what is concluded about it comes from the
fixed values or from the priors, which are required and have no default
(Gustafson, 2015).

How much the data still restrict the model depends on `dependence`. A
reference accuracy is compatible with the data only if \\s\_{0,t} \le
\rho_t \le s\_{1,t}\\ in every verified profile. With `"profile"` each
profile has its own \\s\_{1,t}\\ and \\s\_{0,t}\\, so for any proportion
of diseased \\\phi^{(1)}\_t\\ in \\\[0, 1\]\\ there is a reference
accuracy that reproduces \\\rho_t\\: the data give no information on the
accuracy in each profile, and the prevalence, sensitivities,
specificities and predictive values follow entirely from
`sensitivity_prior`, `specificity_prior` and `heterogeneity_prior`. With
`"test"` the inequalities above restrict \\\mu_d\\ and
\\\gamma\_{d,k}\\, but only weakly, especially when the tests are close
to conditionally independent given disease: the log odds of disease
given the profile are then additive in the test results, so a reference
standard whose accuracy changes additively with the tests can reproduce
the data almost as well as the disease does. In that case
`dependence_prior` and the priors on the reference accuracy are
decisive. With a single test (\\K = 1\\) the two levels coincide.
Comparing prior and posterior with
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.md)
and refitting with different priors shows how much the results depend on
them.

## References

Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the
conditional dependence between multiple diagnostic tests. *Biometrics*,
57(1), 158–167.
[doi:10.1111/j.0006-341X.2001.00158.x](https://doi.org/10.1111/j.0006-341X.2001.00158.x)

Gustafson, P. (2015). *Bayesian Inference for Partially Identified
Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca
Raton, FL.

Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of
disease prevalence and the parameters of diagnostic tests in the absence
of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272.
[doi:10.1093/oxfordjournals.aje.a117428](https://doi.org/10.1093/oxfordjournals.aje.a117428)

## See also

[`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.md),
[reference_standard](https://giovannitinervia9.github.io/baysesp/reference/reference_standard.md)

## Examples

``` r
imperfect(sensitivity = 0.90, specificity = 0.98)
#> <imperfect> reference standard with known accuracy
#>   sensitivity: 0.9
#>   specificity: 0.98
imperfect(sensitivity_prior = prior_beta(0.90, 100),
          specificity_prior = prior_beta(0.98, 200))
#> <imperfect> reference standard with uncertain accuracy
#>   sensitivity_prior:   Beta(mean = 0.9, precision = 100)
#>   specificity_prior:   Beta(mean = 0.98, precision = 200)
#>   dependence:          none
imperfect(sensitivity_prior = prior_beta(0.90, 100),
          specificity_prior = prior_beta(0.98, 200),
          dependence = "test", dependence_prior = prior_normal(0, 0.5))
#> <imperfect> reference standard with uncertain accuracy
#>   sensitivity_prior:   Beta(mean = 0.9, precision = 100)
#>   specificity_prior:   Beta(mean = 0.98, precision = 200)
#>   dependence:          test
#>   dependence_prior:    Normal(mean = 0, sd = 0.5)
```
