# Bounds for the absolute accuracy when some profiles are never verified

Gives the range of values that the prevalence and the sensitivity and
specificity of each test (or rule) can take, whatever the proportion of
diseased subjects in the response profiles that are never verified.

## Usage

``` r
accuracy_bounds(
  fit,
  rules = fit@data@tests,
  odds_ratio = NULL,
  reference_sensitivity = NULL,
  reference_specificity = NULL,
  level = 0.95
)
```

## Arguments

- fit:

  A model fitted with
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
  and
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
  with `reference = perfect()`: the accuracy of the reference standard
  is given here, not in the model. A model fitted with
  `reference = imperfect()` restricts the proportions of positive
  reference results to the values compatible with its reference
  standard, so it is not accepted.

- rules:

  Rules or test names, see
  [`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.md).
  By default, the individual tests.

- odds_ratio:

  The odds ratio of verification between diseased and healthy subjects
  with the same response profile, \\\exp(\beta)\\: a single positive
  number, or, in `accuracy_bounds()` only, an interval `c(lower, upper)`
  over which the bounds are taken. 1 means that verification does not
  depend on the disease status (missing at random); values above 1 mean
  that the diseased are verified more often. The default, `NULL`, uses 1
  for a model fitted with `verification = mar()`, and gives an error for
  a model fitted with `verification = mnar()`, for which a value must be
  given.

- reference_sensitivity, reference_specificity:

  Sensitivity and specificity of the reference standard
  (`accuracy_bounds()` only): each a single number in (0, 1\], an
  interval `c(lower, upper)`, or `NULL` (the default), which means 1, a
  reference standard without errors. Use `c(0, 1)` for every value
  compatible with the data.

- level:

  Probability of the equal-tailed credible intervals, a single number in
  (0, 1). Default `0.95`.

## Value

A data frame with columns `quantity`, `lower_bound`, `upper_bound`
(posterior medians of the bounds), `lower` and `upper` (the lower
quantile of the lower bound and the upper quantile of the upper bound).

## Details

When some profiles (combinations of test results) are never verified,
the data say nothing about how many diseased subjects they contain, and
the absolute accuracy depends on it. A prior on that proportion gives a
single answer, which rests entirely on the prior (Buzoianu and Kadane,
2008). These bounds instead show what the data alone allow (Gustafson,
2015): the lowest and highest value of each quantity when the proportion
of diseased in the never-verified profiles ranges from 0 to 1. They do
not depend on the prior. Wide bounds mean that the absolute accuracy is
mostly determined by the assumption on the never-verified profiles.

The bounds also depend on the odds ratio of verification between
diseased and healthy subjects with the same profile, which the data
cannot estimate either: they are computed for one fixed value of
`odds_ratio` (by default 1, verification that does not depend on the
disease), or over an interval of values. They can also take into account
a reference standard that misclassifies, with `reference_sensitivity`
and `reference_specificity`. The result gives, for each quantity, the
posterior medians of its two bounds and a credible region for the
interval between them.

**Bounds**. Let \\\psi_t = P(D = 1 \mid T = t)\\ be the proportion of
diseased in profile \\t\\ and \\\omega_t = P(T = t)\\ its frequency. For
a profile with verified subjects \\\psi_t\\ is estimated from the data:
with odds ratio of verification \\OR = \exp(\beta)\\, \\\psi_t = v_t
\phi_t + (1 - v_t)\\\mathrm{expit}(\mathrm{logit}\\\phi_t - \beta)\\,
where \\v_t\\ is the fraction of verified subjects in the profile and
\\\phi_t\\ the proportion of diseased among them (with \\OR = 1\\,
\\\psi_t = \phi_t\\). For a never-verified profile \\\psi_t\\ is
unknown. For a rule \\R\\ that declares no never-verified profile
positive, let \$\$A_R = \sum\_{t: r_R(t) = 1} \omega_t \psi_t, \qquad
B_R = \sum\_{t: r_R(t) = 1} \omega_t (1 - \psi_t),\$\$ the proportions
of subjects who are declared positive and are diseased or healthy, \\c\\
the proportion of diseased subjects with a verified profile and
\\\omega_0\\ the frequency of the never-verified profiles. Then \\Se_R =
A_R / \pi\\ and \\1 - Sp_R = B_R / (1 - \pi)\\, and since \\c \le \pi
\le c + \omega_0\\, \$\$\frac{A_R}{c + \omega_0} \le Se_R \le
\frac{A_R}{c}, \qquad 1 - \frac{B_R}{1 - c - \omega_0} \le Sp_R \le 1 -
\frac{B_R}{1 - c}.\$\$ The upper bound of the sensitivity and the lower
bound of the specificity are the values of the naive analysis that
considers healthy every subject with a never-verified profile; the other
bounds correspond to considering all of them diseased.

The bounds are functions of identified parameters (and of the odds
ratio), so they have a posterior distribution: the result gives their
posterior medians and a credible region that contains the whole
identification interval with probability at least `level` (Gustafson,
2015). For rules that declare a never-verified profile positive the
bounds are `NA`.

**Imperfect reference standard.** When the reference standard can
misclassify, with the same sensitivity \\Se\_{Ref}\\ and specificity
\\Sp\_{Ref}\\ in every profile, the data estimate the proportion
\\\rho_t\\ of positive reference results among the verified subjects of
each profile, and the proportion of diseased among them is \\\phi_t =
(\rho_t - 1 + Sp\_{Ref}) / (Se\_{Ref} + Sp\_{Ref} - 1)\\. The bounds are
then the smallest and largest value of each quantity when, at the same
time, the proportion of diseased in the never-verified profiles ranges
from 0 to 1, \\(Se\_{Ref}, Sp\_{Ref})\\ ranges over the values
compatible with the data, \\Se\_{Ref} \ge \max_t \rho_t\\ and
\\Sp\_{Ref} \ge 1 - \min_t \rho_t\\ (see
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.md)),
restricted to the intervals `reference_sensitivity` and
`reference_specificity`, and the odds ratio ranges over `odds_ratio`.
Every quantity is monotone in the proportion of diseased of each
never-verified profile, so the extremes are at 0 or 1. With
`odds_ratio = 1` each quantity is a ratio of two linear functions of
\\Se\_{Ref}\\ and \\1 - Sp\_{Ref}\\, so the extremes are at the four
corners of the rectangle of their values. With another odds ratio, or an
interval, the extremes can be inside the box: they are found, for every
posterior draw, by evaluating the quantity on a coarse grid of the box
and refining the best point with a local optimization
([`stats::optim()`](https://rdrr.io/r/stats/optim.html)). This takes
about a minute for 4000 draws. Draws for which no value of the reference
accuracy within the intervals given is compatible with the data are left
out, with a warning.

The accuracy is defined for a *rule* \\R\\, which declares a subject
positive or negative from the response profile \\t\\, the vector of the
results of the tests: \\r_R(t) = 1\\ if the profile is declared
positive, 0 otherwise. A single test is the rule "this test is
positive". The quantities depend on the prevalence \\\pi = P(D = 1)\\
and on the distribution of the profiles in the diseased, \\\theta\_{1,t}
= P(T = t \mid D = 1)\\, and in the healthy, \\\theta\_{0,t} = P(T = t
\mid D = 0)\\:

- **sensitivity** (`Se`): \$\$Se_R = P(R \textrm{ positive} \mid D = 1)
  = \sum_t r_R(t)\\ \theta\_{1,t},\$\$ the proportion of diseased
  subjects that the rule declares positive. It is also called the true
  positive rate (TPR);

- **specificity** (`Sp`): \$\$Sp_R = P(R \textrm{ negative} \mid D = 0)
  = 1 - \sum_t r_R(t)\\ \theta\_{0,t},\$\$ the proportion of healthy
  subjects that the rule declares negative; \\1 - Sp_R\\ is the false
  positive rate (FPR);

- **positive predictive value** (`PPV`): \$\$PPV_R = P(D = 1 \mid R
  \textrm{ positive}) = \frac{\pi\\ Se_R}{\pi\\ Se_R + (1 - \pi)(1 -
  Sp_R)},\$\$ the probability that a subject declared positive is
  diseased;

- **negative predictive value** (`NPV`): \$\$NPV_R = P(D = 0 \mid R
  \textrm{ negative}) = \frac{(1 - \pi)\\ Sp_R}{(1 - \pi)\\ Sp_R + \pi\\
  (1 - Se_R)},\$\$ the probability that a subject declared negative is
  healthy.

Sensitivity and specificity describe the rule and do not depend on the
prevalence; the predictive values describe what a result means for a
subject, and change with the prevalence of the population. For combined
rules, such as
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.md),
the accuracy depends on the joint distribution of the tests, not only on
their individual sensitivities and specificities (Torrance-Rynard and
Walter, 1997; Vacek, 1985).

## References

Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias
in diagnostic test evaluation: A Bayesian approach. *Statistics in
Medicine*, 27(13), 2453–2473.
[doi:10.1002/sim.3099](https://doi.org/10.1002/sim.3099)

Gustafson, P. (2015). *Bayesian Inference for Partially Identified
Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca
Raton, FL.

Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent
errors in the assessment of diagnostic test performance. *Statistics in
Medicine*, 16(19), 2157–2175.
[doi:10.1002/(SICI)1097-0258(19971015)16:19\<2157::AID-SIM653\>3.0.CO;2-X](https://doi.org/10.1002/%28SICI%291097-0258%2819971015%2916%3A19%3C2157%3A%3AAID-SIM653%3E3.0.CO%3B2-X)

Vacek, P. M. (1985). The effect of conditional dependence on the
evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968.
[doi:10.2307/2530967](https://doi.org/10.2307/2530967)

## See also

[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.md),
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)

## Examples

``` r
# \donttest{
set.seed(1)
# profile (0,0) is never verified
d <- simulate_study(n = 2000, prevalence = 0.2,
                    sensitivity = c(A = 0.9, B = 0.8),
                    specificity = c(A = 0.85, B = 0.95),
                    verification_prob = c(0, 0.9, 0.9, 1))
d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
fit <- baysesp(d, saturated(unverified_prevalence_prior = elicit_beta(0.03, 0.06)),
               seed = 1)
accuracy_bounds(fit)
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1996510   0.8396443 0.1821340 0.8556048
#> 2      Se[A]   0.2148271   0.9042925 0.1953914 0.9325673
#> 3      Sp[A]   0.2152678   0.8429320 0.1722781 0.8604884
#> 4      Se[B]   0.1909172   0.8044199 0.1723750 0.8423135
#> 5      Sp[B]   0.7366895   0.9473047 0.6866524 0.9574051
accuracy_bounds(fit, odds_ratio = 2)
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1964331   0.8364446 0.1790662 0.8524752
#> 2      Se[A]   0.2130677   0.9079979 0.1937014 0.9354826
#> 3      Sp[A]   0.2171819   0.8408668 0.1754697 0.8585438
#> 4      Se[B]   0.1903834   0.8123386 0.1717604 0.8493934
#> 5      Sp[B]   0.7353439   0.9462202 0.6859756 0.9562702
# }
```
