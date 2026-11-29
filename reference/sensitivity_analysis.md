# Sensitivity analysis for the parameters that are not identified

Shows how the accuracy of the tests changes with the parameters of the
saturated model that are not identified: the odds ratio of verification
between diseased and healthy subjects (set with `verification = mnar()`
in the model), the prior on the proportion of diseased in the
never-verified profiles (Buzoianu and Kadane, 2008) and the accuracy of
the reference standard. For the saturated model no new fit is needed:
these parameters do not enter the likelihood (Gustafson, 2015), so the
draws of the identified parameters are reused and only the values of the
parameters that are not identified are changed.

## Usage

``` r
sensitivity_analysis(
  fit,
  odds_ratios = NULL,
  unverified_priors = NULL,
  reference = NULL,
  rules = NULL,
  level = 0.95,
  ...
)
```

## Arguments

- fit:

  A model fitted with
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md).

- odds_ratios:

  Values of the odds ratio of verification between diseased and healthy
  subjects with the same profile, \\\exp(\beta)\\: a numeric vector of
  one or more positive finite numbers, each giving one scenario; 1 means
  that verification does not depend on the disease (missing at random).
  `NULL` (the default) keeps the assumption of the fitted model.

- unverified_priors:

  Alternative priors on the proportion of diseased in the never-verified
  profiles: a single prior on a probability, or a non-empty list whose
  elements are each a prior, or a list with one prior per never-verified
  profile, each giving one scenario. Allowed only when some profile is
  never verified. `NULL` (the default) keeps the prior of the fitted
  model.

- reference:

  Alternative reference standards: one reference standard, such as
  [`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.md),
  `imperfect(sensitivity = 0.9, specificity = 0.98)` or
  `imperfect(sensitivity_prior = , specificity_prior = )` with
  `dependence = "none"`, or a list of them, such as the result of
  [`reference_grid()`](https://giovannitinervia9.github.io/baysesp/reference/reference_grid.md).
  `NULL` (the default) keeps the reference standard of the fitted model.
  Available for the saturated model fitted with `reference = perfect()`
  only.

- rules:

  Rules, see
  [`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.md).
  By default the individual tests, as in
  [`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md).

- level:

  Probability of the equal-tailed credible intervals, a single number in
  (0, 1). Default `0.95`.

- ...:

  For the structured models, arguments passed to
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
  for the new fits, such as `chains` and `seed`.

## Value

A data frame with the columns `odds_ratio` (`NA` when it follows the
prior of a model with `verification = mnar()`) and `unverified_prior`,
which describe the assumptions; with `reference`, the columns
`reference` (a description of the reference standard), `discarded` (the
proportion of posterior draws left out as not compatible with it) and
`pareto_k` (of the weights; `NA` for a perfect reference standard, which
needs none); then the columns of
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md)
or
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.md),
without `identified`.

## Details

For the structured models
([`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md),
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md))
the odds ratio enters the likelihood, so the model is fitted again for
each value, with the odds ratio fixed; the never-verified profiles have
no separate prior to change.

The odds ratio is fixed at each value of `odds_ratios`: with a grid of
values this is a tipping-point analysis, which shows at which odds ratio
a conclusion changes (Kosinski and Barnhart, 2003b). With
`odds_ratios = NULL` the odds ratio of the fitted model is kept (1 with
`verification = mar()`, the prior `odds_ratio_prior` with
`verification = mnar()`). The new priors in `unverified_priors` are
sampled with the random number generator of R: set the seed for
reproducible results.

**Recomputation for the saturated model**. The saturated model
estimates, for each profile \\t\\, its frequency \\\omega_t\\, the
fraction of verified subjects \\v_t\\ and the proportion of diseased
among them \\\phi^{(1)}\_t\\. With odds ratio of verification \\OR =
\exp(\beta)\\, the proportion of diseased among the unverified is
\\\phi^{(0)}\_t = \mathrm{expit}(\mathrm{logit}(\phi^{(1)}\_t) -
\beta)\\: with \\OR \> 1\\ the unverified are less often diseased than
the verified (Kosinski and Barnhart, 2003a). The proportion of diseased
in the profile is then \$\$\psi_t = v_t\\ \phi^{(1)}\_t + (1 - v_t)\\
\phi^{(0)}\_t,\$\$ or \\\psi_t = q_t\\, drawn from the prior, for a
never-verified profile. From these, \\\pi = \sum_t \omega_t \psi_t\\,
\\\theta\_{1,t} = \omega_t \psi_t / \pi\\ and \\\theta\_{0,t} = \omega_t
(1 - \psi_t) / (1 - \pi)\\, and the accuracy measures below.

**Reference standard.** With `reference`, the accuracy of the reference
standard changes too, again without a new fit. Among the verified
subjects of profile \\t\\, the data estimate the proportion of positive
reference results, \\\rho_t\\; with a reference standard of sensitivity
\\Se\_{Ref}\\ and specificity \\Sp\_{Ref}\\, the same in every profile,
the proportion of diseased among them is \$\$\phi^{(1)}\_t =
\frac{\rho_t - (1 - Sp\_{Ref})}{Se\_{Ref} + Sp\_{Ref} - 1}.\$\$ The
model must be fitted with `reference = perfect()`, so that \\\rho_t\\ is
the proportion of diseased of the fit; a model fitted with
`reference = imperfect()` restricts \\\rho_t\\ to the values compatible
with its reference standard, and is not accepted. Each posterior draw of
\\\rho\\ is paired with the fixed values of the reference standard, or
with values drawn from its priors, and the pairs that give some
\\\phi^{(1)}\_t\\ outside 0 and 1 are left out: they are not compatible
with the data. The fit has `positive_prior` on \\\rho_t\\, a model with
this reference standard on \\\phi^{(1)}\_t\\: the pairs left are
weighted by the ratio of the two priors, Pareto smoothed (Vehtari et
al., 2024), and resampled. The result is a sample of the posterior that
a fit with `reference = imperfect()` would give, with the same
`positive_prior` (Gustafson, 2015). When more than 90% of the draws are
left out, the priors contradict the data; when the Pareto \\k\\ of the
weights is above 0.7, the weights are unreliable. In both cases a
warning suggests fitting the model with this reference standard instead.
The priors are sampled with the random number generator of R: set the
seed for reproducible results.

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

Each quantity is computed from every posterior draw of \\\pi\\,
\\\theta_0\\ and \\\theta_1\\. The results report its posterior mean and
median and an equal-tailed credible interval with probability `level`.

## References

Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias
in diagnostic test evaluation: A Bayesian approach. *Statistics in
Medicine*, 27(13), 2453–2473.
[doi:10.1002/sim.3099](https://doi.org/10.1002/sim.3099)

Gustafson, P. (2015). *Bayesian Inference for Partially Identified
Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca
Raton, FL.

Kosinski, A. S. and Barnhart, H. X. (2003a). Accounting for nonignorable
verification bias in assessment of diagnostic tests. *Biometrics*,
59(1), 163–171.
[doi:10.1111/1541-0420.00019](https://doi.org/10.1111/1541-0420.00019)

Kosinski, A. S. and Barnhart, H. X. (2003b). A global sensitivity
analysis of performance of a medical diagnostic test when verification
bias is present. *Statistics in Medicine*, 22(17), 2711–2721.
[doi:10.1002/sim.1517](https://doi.org/10.1002/sim.1517)

Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent
errors in the assessment of diagnostic test performance. *Statistics in
Medicine*, 16(19), 2157–2175.
[doi:10.1002/(SICI)1097-0258(19971015)16:19\<2157::AID-SIM653\>3.0.CO;2-X](https://doi.org/10.1002/%28SICI%291097-0258%2819971015%2916%3A19%3C2157%3A%3AAID-SIM653%3E3.0.CO%3B2-X)

Vacek, P. M. (1985). The effect of conditional dependence on the
evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968.
[doi:10.2307/2530967](https://doi.org/10.2307/2530967)

Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024).
Pareto smoothed importance sampling. *Journal of Machine Learning
Research*, 25(72), 1–58.

## Examples

``` r
# \donttest{
set.seed(1)
d <- simulate_study(n = 2000, prevalence = 0.2,
                    sensitivity = c(A = 0.9, B = 0.8),
                    specificity = c(A = 0.85, B = 0.95),
                    verification_prob = c(0.2, 0.9, 0.9, 1), odds_ratio = 2)
d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
fit <- baysesp(d, seed = 1)
sensitivity_analysis(fit, odds_ratios = c(1, 1.5, 2, 3))
#>    odds_ratio unverified_prior   quantity      mean    median     lower
#> 1         1.0             <NA> prevalence 0.2082591 0.2080709 0.1894639
#> 2         1.0             <NA>      Se[A] 0.8766916 0.8787604 0.8275592
#> 3         1.0             <NA>      Sp[A] 0.8435308 0.8436813 0.8243379
#> 4         1.0             <NA>     PPV[A] 0.5957089 0.5956340 0.5566423
#> 5         1.0             <NA>     NPV[A] 0.9628877 0.9637045 0.9462999
#> 6         1.0             <NA>      Se[B] 0.7660388 0.7674710 0.7128168
#> 7         1.0             <NA>      Sp[B] 0.9449274 0.9451267 0.9332963
#> 8         1.0             <NA>     PPV[B] 0.7852859 0.7857561 0.7438623
#> 9         1.0             <NA>     NPV[B] 0.9387846 0.9393241 0.9219595
#> 10        1.5             <NA> prevalence 0.2048607 0.2048074 0.1866747
#> 11        1.5             <NA>      Se[A] 0.8859295 0.8875585 0.8442745
#> 12        1.5             <NA>      Sp[A] 0.8428676 0.8430644 0.8235968
#> 13        1.5             <NA>     PPV[A] 0.5922506 0.5921630 0.5533201
#> 14        1.5             <NA>     NPV[A] 0.9662589 0.9668728 0.9526021
#> 15        1.5             <NA>      Se[B] 0.7767527 0.7778502 0.7276724
#> 16        1.5             <NA>      Sp[B] 0.9446816 0.9448851 0.9331473
#> 17        1.5             <NA>     PPV[B] 0.7833988 0.7839084 0.7422908
#> 18        1.5             <NA>     NPV[B] 0.9425681 0.9429381 0.9278176
#> 19        2.0             <NA> prevalence 0.2030310 0.2030144 0.1852600
#> 20        2.0             <NA>      Se[A] 0.8908323 0.8920983 0.8525897
#> 21        2.0             <NA>      Sp[A] 0.8424571 0.8426780 0.8231242
#> 22        2.0             <NA>     PPV[A] 0.5902446 0.5902565 0.5511973
#> 23        2.0             <NA>     NPV[A] 0.9680104 0.9685614 0.9557561
#> 24        2.0             <NA>      Se[B] 0.7825439 0.7835213 0.7357278
#> 25        2.0             <NA>      Sp[B] 0.9445141 0.9447034 0.9329883
#> 26        2.0             <NA>     PPV[B] 0.7822419 0.7826422 0.7410765
#> 27        2.0             <NA>     NPV[B] 0.9445694 0.9448936 0.9307915
#> 28        3.0             <NA> prevalence 0.2010891 0.2010991 0.1833801
#> 29        3.0             <NA>      Se[A] 0.8959658 0.8970376 0.8605835
#> 30        3.0             <NA>      Sp[A] 0.8419779 0.8422085 0.8227530
#> 31        3.0             <NA>     PPV[A] 0.5879970 0.5880188 0.5489491
#> 32        3.0             <NA>     NPV[A] 0.9698169 0.9702243 0.9586910
#> 33        3.0             <NA>      Se[B] 0.7886766 0.7893806 0.7439573
#> 34        3.0             <NA>      Sp[B] 0.9443018 0.9445124 0.9327768
#> 35        3.0             <NA>     PPV[B] 0.7808753 0.7813263 0.7394839
#> 36        3.0             <NA>     NPV[B] 0.9466581 0.9469423 0.9338833
#>        upper
#> 1  0.2274110
#> 2  0.9158974
#> 3  0.8615229
#> 4  0.6342974
#> 5  0.9753352
#> 6  0.8130672
#> 7  0.9554821
#> 8  0.8232114
#> 9  0.9527974
#> 10 0.2230972
#> 11 0.9201636
#> 12 0.8607128
#> 13 0.6310227
#> 14 0.9768969
#> 15 0.8205245
#> 16 0.9552080
#> 17 0.8213635
#> 18 0.9551127
#> 19 0.2211536
#> 20 0.9228626
#> 21 0.8602746
#> 22 0.6290428
#> 23 0.9778386
#> 24 0.8249661
#> 25 0.9550033
#> 26 0.8204326
#> 27 0.9564462
#> 28 0.2190163
#> 29 0.9256965
#> 30 0.8598546
#> 31 0.6266913
#> 32 0.9788624
#> 33 0.8298329
#> 34 0.9547948
#> 35 0.8192041
#> 36 0.9578842
# }
```
