# Saturated model

The model with no assumption on the dependence between the tests: the
distribution of the profiles is free within each disease class. It is
written in a transparent parametrization, which separates the identified
parameters from the non-identified ones:

- identified: the frequency of each response profile, the verification
  probability of each profile with at least one verified subject, and
  the proportion of diseased among its verified subjects;

- not identified: the proportion of diseased among the unverified
  subjects of each such profile, which is fixed by the verification
  mechanism, and the proportion of diseased in each never-verified
  profile, whose posterior equals its prior (Gustafson, 2015).

## Usage

``` r
saturated(
  frequency_prior = prior_dirichlet(1),
  verified_prior = prior_beta(0.5, 2),
  positive_prior = prior_beta(0.5, 1),
  unverified_prevalence_prior = NULL,
  verification = mar(),
  reference = perfect()
)
```

## Arguments

- frequency_prior:

  [`prior_dirichlet()`](https://giovannitinervia9.github.io/baysesp/reference/prior_dirichlet.md)
  on the vector of profile frequencies \\\omega = (\omega_1, \dots,
  \omega_J)\\. Its `concentration` is a single positive number, the same
  for every profile, or a vector with one positive value per profile, in
  binary order: the profile with all tests negative comes first, and the
  first test changes fastest (with two tests: (0,0), (1,0), (0,1),
  (1,1)). Default `prior_dirichlet(1)`, the uniform distribution on the
  simplex.

- verified_prior:

  Prior on the verification probability \\v_t\\ of each profile with at
  least one verified subject. The same prior is used, independently, for
  each such profile. A prior on a probability, such as
  [`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.md)
  or
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md),
  acts on \\v_t\\ itself; a prior on the real line, such as
  [`prior_normal()`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.md)
  or
  [`prior_student()`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.md),
  acts on \\\mathrm{logit}\\v_t\\. Default `prior_beta(0.5, 2)`, the
  uniform distribution on (0, 1). Never-verified profiles have no such
  parameter.

- positive_prior:

  Prior on \\\phi^{(1)}\_t = P(D = 1 \mid T = t, V = 1)\\, the
  proportion of diseased among the verified subjects of each profile
  with at least one verified subject. With `reference = perfect()` it is
  also the proportion of positive results of the reference standard,
  \\\rho_t\\; with `reference = imperfect()`, \\\rho_t = s\_{0,t} +
  (s\_{1,t} - s\_{0,t})\\\phi^{(1)}\_t\\. The same prior is used,
  independently, for each such profile, with the same rules as
  `verified_prior`: a prior on a probability acts on the proportion, a
  prior on the real line on its logit. Default `prior_beta(0.5, 1)`, the
  Jeffreys prior Beta(1/2, 1/2). It matters in profiles with few
  verified subjects and almost all of one class, typically the profile
  with all tests negative when few negatives are verified: there the
  uniform `prior_beta(0.5, 2)` pulls \\\phi^{(1)}\_t\\ towards 0.5 more,
  moving diseased subjects into that profile, so that the sensitivities
  are underestimated. In simulations with 5% to 10% of the negatives
  verified, the Jeffreys prior about halved this bias. With an imperfect
  reference the true \\\rho_t\\ of these profiles lies close to
  \\s\_{0,t}\\ or \\s\_{1,t}\\, and a prior on \\\rho_t\\ instead of
  \\\phi^{(1)}\_t\\ underestimated the sensitivities by 0.05 to 0.15
  (validation). With this prior the posterior of
  \\\mathrm{logit}\\\phi^{(1)}\_t\\ can have a long tail, so
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
  uses `adapt_delta = 0.95` for this model.

- unverified_prevalence_prior:

  Prior on \\q_t\\, the proportion of diseased in each never-verified
  profile (a profile with no verified subject). It has no default prior:
  its default `NULL` means that no prior is given. It is required when
  at least one profile is never verified, and
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
  stops with an error if it is missing in that case. Its value can be
  one prior, which applies to every never-verified profile, or a list
  with one prior per never-verified profile, in binary order among those
  profiles (with two tests, if both (0,1) and (1,1) are never verified,
  the list has two elements: the first for (0,1), the second for (1,1)).
  A list of length one is the same as a single prior. Each prior has the
  same allowed classes as `verified_prior`. Its posterior equals its
  prior, so it is an explicit assumption; use
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md)
  to specify it from a plausible value and an upper bound.

- verification:

  Verification mechanism:
  [`mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.md)
  (the default), where verification depends only on the test results, or
  [`mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.md),
  where it also depends on the disease status. See Details for what
  changes.

- reference:

  Reference standard:
  [`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.md)
  (the default), a reference standard without errors, or
  [`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md),
  one that can misclassify. With `reference = perfect()` the result of
  the reference standard is the disease status, which is the case
  described in Details.

## Value

An object of class `saturated`.

## Details

With \\K\\ tests there are \\J = 2^K\\ response profiles \\t\\. For each
profile the model has four parameters:

- \\\omega_t = P(T = t)\\: frequency of the profile among all subjects;

- \\v_t = P(V = 1 \mid T = t)\\: probability that a subject with profile
  \\t\\ is verified;

- \\\phi^{(1)}\_t = P(D = 1 \mid T = t, V = 1)\\: proportion of diseased
  among the verified subjects with profile \\t\\;

- \\\phi^{(0)}\_t = P(D = 1 \mid T = t, V = 0)\\: proportion of diseased
  among the unverified subjects with profile \\t\\.

Let \\n\_{t,1}\\ and \\n\_{t,0}\\ be the numbers of verified diseased
and verified healthy subjects with profile \\t\\, \\u_t\\ the number of
unverified subjects, and \\N_t = n\_{t,1} + n\_{t,0} + u_t\\. The
log-likelihood is \$\$\ell = \sum_t \Big\[N_t \log \omega_t +
(n\_{t,1} + n\_{t,0}) \log v_t + u_t \log(1 - v_t) + n\_{t,1} \log
\phi^{(1)}\_t + n\_{t,0} \log(1 - \phi^{(1)}\_t)\Big\].\$\$ The
unverified subjects enter only through \\N_t\\ and \\u_t\\, because
their disease status is not observed (Begg and Greenes, 1983; Zhou,
1993). The proportion \\\phi^{(0)}\_t\\ does not enter the
log-likelihood: the data carry no information on it (Gustafson, 2015),
so it is determined by the verification mechanism and by
\\\phi^{(1)}\_t\\. A never-verified profile has no verified subject, so
\\v_t = 0\\ and only its first term remains.

With `verification = mar()` (missing at random) verification depends
only on the test results: among subjects with the same profile, verified
and unverified subjects have the same proportion of diseased, so
\\\phi^{(0)}\_t = \phi^{(1)}\_t\\.

With `verification = mnar()` (missing not at random) verification may
also depend on the disease status (Kosinski and Barnhart, 2003a):
\$\$\mathrm{logit}\\\phi^{(0)}\_t = \mathrm{logit}\\\phi^{(1)}\_t -
\beta,\$\$ where \\\beta\\ is the log odds ratio of verification between
diseased and healthy subjects with the same profile. Equivalently,
\\\exp(-\beta)\\ is the odds ratio of disease between unverified and
verified subjects with the same profile: \\\beta \> 0\\ means that the
unverified are less often diseased. There is one \\\beta\\ common to all
profiles with verified subjects, or one per profile with
`verification = mnar(by_profile = TRUE)`. Since \\\beta\\ does not enter
the log-likelihood, its posterior equals its prior, and the results
depend on the assumed value: they should be examined over a range of
plausible values (Gustafson, 2015; Kosinski and Barnhart, 2003b).

The quantities of interest are obtained as follows. For each profile,
\$\$\psi_t = v_t \phi^{(1)}\_t + (1 - v_t) \phi^{(0)}\_t\$\$ is the
proportion of diseased among subjects with profile \\t\\; for a
never-verified profile \\\phi^{(0)}\_t = q_t\\ is the proportion of
diseased in it, so \\\psi_t = q_t\\. Then \$\$\pi = \sum_t \omega_t
\psi_t, \qquad \theta\_{1,t} = \frac{\omega_t \psi_t}{\pi}, \qquad
\theta\_{0,t} = \frac{\omega_t (1 - \psi_t)}{1 - \pi},\$\$ where \\\pi\\
is the prevalence, \\\theta\_{1,t} = P(T = t \mid D = 1)\\ and
\\\theta\_{0,t} = P(T = t \mid D = 0)\\. The sensitivity of a test is
the sum of \\\theta\_{1,t}\\ over the profiles with a positive result
for that test, and its specificity the sum of \\\theta\_{0,t}\\ over the
profiles with a negative result. Under both mechanisms the
never-verified profiles enter \\\pi\\ through \\q_t\\, whose posterior
equals its prior.

**Reference standard and complete verification.** With
`reference = imperfect()` the result of the reference standard \\R\\ on
a verified subject may differ from the disease status: the data
estimate, for each profile with verified subjects, the proportion of
positive reference results \\\rho_t = s\_{0,t} + (s\_{1,t} - s\_{0,t})\\
\phi^{(1)}\_t\\, with \\s\_{d,t} = P(R = 1 \mid D = d, T = t)\\;
`positive_prior` stays the prior on \\\phi^{(1)}\_t\\, and \\\rho_t\\
lies between \\s\_{0,t}\\ and \\s\_{1,t}\\ (Joseph et al., 1995). The
accuracy of the reference standard is not identified: it has fixed
values or priors. When every subject is verified, \\v_t = 1\\ has no
parameter, and `verification = mnar()` is not allowed.

## References

Begg, C. B. and Greenes, R. A. (1983). Assessment of diagnostic tests
when disease verification is subject to selection bias. *Biometrics*,
39(1), 207–215. [doi:10.2307/2530820](https://doi.org/10.2307/2530820)

Gustafson, P. (2015). *Bayesian Inference for Partially Identified
Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca
Raton, FL.

Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of
disease prevalence and the parameters of diagnostic tests in the absence
of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272.
[doi:10.1093/oxfordjournals.aje.a117428](https://doi.org/10.1093/oxfordjournals.aje.a117428)

Kosinski, A. S. and Barnhart, H. X. (2003a). Accounting for nonignorable
verification bias in assessment of diagnostic tests. *Biometrics*,
59(1), 163–171.
[doi:10.1111/1541-0420.00019](https://doi.org/10.1111/1541-0420.00019)

Kosinski, A. S. and Barnhart, H. X. (2003b). A global sensitivity
analysis of performance of a medical diagnostic test when verification
bias is present. *Statistics in Medicine*, 22(17), 2711–2721.
[doi:10.1002/sim.1517](https://doi.org/10.1002/sim.1517)

Zhou, X.-H. (1993). Maximum likelihood estimators of sensitivity and
specificity corrected for verification bias. *Communications in
Statistics – Theory and Methods*, 22(11), 3177–3198.
[doi:10.1080/03610929308831209](https://doi.org/10.1080/03610929308831209)

## Examples

``` r
saturated()
#> <saturated> saturated model, transparent parametrization
#>   frequency_prior:             Dirichlet(concentration = 1)
#>   verified_prior:              Beta(mean = 0.5, precision = 2)
#>   positive_prior:              Beta(mean = 0.5, precision = 1)
#>   unverified_prevalence_prior: none
#>   verification:                mar
#>   reference:                   perfect
saturated(unverified_prevalence_prior = elicit_beta(mean = 0.005, upper = 0.015))
#> <saturated> saturated model, transparent parametrization
#>   frequency_prior:             Dirichlet(concentration = 1)
#>   verified_prior:              Beta(mean = 0.5, precision = 2)
#>   positive_prior:              Beta(mean = 0.5, precision = 1)
#>   unverified_prevalence_prior: Beta(mean = 0.005, precision = 197.8)
#>   verification:                mar
#>   reference:                   perfect
saturated(verification = mnar())
#> <saturated> saturated model, transparent parametrization
#>   frequency_prior:             Dirichlet(concentration = 1)
#>   verified_prior:              Beta(mean = 0.5, precision = 2)
#>   positive_prior:              Beta(mean = 0.5, precision = 1)
#>   unverified_prevalence_prior: none
#>   verification:                mnar
#>   reference:                   perfect
```
