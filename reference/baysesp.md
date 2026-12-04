# Bayesian estimation of the accuracy of diagnostic tests

Fits a Bayesian model for the sensitivity and specificity of one or more
binary tests when not all subjects have been verified with the reference
standard (Baker, 1995; Buzoianu and Kadane, 2008; Martinez et al.,
2006). The objects of the model classes passed to `model` contain the
specification of the priors, of the verification mechanism and of the
accuracy of the reference standard.

## Usage

``` r
baysesp(
  data,
  model = saturated(),
  backend = c("rstan", "cmdstanr"),
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = NULL,
  ...
)
```

## Arguments

- data:

  A `baysesp_data` object, created by
  [`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md),
  with the results of the tests and the verification and result of the
  reference standard of each subject. Any other object gives an error.

- model:

  An accuracy model: an object created by one of the model constructors
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
  [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
  or
  [`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md).
  It holds the priors on the model parameters, the verification
  mechanism (`verification = mar()` or `verification = mnar()`) and the
  reference standard (`reference = perfect()` or
  `reference = imperfect()`) given to the constructor. Default
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
  with MAR verification and a reference standard without errors. Any
  other object gives an error.

- backend:

  Stan interface, a single value: `"rstan"` (default) or `"cmdstanr"`.
  With `"rstan"` (Stan Development Team, 2025), the Stan programs are
  the ones compiled when the package is installed, so nothing is
  compiled at run time. With `"cmdstanr"`, each program is compiled the
  first time it is used and the executable is kept in the user cache
  directory, so the first run is slower and later runs reuse the
  compiled program. If `cmdstanr` or CmdStan is not available, `"rstan"`
  is used and a message is printed. The `backend` element of the result
  reports the backend that was actually used. Any other value gives an
  error.

- chains:

  Positive integer, the number of Markov chains, which run
  independently. Default `4`.

- iter_warmup:

  Positive integer, the number of warmup iterations of each chain. The
  warmup iterations adapt the sampler and are then discarded. Default
  `1000`.

- iter_sampling:

  Positive integer, the number of sampling iterations of each chain,
  kept as draws. Default `1000`, which gives `chains * 1000` draws in
  total.

- seed:

  `NULL` (default) or a single whole number between `0` and
  `2147483647`. If `NULL`, a seed is drawn from the random number
  generator of R, so that calling
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before `baysesp()`
  makes the run reproducible. A number is used directly as the seed of
  the sampler.

- ...:

  Further arguments passed to
  [`rstan::sampling()`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html)
  when `backend` is `"rstan"` (for example `cores`, to run the chains in
  parallel, or `control`, for example `list(adapt_delta = 0.95)`), or to
  the `$sample()` method of `cmdstanr` when `backend` is `"cmdstanr"`
  (for example `parallel_chains`, or `adapt_delta`). With
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
  the target acceptance rate `adapt_delta` is 0.95 unless given here,
  instead of the Stan default 0.8: see the `positive_prior` argument of
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md).
  With `reference = imperfect(dependence = "test")` or
  `imperfect(dependence = "profile")` it is 0.99 for every model, since
  the layer of the reference standard otherwise gives divergent
  transitions; the fit takes about 1.5 to 3 times longer. With
  [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
  and
  [`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md),
  under `verification = mnar()` or with `reference = imperfect()`, the
  chains start by default from the posterior means of a short fit of the
  same model with `verification = mar()` and `reference = perfect()`,
  which keeps them away from a mode with the disease labels exchanged;
  an `init` given here replaces these values. Do not repeat `chains`,
  `iter_warmup`, `iter_sampling` or `seed`, which `baysesp()` already
  passes to the backend.

## Value

An object of class `baysesp_fit` with the following properties:

- `model`: the model object given in `model`.

- `data`: the `baysesp_data` object given in `data`.

- `draws`: a
  [`posterior::draws_array`](https://mc-stan.org/posterior/reference/draws_array.html)
  with the sampling iterations only, that is `iter_sampling` iterations,
  `chains` chains and the variables listed below.

- `backend`: the backend used, `"rstan"` or `"cmdstanr"`.

- `stan_fit`: the object returned by the backend: a `stanfit` object for
  `"rstan"`, a `CmdStanMCMC` object for `"cmdstanr"`.

- `settings`: a list with `chains`, `iter_warmup`, `iter_sampling`, the
  seed actually used and the arguments given in `...`.
  [`update()`](https://rdrr.io/r/stats/update.html) reuses them to fit a
  different model to the same data.

The profiles are the \\J = 2^K\\ response profiles of the \\K\\ tests,
indexed in binary order: profile \\j\\ is the pattern of results with
index \\j = 1 + \sum_k t_k 2^{k-1}\\, where \\t_k = 1\\ for a positive
result on test \\k\\ and \\t_k = 0\\ otherwise. Profile 1 has all tests
negative, and the first test changes fastest. The variables in `draws`
are:

- `prevalence`: the prevalence of the disease.

- `theta_healthy[j]` and `theta_diseased[j]`: the probability of profile
  \\j\\ among the healthy and among the diseased. Within each draw, each
  of the two sets sums to 1 over \\j\\.

- `omega[j]`, `v[j]` and `phi1[j]`, only for the saturated model: the
  probability of profile \\j\\, the probability of verification given
  profile \\j\\, and the probability of disease among the verified
  subjects with profile \\j\\. `v[j]` and `phi1[j]` are 0 for profiles
  with no verified subjects.

- `q[b]`: the prevalence of disease among the subjects with the \\b\\-th
  profile that has no verified subjects. Present only if some profile
  has no verified subjects.

- `beta`: the log odds ratio of verification between diseased and
  healthy subjects with the same profile, present only with MNAR
  verification (Kosinski and Barnhart, 2003). Without
  `by_profile = TRUE` it is a single value. With `by_profile = TRUE`
  there is one value, named `beta[i]`, for each profile with verified
  subjects, in binary order.

- `alpha[i]`, only for
  [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
  and
  [`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md)
  with MNAR verification: the log odds of verification of the healthy
  subjects with the \\i\\-th profile that has verified subjects, in
  binary order.

With `reference = imperfect()`, where \\s\_{d,t} = P(R = 1 \mid D = d, T
= t)\\ is the probability of a positive result of the reference standard
\\R\\:

- `rho[j]`, only for the saturated model: the proportion of positive
  reference results among the verified subjects with profile \\j\\, 0
  for profiles with no verified subjects.

- `reference_sensitivity` and `reference_specificity`, with priors on
  the accuracy of the reference standard: its sensitivity \\\sum_j
  \theta\_{1,j} s\_{1,j}\\ and specificity \\1 - \sum_j \theta\_{0,j}
  s\_{0,j}\\ over all subjects.

- `reference_positive[d, j]`, with `dependence = "test"` or `"profile"`:
  \\s\_{0,j}\\ (row 1) and \\s\_{1,j}\\ (row 2) for each profile.

- `reference_intercepts[d]` and `reference_dependence[d, k]`, with
  `dependence = "test"`: the intercepts \\\mu_0\\, \\\mu_1\\ and the log
  odds ratios \\\gamma\_{d,k}\\ between the reference standard and test
  \\k\\, row 1 for the healthy and row 2 for the diseased.

- `reference_location[d]` and `reference_heterogeneity[d]`, with
  `dependence = "profile"`: \\m_0\\, \\m_1\\ (the logit of the typical
  specificity and sensitivity) and \\\tau_0\\, \\\tau_1\\ (their
  standard deviations across profiles).

## Details

The posterior distribution of the parameters of `model`, given `data`,
is approximated with the No-U-Turn sampler of Stan, a form of
Hamiltonian Monte Carlo that adapts its step size and mass matrix during
the warmup iterations (Carpenter et al., 2017). The likelihood and the
priors are coded in a Stan program specific to the model class and to
the verification mechanism. Each chain runs `iter_warmup` warmup
iterations, which are discarded, followed by `iter_sampling` sampling
iterations, which are kept as draws. The draws therefore form
`chains * iter_sampling` joint samples of the parameters of the model,
and every quantity reported by the package is computed from them.

With `model = random_effects()`, the probabilities of the response
profiles are integrals over a latent normal variable, computed by
Gauss-Hermite quadrature with `quad_nodes` nodes, and the error of the
quadrature grows with the loadings. After sampling, `baysesp()` takes
200 draws evenly spaced over all the chains and recomputes these
probabilities with `quad_nodes` and with twice as many nodes. If they
differ by more than \\10^{-4}\\ in some draw, it gives a warning that
reports the largest difference and suggests refitting with twice the
nodes, such as `model = random_effects(quad_nodes = 64)`.

## References

Baker, S. G. (1995). Evaluating multiple diagnostic tests with partial
verification. *Biometrics*, 51(1), 330–337.
[doi:10.2307/2533339](https://doi.org/10.2307/2533339)

Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias
in diagnostic test evaluation: A Bayesian approach. *Statistics in
Medicine*, 27(13), 2453–2473.
[doi:10.1002/sim.3099](https://doi.org/10.1002/sim.3099)

Carpenter, B., Gelman, A., Hoffman, M. D., Lee, D., Goodrich, B.,
Betancourt, M., Brubaker, M., Guo, J., Li, P. and Riddell, A. (2017).
Stan: A probabilistic programming language. *Journal of Statistical
Software*, 76(1), 1–32.
[doi:10.18637/jss.v076.i01](https://doi.org/10.18637/jss.v076.i01)

Kosinski, A. S. and Barnhart, H. X. (2003). Accounting for nonignorable
verification bias in assessment of diagnostic tests. *Biometrics*,
59(1), 163–171.
[doi:10.1111/1541-0420.00019](https://doi.org/10.1111/1541-0420.00019)

Martinez, E. Z., Achcar, J. A. and Louzada-Neto, F. (2006). Estimators
of sensitivity and specificity in the presence of verification bias: A
Bayesian approach. *Computational Statistics & Data Analysis*, 51(2),
601–611.
[doi:10.1016/j.csda.2005.12.021](https://doi.org/10.1016/j.csda.2005.12.021)

Stan Development Team (2025). RStan: The R interface to Stan. R package.
<https://CRAN.R-project.org/package=rstan>

## See also

[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md)

## Examples

``` r
# \donttest{
set.seed(1)
d <- simulate_study(n = 1000, prevalence = 0.2,
                    sensitivity = c(A = 0.9, B = 0.8),
                    specificity = c(A = 0.85, B = 0.95),
                    verification_prob = c(0.2, 0.9, 0.9, 1))
d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
fit <- baysesp(d, seed = 1)
test_accuracy(fit)
#>     quantity      mean    median     lower     upper identified
#> 1 prevalence 0.2031710 0.2027093 0.1786662 0.2301614       TRUE
#> 2      Se[A] 0.8953101 0.8976383 0.8435458 0.9360034       TRUE
#> 3      Sp[A] 0.8493657 0.8495990 0.8221272 0.8755194       TRUE
#> 4     PPV[A] 0.6025216 0.6018577 0.5442920 0.6603759       TRUE
#> 5     NPV[A] 0.9694884 0.9703081 0.9531989 0.9817360       TRUE
#> 6      Se[B] 0.7981176 0.7998641 0.7356280 0.8552386       TRUE
#> 7      Sp[B] 0.9471236 0.9475374 0.9302150 0.9619461       TRUE
#> 8     PPV[B] 0.7937580 0.7946456 0.7343284 0.8477220       TRUE
#> 9     NPV[B] 0.9484167 0.9489920 0.9295934 0.9642848       TRUE
# }
```
