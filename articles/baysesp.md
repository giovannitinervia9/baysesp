# Using baysesp

## 1. What the package does

In a diagnostic accuracy study, every subject receives one or more
tests, and the *reference standard*—the definitive procedure
establishing true disease status—should ideally be applied to all
subjects. Because it is often invasive or expensive, only some are
verified, usually more often those with positive tests. Because positive
tests are over-represented among the verified, computing *sensitivity*
(how often diseased subjects test positive) and *specificity* (how often
healthy subjects test negative) from verified subjects alone distorts
both estimates: this is *verification bias* (Begg and Greenes 1983; Zhou
1998).

[baysesp](https://github.com/giovannitinervia9/baysesp) corrects for
verification bias when estimating sensitivity, specificity, and
*predictive values* (disease or health probabilities given a test
result) of binary tests and combined rules. It models all
subjects—verified or not—in a Bayesian model (Martinez et al. 2006;
Buzoianu and Kadane 2008) fitted with Stan (Carpenter et al. 2017),
sampling parameters from their *posterior distributions* (combining
priors with data). For every subject, you need all test results,
verification status, and, if verified, disease status.

The shortest analysis takes three steps—preparing data, fitting the
model, and reading accuracy—as previewed below (not evaluated before
`study` exists):

``` r

library(baysesp)
d <- baysesp_data(data = study, tests = c("A", "B"), verified = "verified",
                  reference = "reference")
fit <- baysesp(data = d)
test_accuracy(fit = fit)
```

After [`library(baysesp)`](https://github.com/giovannitinervia9/baysesp)
loads [baysesp](https://github.com/giovannitinervia9/baysesp),
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md)
summarizes the data into `d`,
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
fits the model using `data = d` to produce `fit`, and
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md)
extracts accuracy estimates from `fit = fit`.

The rest of the vignette explains each step, its choices, and how to
read the results, following one simulated population through harder
verification designs so each estimate can be compared with the truth:

- [Section 2](#data): preparing the data, and two questions before
  fitting;
- Sections [3](#fitting) to [6](#rules): a study where every test
  combination has verified subjects: fitting, sampler checks, priors,
  combining and comparing tests;
- [Section 7](#never-verified): combinations of results that are never
  verified;
- [Section 8](#mnar): verification that depends on the disease;
- [Section 9](#structured): models assuming how the tests depend on each
  other;
- [Section 10](#comparison): comparing models;
- [Section 11](#imperfect): a reference standard that can misclassify;

First, we load [baysesp](https://github.com/giovannitinervia9/baysesp)
for the walkthrough:

``` r

library(baysesp)
```

Loading [baysesp](https://github.com/giovannitinervia9/baysesp) prints
nothing; next, [Section 2](#data) simulates our study and prepares the
data.

## 2. Preparing the data

### A simulated study

To see how [baysesp](https://github.com/giovannitinervia9/baysesp)
performs when true accuracy is known, we simulate a diagnostic study of
`n = 3000` subjects with
[`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.md).
In this population—used throughout the vignette—15%
(`prevalence = 0.15`) are diseased, and two binary tests, `A` and `B`,
have sensitivities 0.85 and 0.70 and specificities 0.90 and 0.95, with
only some subjects verified. After setting the seed, we simulate `study`
and inspect its first 6 rows with `head(study)`:

``` r

set.seed(2026)
study <- simulate_study(
  n = 3000,
  prevalence = 0.15,
  sensitivity = c(A = 0.85, B = 0.70),
  specificity = c(A = 0.90, B = 0.95),
  verification_prob = c(0.1, 0.8, 0.8, 1),
  odds_ratio = 1,
  dependence = independence()
)
head(study)
#>   A B verified disease reference
#> 1 0 0        0      NA        NA
#> 2 1 0        1       0         0
#> 3 0 0        0      NA        NA
#> 4 0 0        1       0         0
#> 5 0 1        1       0         0
#> 6 0 0        0      NA        NA
```

- `n`: number of subjects;
- `prevalence`: probability that a subject is diseased;
- `sensitivity`: sensitivity of each test (probability that a diseased
  subject tests positive); its names (`A`, `B`) name the test columns;
- `specificity`: specificity of each test (probability that a healthy
  subject tests negative);
- `verification_prob`: verification probability for each test-result
  combination in the order explained [below](#profiles): 0.1 when both
  tests are negative, 0.8 when one is positive, and 1 when both are
  positive;
- `odds_ratio`: ratio of verification odds between diseased and healthy
  subjects with the same test results; the default, `odds_ratio = 1`,
  means verification depends only on the test results ([Section
  8](#mnar) uses another value);
- `dependence`: how tests depend on each other given disease status;
  `dependence = independence()` (default) assumes *conditional
  independence*, while `dependence = latent_dependence()` and
  `dependence = probit_dependence()` allow dependence ([Section
  9](#structured)).

In `head(study)`, each row is one subject with test results `A` and `B`
(1 positive, 0 negative), `verified` (1 yes, 0 no), `disease` (1
diseased, 0 healthy), and `reference` (the result of the reference
standard, 1 positive, 0 negative). Rows 1, 3, and 6 are unverified
(`verified` is 0), so `disease` and `reference` are `NA`, while rows 2,
4, and 5 are verified healthy subjects (`disease` is 0). The reference
standard of this simulation has no errors, so `reference` equals
`disease`; a real study observes only `reference`.

### From individual data to profiles

Next,
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md)
validates the columns of `study` and aggregates its individual rows into
summary counts stored in `d`:

``` r

d <- baysesp_data(
  data = study,
  tests = c("A", "B"),
  verified = "verified",
  reference = "reference",
  counts = NULL
)
d
#> <baysesp_data> 2 tests, 4 profiles, 3000 subjects, 911 verified
#> never-verified profiles: none
#> complete verification: no
#> 
#>  A B positive negative unverified
#>  0 0        1      210       1996
#>  1 0       92      194         66
#>  0 1       41       97         27
#>  1 1      267        9          0
```

- `data`: a data frame, by default with one row per subject;
- `tests`: column names for the test results, coded 0/1 or logical (1
  positive);
- `verified`: column name indicating verification (1 verified, 0 not);
  it can be left out, and then a subject is verified when its
  `reference` is not `NA`;
- `reference`: column name for the result of the reference standard (1
  positive, 0 negative, `NA` if unverified), here the disease status;
- `counts`: for aggregated data, the column name with subject counts;
  the default, `counts = NULL`, assumes one row per subject.

Printing `d` shows the header
`2 tests, 4 profiles, 3000 subjects, 911 verified`
`never-verified profiles: none` and `complete verification: no`,
followed by the profile table. Each row is a *response profile*—a
combination of test results—with counts of verified subjects with a
`positive` and a `negative` reference result, here diseased and healthy,
and of `unverified` subjects. With `K` tests there are `2^K` profiles,
ordered with all tests negative first and the first test changing
fastest: `(0,0)` (1 diseased, 210 healthy, 1996 unverified), `(1,0)`
(92, 194, 66), `(0,1)` (41, 97, 27), and `(1,1)` (267, 9, 0). Every
argument taking one value per profile, such as `verification_prob`,
follows this order.

The summary loses no information: the likelihood (probability of the
observed data given the parameters) depends on the data only through
these counts.

### Aggregated data

Published studies usually report a table of counts rather than
individual rows. Instead of expanding them back into 3000 rows, enter
one row per combination of test results, verification, and disease
status with a count column, and pass its name to `counts`. Below, we
build `published` from the counts of `study` and pass `counts = "n"` to
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md):

``` r

published <- data.frame(
  A        = c(0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1),
  B        = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
  verified = c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1),
  reference = c(1, 0, NA, 1, 0, NA, 1, 0, NA, 1, 0),
  n        = c(1, 210, 1996, 92, 194, 66, 41, 97, 27, 267, 9)
)
baysesp_data(
  data = published,
  tests = c("A", "B"),
  verified = "verified",
  reference = "reference",
  counts = "n"
)
#> <baysesp_data> 2 tests, 4 profiles, 3000 subjects, 911 verified
#> never-verified profiles: none
#> complete verification: no
#> 
#>  A B positive negative unverified
#>  0 0        1      210       1996
#>  1 0       92      194         66
#>  0 1       41       97         27
#>  1 1      267        9          0
```

Every count and header line matches `d` identically. Notice that
`published` omits the unverified `(1,1)` row because it has 0 subjects:
rows with zero subjects can always be left out.

### Checks before fitting

Once
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md)
summarizes the data, two questions determine the model assumptions
needed next.

First, *does every profile have some verified subjects?* The printed
`never-verified profiles:` line answers this directly: here it says
`none`, meaning every profile has verified subjects. If any profile has
none, the counts give no direct information on how many diseased
subjects it holds, so an explicit assumption is needed ([Section
7](#never-verified)).

Second, *could verification depend on the disease, beyond the test
results?* This depends on how the study was run rather than the counts
alone. If only the test results guided verification, the answer is no;
if symptoms or subjects’ willingness also mattered, verification may
depend on disease status even within a profile, and the answer may be
yes ([Section 8](#mnar)).

In `study`, every profile has verified subjects and verification depends
only on test results (`odds_ratio = 1`), the simplest setting analyzed
in Sections [3](#fitting) to [6](#rules), starting in [Section
3](#fitting).

## 3. Fitting the model

In `study`, every profile has verified subjects and verification depends
only on the test results, so we can start with the simplest model.
Before fitting it to `d`, however, let us see what happens if we ignore
unverified subjects and compute the sensitivity of `A` on
`verified == 1` alone:

``` r

verified <- study[study$verified == 1, ]
mean(verified$A[verified$disease == 1])
#> [1] 0.8952618
```

The naive estimate, 0.895, is well above the true sensitivity 0.85. This
upward bias occurs because diseased subjects missed by both tests are
verified with probability 0.1 instead of 0.8 or 1, leaving verified
diseased subjects disproportionately positive on `A`.

To correct this bias using both verified and unverified counts in `d`
(Begg and Greenes 1983; Zhou 1993), we fit the Bayesian model with
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
and store the result in `fit`:

``` r

fit <- baysesp(
  data = d,
  model = saturated(verification = mar()),
  backend = "rstan",
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 1
)
```

- `data`: the data object prepared by
  [`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md);
- `model`: the model, setting the priors and the verification
  assumption;
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
  makes no assumption on how tests depend on each other given disease
  status, and `verification = mar()` (*missing at random*) (Rubin 1976;
  Little and Rubin 2002) assumes verification depends only on test
  results (`model = saturated(verification = mar())` is the default);
- `backend`: the Stan interface used to run the sampler, either
  `"rstan"` (the default, which uses the Stan programs compiled when
  [baysesp](https://github.com/giovannitinervia9/baysesp) is installed)
  or `"cmdstanr"` (which needs `{cmdstanr}` and CmdStan, and compiles
  the programs at first use);
- `chains`: the number of independent Markov chains (default 4);
- `iter_warmup`: the number of warmup iterations per chain used to tune
  the sampler and discarded (default 1000);
- `iter_sampling`: the number of sampling iterations per chain kept for
  inference (default 1000);
- `seed`: the random seed (1 here, the only non-default argument in this
  call, so `baysesp(data = d, seed = 1)` gives the same fit) for
  reproducible results.

[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
returns the fitted model without printing anything. Printing `fit` shows
the model, the sampler diagnostics and the estimates:

``` r

fit
#> <baysesp_fit> saturated model, MAR verification, 4 chains x 1000 draws (rstan)
#> Convergence: max R-hat 1.004, min bulk ESS 3620, min tail ESS 1410, 0 divergent transitions
#> 
#>    quantity  mean median lower upper identified
#>  prevalence 0.149  0.148 0.135 0.165       TRUE
#>       Se[A] 0.855  0.858 0.785 0.901       TRUE
#>       Sp[A] 0.903  0.903 0.891 0.914       TRUE
#>      PPV[A] 0.606  0.606 0.566 0.645       TRUE
#>      NPV[A] 0.973  0.974 0.957 0.982       TRUE
#>       Se[B] 0.710  0.713 0.646 0.764       TRUE
#>       Sp[B] 0.951  0.951 0.942 0.959       TRUE
#>      PPV[B] 0.715  0.715 0.669 0.758       TRUE
#>      NPV[B] 0.949  0.950 0.934 0.960       TRUE
#> 
#> Odds ratio of verification fixed at 1 (MAR).
```

Four parts appear in the output. First, the header line summarizes the
fit: a `saturated` model, `MAR` verification, 4 chains of 1000 draws
each, and the `"rstan"` backend.

Second, because
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
uses Markov chain Monte Carlo (MCMC) to draw samples from the posterior
distribution, the `Convergence:` line checks whether the chains
converged, reporting the worst diagnostic across all parameters: largest
R-hat 1.002 (measuring agreement across chains; values below 1.01
indicate good mixing), smallest bulk and tail effective sample sizes
3681 and 1799 (effectively independent draws in the center and tails of
the posterior; values above a few hundred are desirable), and 0
divergent transitions (a nonzero count warns of numerical sampling
trouble). All four checks look healthy; [Section 4](#sampler) shows how
to check a fit with [`summary()`](https://rdrr.io/r/base/summary.html),
inspect diagnostics per parameter, and tune the sampler if needed.

Third, the table gives one row per accuracy quantity:

- `prevalence`: the proportion of diseased subjects in the population;
- `Se[A]`, `Sp[A]`: sensitivity and specificity of test `A`—the
  probabilities that a diseased subject tests positive and a healthy
  subject tests negative—followed by `Se[B]` and `Sp[B]` for test `B`;
- `PPV[A]`, `NPV[A]`: positive and negative predictive values of test
  `A`—the probabilities that a positive subject is diseased and a
  negative subject is healthy—followed by `PPV[B]` and `NPV[B]`; unlike
  sensitivity and specificity, predictive values depend on prevalence
  and hold only for populations with the same prevalence.

The columns report the `quantity` name, the posterior `mean` and
`median`, the `lower` and `upper` limits of the 95% credible interval
(containing the quantity with 95% posterior probability), and
`identified`. Here `identified` is `TRUE` for every row—meaning each
quantity is *identified* (estimated from the data, so its interval
shrinks around the true value with more data)—because every profile has
verified subjects under MAR. The posterior means (0.149 prevalence,
0.855 and 0.711 sensitivities, 0.903 and 0.951 specificities) closely
recover the simulation truth (0.15, 0.85, 0.70, 0.90, 0.95).

Fourth, the closing line states that the odds ratio of verification is
fixed at 1 under MAR (diseased and healthy subjects with the same test
results have equal odds of verification). Under *missing not at random*
(MNAR) verification, this odds ratio is estimated instead and appears as
an `odds_ratio` row in the table ([Section 8](#mnar)).

To obtain the same summary table as a data frame—for further
computations or to change the credible level—call
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md):

``` r

test_accuracy(fit = fit, level = 0.95)
#>     quantity      mean    median     lower     upper identified
#> 1 prevalence 0.1486351 0.1482814 0.1345283 0.1650571       TRUE
#> 2      Se[A] 0.8545725 0.8581078 0.7849415 0.9005732       TRUE
#> 3      Sp[A] 0.9029621 0.9030564 0.8914201 0.9142968       TRUE
#> 4     PPV[A] 0.6057036 0.6058261 0.5656030 0.6446863       TRUE
#> 5     NPV[A] 0.9725238 0.9735356 0.9566739 0.9820248       TRUE
#> 6      Se[B] 0.7102847 0.7125173 0.6458804 0.7635896       TRUE
#> 7      Sp[B] 0.9506209 0.9507839 0.9415600 0.9587263       TRUE
#> 8     PPV[B] 0.7150145 0.7153440 0.6693334 0.7581156       TRUE
#> 9     NPV[B] 0.9493766 0.9500885 0.9336839 0.9604396       TRUE
```

- `fit`: the fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md);
- `level`: the probability of the credible intervals (default 0.95).

The returned data frame holds the same nine rows and columns as `fit`,
but with the values at full precision instead of rounded to three
digits, so that they can be used in further computations.

Finally, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
displays these posterior summaries and `level`-probability credible
intervals visually:

``` r

plot(fit, level = 0.95)
```

![](baysesp_files/figure-html/unnamed-chunk-10-1.png)

The resulting figure shows each quantity’s estimate and 95% credible
interval side by side, making the higher sensitivity of `A` (0.855 vs
0.711) and higher specificity of `B` (0.951 vs 0.903) immediate before
we examine the sampler diagnostics in [Section 4](#sampler).

## 4. Checking the sampler

Before relying on those estimates, we must check that the sampler
converged. Because
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
uses Markov chain Monte Carlo (chains of correlated posterior draws),
poor mixing or numerical trouble can bias results.
[rstan](https://mc-stan.org/rstan/) warns about divergent transitions
(step-size errors), high R-hat, or low effective sample size; no warning
appeared for `fit`.

The first and simplest way to check a fit is
[`summary()`](https://rdrr.io/r/base/summary.html): one call gathers the
model, the verification assumption, the priors, the never-verified
profiles, the sampler diagnostics, and the accuracy table:

``` r

summary(object = fit, level = 0.95)
#> Model:          saturated model, transparent parametrization
#> Verification:   MAR
#> Reference:      perfect
#> Never verified: none
#> 
#> Priors:
#>   frequency_prior  Dirichlet(concentration = 1)
#>   verified_prior   Beta(mean = 0.5, precision = 2)
#>   positive_prior   Beta(mean = 0.5, precision = 1)
#> 
#> Sampling: 4 chains x 1000 draws (rstan)
#>   max R-hat 1.004, min bulk ESS 3620, min tail ESS 1410, divergent transitions 0
#> 
#> Accuracy (95% credible intervals):
#>    quantity  mean median lower upper identified
#>  prevalence 0.149  0.148 0.135 0.165       TRUE
#>       Se[A] 0.855  0.858 0.785 0.901       TRUE
#>       Sp[A] 0.903  0.903 0.891 0.914       TRUE
#>      PPV[A] 0.606  0.606 0.566 0.645       TRUE
#>      NPV[A] 0.973  0.974 0.957 0.982       TRUE
#>       Se[B] 0.710  0.713 0.646 0.764       TRUE
#>       Sp[B] 0.951  0.951 0.942 0.959       TRUE
#>      PPV[B] 0.715  0.715 0.669 0.758       TRUE
#>      NPV[B] 0.949  0.950 0.934 0.960       TRUE
```

- `object`: the fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md);
- `level`: probability of the credible intervals (default 0.95).

The summary confirms that `fit` is a saturated model (transparent
parametrization) under `MAR` verification with no never-verified
profiles, using the three default priors of
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
(`Dirichlet(concentration = 1)` for `frequency_prior`, and
`Beta(mean = 0.5, precision = 2)` for `verified_prior` and
`Beta(mean = 0.5, precision = 1)` for `positive_prior`). Under
`Sampling:`, the 4 chains of 1000 draws each converged cleanly: the
largest R-hat is 1.002 (below the 1.01 threshold), the smallest
effective sample sizes are 3681 in the bulk and 1799 in the tails (well
above the usual target of at least 100 per chain), and there are 0
divergent transitions (Vehtari et al. 2021). Below the diagnostics,
`Accuracy` repeats the 95% credible interval table of
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md),
such as `prevalence` 0.149 (0.134 to 0.165), `Se[A]` 0.855 (0.790 to
0.899), and `Sp[A]` 0.903 (0.890 to 0.914). The returned object is also
a list: `summary(fit)$diagnostics` extracts the sampler diagnostics as a
one-row data frame, and `summary(fit)$priors` returns the priors as a
data frame.

For a detailed check across individual parameters,
[`posterior::summarise_draws()`](https://mc-stan.org/posterior/reference/draws_summary.html)
computes the same diagnostics for every parameter in the
[posterior](https://mc-stan.org/posterior/) object `fit@draws`:

``` r

diagnostics <- posterior::summarise_draws(fit@draws, "rhat", "ess_bulk", "ess_tail")
print(diagnostics, n = Inf)
#> # A tibble: 21 × 4
#>    variable           rhat ess_bulk ess_tail
#>    <chr>             <dbl>    <dbl>    <dbl>
#>  1 prevalence        1.00     5336.    3038.
#>  2 theta_healthy[1]  1.00     5261.    3235.
#>  3 theta_healthy[2]  1.00     5197.    3033.
#>  4 theta_healthy[3]  1.00     5072.    2938.
#>  5 theta_healthy[4]  1.000    5764.    2390.
#>  6 theta_diseased[1] 1.000    4426.    2037.
#>  7 theta_diseased[2] 1.00     5463.    3240.
#>  8 theta_diseased[3] 1.000    5452.    2940.
#>  9 theta_diseased[4] 1.00     5151.    3228.
#> 10 omega[1]          1.00     6058.    3055.
#> 11 omega[2]          1.00     5325.    3142.
#> 12 omega[3]          1.00     4858.    3162.
#> 13 omega[4]          1.00     5836.    3009.
#> 14 v[1]              1.00     5018.    2692.
#> 15 v[2]              1.00     5120.    2914.
#> 16 v[3]              1.00     5775.    2936.
#> 17 v[4]              1.00     3620.    1410.
#> 18 phi1[1]           1.000    4400.    2035.
#> 19 phi1[2]           1.00     4966.    2649.
#> 20 phi1[3]           1.00     5576.    2735.
#> 21 phi1[4]           0.999    5867.    2393.
```

The rows are not the accuracy measures of [Section 3](#fitting) but the
parameters that Stan samples. With two tests there are four response
profiles, numbered in the order of [Section 2](#profiles): 1 is (0,0), 2
is (1,0), 3 is (0,1) and 4 is (1,1). An index in brackets refers to one
profile:

- `omega[j]`: the frequency of profile `j` in the population;
- `v[j]`: the fraction of subjects with profile `j` that are verified;
- `phi1[j]`: the proportion of diseased among the verified subjects with
  profile `j`;
- `prevalence`: the proportion of diseased subjects in the population;
- `theta_diseased[j]`, `theta_healthy[j]`: the probability that a
  diseased, or a healthy, subject has profile `j`.

The model is written in terms of `omega`, `v` and `phi1`, the three
quantities the data estimate directly. Everything else is computed from
them. Under MAR the proportion of diseased among all subjects with
profile `j` equals `phi1[j]`, so the prevalence is the sum of
`omega[j] * phi1[j]` over the profiles, and `theta_diseased[j]` is
`omega[j] * phi1[j] / prevalence`. The accuracy measures then add up the
profiles in which a test is positive or negative: `Se[A]` is
`theta_diseased[2] + theta_diseased[4]`, the probability that a diseased
subject falls in a profile where `A` is positive, and `Sp[A]` is
`theta_healthy[1] + theta_healthy[3]`. The predictive values follow from
sensitivity, specificity and prevalence by Bayes’ theorem. A convergence
problem in any of these parameters would carry over to the measures
computed from it, which is why the diagnostics are checked on all of
them.

Across all 21 parameters, `rhat` (agreement across chains, ideally below
1.01) is at most 1.002, while `ess_bulk` and `ess_tail` (effective
independent draws in the center and in the tails of the posterior,
ideally above a few hundred) are at least 3681 and 1799, matching the
values reported by [`summary()`](https://rdrr.io/r/base/summary.html).

If divergent transitions occur, pass a higher target acceptance rate to
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
for a smaller step size, for example
`control = list(adapt_delta = 0.99)`
([`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
already uses 0.95, the other models the Stan default 0.8); if effective
sample sizes are small, increase `iter_sampling`. `cores = 4` runs the
four chains in parallel, and `fit@stan_fit` holds the Stan object for
other diagnostics. Having checked the sampler, [Section 5](#priors)
turns to the priors.

## 5. Priors

With the sampler checked in [Section 4](#sampler), we turn to the
priors—the probability distributions expressing knowledge about each
parameter before seeing the data. In
[baysesp](https://github.com/giovannitinervia9/baysesp), priors for
single probabilities use the Beta distribution on `(0, 1)`:
`prior_beta(mean, precision)` centers the distribution at `mean` (larger
`precision` gives narrower spread, while `mean = 0.5` and
`precision = 2` give the uniform distribution), and
`elicit_beta(mean, upper, prob)` builds one from two statements—“the
most plausible value is `mean`” and “the value is below `upper` with
probability `prob`.” For real-valued parameters,
`prior_normal(mean, sd)` and `prior_student(df, location, scale)` act on
the logit (`log(p / (1 - p))`) when passed for a probability, while
`prior_dirichlet(concentration)` sets a Dirichlet prior for
probabilities summing to 1.

Because a prior on the logit scale can behave unexpectedly as a
probability, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
shows both the real-line prior and the distribution it induces on
`(0, 1)`. Below, we plot `prior_normal(mean = 0, sd = 1.5)`:

``` r

plot(prior_normal(mean = 0, sd = 1.5))
```

![](baysesp_files/figure-html/unnamed-chunk-13-1.png)

Compare the induced probability curve with the Normal density to check
that `mean = 0` and `sd = 1.5` spread mass across `(0, 1)` rather than
piling up near 0 and 1.

To see what the priors of a model act on, recall the parameters of
[Section 4](#sampler).
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
describes the study profile by profile in three steps: how frequent each
profile is in the population (`omega`), what fraction of the subjects
with that profile is verified (`v`), and how many of the verified
subjects with that profile are diseased (`phi1`). Each step has its own
prior, and these are the arguments of
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
shown here with their default values:

``` r

saturated(
  frequency_prior = prior_dirichlet(concentration = 1),
  verified_prior = prior_beta(mean = 0.5, precision = 2),
  positive_prior = prior_beta(mean = 0.5, precision = 1),
  unverified_prevalence_prior = NULL,
  verification = mar(),
  reference = perfect()
)
```

- `frequency_prior`: the prior on the frequencies of the profiles,
  `omega`. They sum to 1, so the prior is a Dirichlet distribution. With
  `concentration = 1` every combination of frequencies is equally
  plausible; a larger concentration pulls the frequencies towards being
  equal. The concentration works like a number of extra subjects added
  to each profile, so with thousands of subjects it has almost no
  effect.
- `verified_prior`: the prior on the fraction verified in each profile,
  `v`. Under `verification = mar()` the accuracy measures do not depend
  on `v` at all, so this prior does not change them; it matters only
  with `verification = mnar()` ([Section 8](#mnar)).
- `positive_prior`: the prior on the proportion of diseased among the
  verified subjects of each profile, `phi1`.
  `prior_beta(mean, precision)` works like adding `mean * precision`
  diseased and `(1 - mean) * precision` healthy subjects to the verified
  subjects of every profile: the default, the Jeffreys prior, adds half
  of each. This is the prior that can move the accuracy, as shown below.
- `unverified_prevalence_prior`: the prior on the proportion of diseased
  in profiles that are never verified. It is `NULL` by default and
  needed only when such profiles exist ([Section 7](#never-verified)).
- `verification` and `reference`: the verification assumption ([Section
  8](#mnar)) and the reference standard, without errors by default
  ([Section 11](#imperfect)).
- `verification`: the assumption on verification, `verification = mar()`
  by default ([Section 8](#mnar)).

A first check of how much the data update the priors is
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.md).
It fits the same model again without the data, so that the draws come
from the prior alone, and puts the prior and posterior intervals of each
accuracy measure side by side:

``` r

pp <- prior_posterior(fit = fit, rules = NULL, level = 0.95, seed = 1)
```

- `fit`: the fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md);
- `rules`: the tests or rules to compare ([Section 6](#rules)); `NULL`,
  the default, means the individual tests;
- `level`: the probability of the intervals (0.95 by default);
- `seed`: passed, together with any other argument after `level`, to the
  fit without the data.

`plot(pp)` draws the two sets of intervals:

``` r

plot(pp)
```

![](baysesp_files/figure-html/unnamed-chunk-16-1.png)

For every measure the prior interval is wide and the posterior interval
narrow: with the default priors, the estimates come from the data. This
plot, however, shows the accuracy measures and not `phi1`, and a prior
on `phi1` can still matter where a profile has few verified subjects, or
few diseased among them. In this study the profile (0,0), negative to
both tests, has 1 verified diseased subject out of 211 verified, and it
is also the most frequent profile, about three quarters of the
population. A small change in its `phi1[1]` therefore moves many
diseased subjects into the profile that both tests miss, and changes the
prevalence and the sensitivities. To see this, we fit the model again
with two other values of `precision` in `positive_prior`, 2 (the uniform
distribution) and the much larger 20:

``` r

fit_uniform <- baysesp(
  data = d,
  model = saturated(positive_prior = prior_beta(mean = 0.5, precision = 2)),
  seed = 1
)
fit_strong <- baysesp(
  data = d,
  model = saturated(positive_prior = prior_beta(mean = 0.5, precision = 20)),
  seed = 1
)
```

The other arguments keep their default values, as in [Section
3](#fitting). For each fit we take the posterior mean of `phi1[1]`, of
the prevalence and of the sensitivity of `A`:

``` r

prior_effect <- function(f) {
  acc <- test_accuracy(fit = f, level = 0.95)
  c(phi1_00 = mean(posterior::extract_variable(f@draws, "phi1[1]")),
    prevalence = acc$mean[acc$quantity == "prevalence"],
    Se_A = acc$mean[acc$quantity == "Se[A]"])
}
round(rbind(
  "precision = 1 (default)" = prior_effect(fit),
  "precision = 2 (uniform)" = prior_effect(fit_uniform),
  "precision = 20" = prior_effect(fit_strong)
), 3)
#>                         phi1_00 prevalence  Se_A
#> precision = 1 (default)   0.007      0.149 0.855
#> precision = 2 (uniform)   0.009      0.150 0.845
#> precision = 20            0.048      0.178 0.705
```

The observed proportion in profile (0,0) is 1 out of 211, about 0.005.
With the default `precision = 1` (half a diseased and half a healthy
subject added) the estimate of `phi1[1]` stays close to it, and with the
uniform `precision = 2` it is slightly higher. In simulations with few
verified negatives the uniform prior underestimated the sensitivities by
about twice as much as the default; with the default,
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
raises the target acceptance rate `adapt_delta` of the sampler to 0.95
for
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
because the posterior of `phi1` in such profiles has a long tail. With
`precision = 20`, ten diseased and ten healthy subjects are added to a
profile that has only one diseased: `phi1[1]` rises to about 0.05, the
prevalence goes up and the sensitivity of `A` falls well below its true
value of 0.85, because the extra diseased subjects all fall in the
profile where `A` is negative. A prior on `phi1` should therefore be
weak, as the default is, unless there is real knowledge about the
proportion of diseased in each profile; with more verified subjects in
profile (0,0) the differences between the three fits would shrink.

By contrast, priors on *not identified* quantities—whose posteriors stay
governed by the prior regardless of sample size (Gustafson 2015)—decide
the results: prevalence in never-verified profiles ([Section
7](#never-verified)) and the dependence of verification on disease
([Section 8](#mnar)). Before those cases, [Section 6](#rules) shows how
to combine and compare tests.

## 6. Combining and comparing tests

With the priors on `fit` checked in [Section 5](#priors), we now use
`fit` to combine tests into decision rules and compare them.

### Combining tests with rules

A *rule* maps each subject’s test results to one positive or negative
call:
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.md)
requires at least one positive test,
[`all_positive()`](https://giovannitinervia9.github.io/baysesp/reference/all_positive.md)
requires all tests positive, `min_positive(k)` requires at least `k`,
and `single_test(test)` matches `test` alone. Custom rules use
[`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.md)
([Section 9](#fitting-structured)).

Because tests on the same subjects can depend on one another, a rule’s
accuracy depends on the full joint profile distribution, which the
saturated model estimates directly. Below, we call
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.md)
on `fit = fit` with `rules = list(any_positive(), all_positive())` and
`level = 0.95`:

``` r

rule_accuracy(
  fit = fit,
  rules = list(any_positive(), all_positive()),
  level = 0.95
)
#>            quantity      mean    median     lower     upper identified
#> 1  Se[any positive] 0.9654928 0.9727218 0.8964706 0.9976741       TRUE
#> 2  Sp[any positive] 0.8572530 0.8572132 0.8435905 0.8708254       TRUE
#> 3 PPV[any positive] 0.5412614 0.5411703 0.5045965 0.5783822       TRUE
#> 4 NPV[any positive] 0.9928702 0.9944956 0.9777114 0.9995465       TRUE
#> 5  Se[all positive] 0.5993645 0.6006483 0.5403072 0.6522397       TRUE
#> 6  Sp[all positive] 0.9963300 0.9964717 0.9935839 0.9983262       TRUE
#> 7 PPV[all positive] 0.9660793 0.9671509 0.9415466 0.9845407       TRUE
#> 8 NPV[all positive] 0.9343159 0.9349696 0.9188975 0.9459761       TRUE
```

- `fit`: the fitted model;
- `rules`: a rule, a test name, or a list of them;
- `level`: credible interval probability.

Each rule has four rows (`Se`, `Sp`, `PPV`, `NPV`), all with
`identified` equal to `TRUE`.
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.md)
lifts sensitivity to 0.966 while lowering specificity (0.857) and `PPV`
(0.541);
[`all_positive()`](https://giovannitinervia9.github.io/baysesp/reference/all_positive.md)
raises specificity to 0.996 and `PPV` to 0.966 at the cost of
sensitivity (0.600).

### Comparing two tests

To compare two tests or rules directly on the same subjects,
[`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.md)
summarizes differences and ratios across the joint posterior draws. Here
we compare `first = "A"` against `second = "B"` on `fit = fit` at
`level = 0.95`:

``` r

compare_tests(fit = fit, first = "A", second = "B", level = 0.95)
#>                quantity        mean      median       lower       upper
#> 1         Se[A] - Se[B]  0.14428780  0.14407244  0.08575199  0.20292284
#> 2         Sp[A] - Sp[B] -0.04765883 -0.04768340 -0.06186712 -0.03302215
#> 3 Youden[A] - Youden[B]  0.09662897  0.09599801  0.03327349  0.16095959
#> 4       TPR[A] / TPR[B]  1.20441856  1.20290136  1.11430831  1.30229072
#> 5       FPR[A] / FPR[B]  1.98087009  1.96932528  1.59054553  2.42322247
#>   identified probability
#> 1       TRUE     1.00000
#> 2       TRUE     0.00000
#> 3       TRUE     0.99875
#> 4       TRUE     1.00000
#> 5       TRUE     1.00000
```

- `fit`: the fitted model;
- `first`: the first test (by name) or rule;
- `second`: the second test (by name) or rule;
- `level`: credible interval probability.

Each row is computed draw by draw: for every posterior draw the
difference or the ratio between the two tests is taken, and the columns
summarise these values as in
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md).
The first three rows are differences, `first` minus `second`: in
sensitivity, in specificity and in the Youden index,
`sensitivity + specificity - 1`. The last two are ratios, `first` over
`second`, of the true positive rates (the sensitivities) and of the
false positive rates (one minus the specificities). The column
`probability` is the posterior probability that the difference is
positive, or that the ratio is above 1, that is, the probability that
`first` has the larger value. A value close to 1 says that `first` is
larger, a value close to 0 says, just as firmly, that `second` is
larger; only values near 0.5 leave the question open.

Reading the rows in turn:

- `Se[A] - Se[B]`: `A` detects on average 0.144 more of the diseased
  subjects than `B`, with a 95% interval from 0.085 to 0.203. The
  posterior probability is 100%: in every draw `A` is the more sensitive
  test. This agrees with the sensitivities of [Section 3](#fitting),
  0.855 for `A` and 0.711 for `B`.
- `Sp[A] - Sp[B]`: the difference is negative, -0.048 on average, with
  an interval from -0.063 to -0.033 that does not include 0. The
  posterior probability is 0%: in no draw is `A` more specific, so `B`
  is the more specific test with posterior probability 100%. Again this
  agrees with Section 3, where the specificities are 0.903 for `A` and
  0.951 for `B`.
- `Youden[A] - Youden[B]`: the Youden index weighs a missed diseased
  subject and a false alarm equally. The difference is 0.096 (interval
  0.035 to 0.159) with posterior probability 99.95%, so under this
  weighting the sensitivity that `A` gains outweighs the specificity it
  loses.
- `TPR[A] / TPR[B]`: `A` declares positive about 1.20 times as many
  diseased subjects as `B`.
- `FPR[A] / FPR[B]`: `A` declares positive about 1.99 times as many
  healthy subjects as `B`. The ratio shows what the difference in
  specificity hides: a difference of less than 0.05 looks small, but it
  means that `A` wrongly flags about 10% of the healthy subjects and `B`
  about 5%, twice as many false alarms.

Neither test is better in every respect. `A` is preferable where missing
a diseased subject is costly, as in screening; `B` where false positives
are costly, as when a positive result leads to an invasive procedure.
The Youden index settles the choice only if the two kinds of error
really count the same. Next, [Section 7](#never-verified) addresses
studies where some profiles are never verified.

## 7. Profiles that are never verified

### A profile with no verified subjects

In previous sections, every profile had verified subjects, so prevalence
was estimated in each and all accuracy measures were identified. Often,
however, some profiles are never verified by design—for instance, when
only subjects positive to at least one test receive the reference
standard. We simulate `n = 5000` subjects from the same population
(`prevalence = 0.15`, `odds_ratio = 1`) with
`verification_prob = c(0, 0.9, 0.9, 1)` so `(0,0)` has verification
probability 0, and build `d_never` with
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md):

``` r

set.seed(2026)
study_never <- simulate_study(
  n = 5000,
  prevalence = 0.15,
  sensitivity = c(A = 0.85, B = 0.70),
  specificity = c(A = 0.90, B = 0.95),
  verification_prob = c(0, 0.9, 0.9, 1),
  odds_ratio = 1,
  dependence = independence()
)
d_never <- baysesp_data(
  data = study_never,
  tests = c("A", "B"),
  verified = "verified",
  reference = "reference",
  counts = NULL
)
d_never
#> <baysesp_data> 2 tests, 4 profiles, 5000 subjects, 1284 verified
#> never-verified profiles: (0,0)
#> complete verification: no
#> 
#>  A B positive negative unverified
#>  0 0        0        0       3615
#>  1 0      156      386         67
#>  0 1       61      184         34
#>  1 1      465       32          0
```

Printing `d_never` shows 5000 subjects, 1284 verified, and flags `(0,0)`
as never verified (0 positive, 0 negative, 3615 unverified), while
`(1,0)`, `(0,1)`, and `(1,1)` have verified counts.

How many diseased subjects are among the 3615 with both tests negative?
Nobody in `(0,0)` was verified, so the data say nothing about it, yet
prevalence, sensitivities, and specificities all depend on it. Running
`baysesp(data = d_never)` with default settings stops and says so:

``` r

baysesp(data = d_never)
#> Error:
#> ! No subject is verified in the profiles (0,0). The proportion of diseased in these profiles cannot be estimated from the data: give it a prior with `saturated(unverified_prevalence_prior = )`, for example with elicit_beta().
```

The error reports zero verified subjects in `(0,0)` and asks for a prior
via `saturated(unverified_prevalence_prior = )`, such as
[`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md).

### A prior for the unverified profile

The missing information goes into the argument of
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
that [Section 5](#priors) left aside, `unverified_prevalence_prior`: the
prior on the proportion of diseased among the subjects of a
never-verified profile. Here it is the proportion of diseased among the
subjects negative to both tests, that is, the share of diseased subjects
that both tests miss. In the draws and in the plots of the package this
proportion is called `q`, with `q[1]`, `q[2]`, … when several profiles
are never verified, and we use the same name below.

No verified subject carries information on `q`, so its posterior equals
its prior whatever the sample size: `q` is *not identified* (Gustafson
2015), and the prior given to `unverified_prevalence_prior` is the
assumption on which the results rest. For this reason the argument has
no default, and
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
stops, as above, when a profile is never verified and no prior is given.
It takes one prior, used for every never-verified profile, or a list
with one prior per never-verified profile, in the order of the profiles.
The prior should come from outside the study: from studies that verified
every subject, from a follow-up of the unverified subjects, or from
expert judgment.

When the knowledge is a judgment such as “the proportion is about 1%,
and almost certainly below 3%”,
[`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md)
turns it into a Beta prior. We build this prior, print it and plot its
density:

``` r

q_prior <- elicit_beta(mean = 0.01, upper = 0.03, prob = 0.95)
q_prior
#> <prior_beta> Beta(mean = 0.01, precision = 98.19)
#>   acts on a probability
plot(q_prior)
```

![](baysesp_files/figure-html/unnamed-chunk-23-1.png)

- `mean`: the most plausible value of the proportion;
- `upper`: a value that the proportion is unlikely to exceed;
- `prob`: the probability that the proportion is below `upper`.

The printed prior is `Beta(mean = 0.01, precision = 98.19)`, and the
plot shows a density concentrated near 0.01 with little mass above 0.03.

We can now fit the model, passing the prior as
`unverified_prevalence_prior = q_prior`. The other arguments of
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
are written out with their default values, so that the whole model is
visible:

``` r

fit_never <- baysesp(
  data = d_never,
  model = saturated(
    frequency_prior = prior_dirichlet(concentration = 1),
    verified_prior = prior_beta(mean = 0.5, precision = 2),
    positive_prior = prior_beta(mean = 0.5, precision = 1),
    unverified_prevalence_prior = q_prior,
    verification = mar()
  ),
  seed = 1
)
```

and look at the accuracy with
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md):

``` r

test_accuracy(fit = fit_never)
#>     quantity      mean    median     lower     upper identified
#> 1 prevalence 0.1495770 0.1484470 0.1360021 0.1704194      FALSE
#> 2      Se[A] 0.8592396 0.8696934 0.7570602 0.9100758      FALSE
#> 3      Sp[A] 0.8904003 0.8905259 0.8809333 0.8996943      FALSE
#> 4     PPV[A] 0.5791591 0.5792031 0.5499184 0.6079992       TRUE
#> 5     NPV[A] 0.9726232 0.9751790 0.9475012 0.9834422      FALSE
#> 6      Se[B] 0.7177523 0.7243729 0.6284275 0.7714037      FALSE
#> 7      Sp[B] 0.9428598 0.9429250 0.9356137 0.9496932      FALSE
#> 8     PPV[B] 0.6879806 0.6880938 0.6547643 0.7197905       TRUE
#> 9     NPV[B] 0.9497288 0.9518734 0.9260603 0.9616505      FALSE
```

Now `identified` is `FALSE` for `prevalence` (0.149), `Se[A]` (0.859),
`Se[B]` (0.718), both specificities, and both negative predictive
values: they depend on `q`, so more data would not shrink their
intervals to a point. Only `PPV[A]` (0.579) and `PPV[B]` (0.688) have
`identified` equal to `TRUE`, since test-positive subjects never have
`(0,0)`.

### Results that do not depend on the prior

Some quantities do not depend on `q` at all. Diseased subjects in
`(0,0)` are missed by both tests, lowering both sensitivities by the
same factor, which cancels in their *ratio*; the same holds for the
ratio of false positive rates (1 minus specificity) (Schatzkin et al.
1987; Pepe and Alonzo 2001; Alonzo 2005). Below,
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.md)
computes these ratios for `"A"`, `"B"`, and
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.md)
on `fit = fit_never`:

``` r

accuracy_ratios(
  fit = fit_never,
  rules = list("A", "B", any_positive()),
  odds_ratio = NULL,
  level = 0.95
)
#>                     quantity      mean    median     lower     upper
#> 1            TPR[A] / TPR[B] 1.1978556 1.1969830 1.1338339 1.2651162
#> 2            FPR[A] / FPR[B] 1.9255018 1.9227459 1.6516082 2.2230614
#> 3 TPR[A] / TPR[any positive] 0.9014932 0.9018964 0.8776258 0.9222941
#> 4 FPR[A] / FPR[any positive] 0.6889148 0.6893534 0.6529191 0.7235348
#> 5 TPR[B] / TPR[any positive] 0.7530127 0.7532095 0.7201933 0.7858433
#> 6 FPR[B] / FPR[any positive] 0.3591629 0.3584956 0.3238662 0.3958091
#>   probability
#> 1           1
#> 2           1
#> 3           0
#> 4           0
#> 5           0
#> 6           0
```

- `fit`: a model fitted with
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md);
- `rules`: the tests (by name) or rules to compare, in pairs;
- `odds_ratio`: the odds ratio of verification between diseased and
  healthy subjects ([Section 8](#mnar)); `NULL` takes 1 from a model
  with `verification = mar()`;
- `level`: the probability of the credible intervals.

`TPR[A] / TPR[B]` has mean 1.198 (1.134 to 1.266): `A` detects about 20%
more diseased subjects than `B` (posterior probability 100%). Likewise,
`FPR[A] / FPR[B]` (1.931, posterior probability 100%) shows `B` is more
specific. Regardless of the prior on `q`, the data identify which test
is more sensitive and which more specific.

Absolute accuracy is only bounded without a prior on `q`. Letting `q`
vary from 0 to 1 yields bounds that hold under any prior via
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md):

``` r

accuracy_bounds(fit = fit_never, rules = c("A", "B"), odds_ratio = NULL, level = 0.95)
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1422155   0.8647101 0.1328991 0.8740796
#> 2      Se[A]   0.1483395   0.9018964 0.1376593 0.9222941
#> 3      Sp[A]   0.3106466   0.8914272 0.2764652 0.9005359
#> 4      Se[B]   0.1239174   0.7532095 0.1142345 0.7858433
#> 5      Sp[B]   0.6415044   0.9434329 0.6041909 0.9500716
```

The arguments match
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.md),
with `rules` defaulting to individual tests. Here `lower_bound` and
`upper_bound` give the bounds (0.142 to 0.865 for `prevalence`; 0.148 to
0.902 for `Se[A]`), while `lower` and `upper` widen them into a `level`
(0.95) credible region. The upper sensitivity and lower specificity
bounds treat all unverified `(0,0)` subjects as healthy; the opposite
bounds treat all as diseased. Bounds this wide show why an assumption on
`q` is needed.

### Changing the prior

Because `q` stays outside the likelihood, draws of the other parameters
remain valid under any prior on `q`.
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)
reuses them across alternative priors without refitting. Setting
`set.seed(1)` (R’s random number generator samples the new priors), we
compare priors at `mean = 0.005`, 0.01, and 0.03 on `prevalence`,
`Se[A]`, and `Se[B]`:

``` r

set.seed(1)
sens <- sensitivity_analysis(
  fit = fit_never,
  odds_ratios = NULL,
  unverified_priors = list(
    elicit_beta(mean = 0.005, upper = 0.015),
    elicit_beta(mean = 0.01, upper = 0.03),
    elicit_beta(mean = 0.03, upper = 0.08)
  ),
  rules = NULL,
  level = 0.95
)
sens[sens$quantity %in% c("prevalence", "Se[A]", "Se[B]"),
     c("unverified_prior", "quantity", "mean", "lower", "upper")]
#>                         unverified_prior   quantity      mean     lower
#> 1  Beta(mean = 0.005, precision = 197.8) prevalence 0.1458545 0.1350447
#> 2  Beta(mean = 0.005, precision = 197.8)      Se[A] 0.8798046 0.8246821
#> 6  Beta(mean = 0.005, precision = 197.8)      Se[B] 0.7349141 0.6819153
#> 10  Beta(mean = 0.01, precision = 98.19) prevalence 0.1495742 0.1361756
#> 11  Beta(mean = 0.01, precision = 98.19)      Se[A] 0.8592919 0.7595477
#> 15  Beta(mean = 0.01, precision = 98.19)      Se[B] 0.7177778 0.6286495
#> 19  Beta(mean = 0.03, precision = 44.65) prevalence 0.1639942 0.1396863
#> 20  Beta(mean = 0.03, precision = 44.65)      Se[A] 0.7906374 0.6022695
#> 24  Beta(mean = 0.03, precision = 44.65)      Se[B] 0.6604462 0.5012712
#>        upper
#> 1  0.1584496
#> 2  0.9143218
#> 6  0.7767757
#> 10 0.1706723
#> 11 0.9111322
#> 15 0.7720402
#> 19 0.2127717
#> 20 0.8960298
#> 24 0.7556423
```

- `fit`: the fitted model;
- `odds_ratios`: values of the odds ratio of verification ([Section
  8](#mnar)); `NULL` keeps that of the model;
- `unverified_priors`: a list of alternative priors on `q`; each element
  is a prior, or a list with one prior per never-verified profile;
- `rules`: the tests or rules; `NULL` means the individual tests;
- `level`: the probability of the credible intervals.

From `Beta(mean = 0.005, precision = 197.8)` to
`Beta(mean = 0.03, precision = 44.65)`, placing more diseased subjects
in `(0,0)` raises `prevalence` (0.146 to 0.164) and lowers `Se[A]`
(0.880 to 0.791) and `Se[B]` (0.735 to 0.660).

To see this graphically, we call
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.md)
on `fit = fit_never` (`rules = NULL`, `level = 0.95`, `seed = 1`):

``` r

pp_never <- prior_posterior(fit = fit_never, rules = NULL, level = 0.95, seed = 1)
```

`plot(pp_never)` places prior and posterior densities side by side:

``` r

plot(pp_never)
```

![](baysesp_files/figure-html/unnamed-chunk-30-1.png)

The prior and posterior of `q[1]` overlap completely—confirming `q` is
*not identified*—while the other quantities are learned from the data up
to the uncertainty in `q`. Next, [Section 8](#mnar) examines
verification that occurs in every profile but depends on disease status.

## 8. Verification that depends on the disease

### Bias under MAR

So far, verification has been assumed to be missing at random,
`verification = mar()`: among subjects with the same test results,
diseased and healthy subjects have the same probability of being
verified. This assumption fails when verification depends on the disease
itself, beyond the test results. Clinicians do not know who is diseased,
but they see symptoms, and diseased subjects, who tend to have more
symptoms, may be sent to the reference standard more often. Unlike the
problem of [Section 7](#never-verified), this can happen even when every
profile has verified subjects.

`verification = mnar()` (*missing not at random*) describes this with an
odds ratio (Kosinski and Barnhart 2003b; Buzoianu and Kadane 2008):
among subjects with the same test results, the odds of being verified
are `odds_ratio` times higher for a diseased subject than for a healthy
one. When `odds_ratio` is greater than 1, the unverified subjects are
less often diseased than the verified subjects with the same results,
and an analysis that assumes MAR overestimates the number of diseased
among them.

To see this bias, we simulate `n = 5000` subjects from the same
population (`prevalence = 0.15`,
`verification_prob = c(0.2, 0.7, 0.7, 0.9)`) with `odds_ratio = 2` and
build `d_mnar` via
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md):

``` r

set.seed(2026)
study_mnar <- simulate_study(
  n = 5000,
  prevalence = 0.15,
  sensitivity = c(A = 0.85, B = 0.70),
  specificity = c(A = 0.90, B = 0.95),
  verification_prob = c(0.2, 0.7, 0.7, 0.9),
  odds_ratio = 2,
  dependence = independence()
)
d_mnar <- baysesp_data(
  data = study_mnar,
  tests = c("A", "B"),
  verified = "verified",
  reference = "reference",
  counts = NULL
)
```

Next, we fit the saturated model to `d_mnar` while mistakenly keeping
`verification = mar()`:

``` r

fit_mar <- baysesp(data = d_mnar, model = saturated(verification = mar()), seed = 1)
```

We call `test_accuracy(fit = fit_mar)` to inspect the posterior
estimates under MAR:

``` r

test_accuracy(fit = fit_mar)
#>     quantity      mean    median     lower     upper identified
#> 1 prevalence 0.1601772 0.1601522 0.1484747 0.1722724       TRUE
#> 2      Se[A] 0.8332101 0.8343041 0.7887815 0.8714441       TRUE
#> 3      Sp[A] 0.8953692 0.8954707 0.8852092 0.9050643       TRUE
#> 4     PPV[A] 0.6029038 0.6026293 0.5705451 0.6346441       TRUE
#> 5     NPV[A] 0.9656324 0.9660127 0.9545860 0.9745249       TRUE
#> 6      Se[B] 0.6766593 0.6770481 0.6327725 0.7184057       TRUE
#> 7      Sp[B] 0.9439405 0.9440077 0.9363812 0.9509999       TRUE
#> 8     PPV[B] 0.6970712 0.6975368 0.6616692 0.7315544       TRUE
#> 9     NPV[B] 0.9386278 0.9387890 0.9273849 0.9484886       TRUE
```

The MAR estimates are biased: `prevalence` averages 0.160 (true 0.15),
`Se[A]` 0.834 (0.85), and `Se[B]` 0.677 (0.70). Treating unverified
subjects—mostly double-negative—as equally diseased as verified ones
with the same results imputes too many missed cases. True values still
sit inside the 95% intervals (0.149 to 0.172, 0.793 to 0.872, 0.635 to
0.716), yet bias grows with `odds_ratio` and never shrinks with more
data. `identified` is `TRUE` only because `verification = mar()` fixes
`odds_ratio` at 1.

### The odds ratio is not identified

Can the data tell whether verification is missing at random? They
cannot. Because the disease status of unverified subjects is never
observed, the observed data follow the same distribution for every
`odds_ratio`. In
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
`odds_ratio` is *not identified*: its posterior equals its prior
regardless of sample size (Buzoianu and Kadane 2008; Gustafson 2015).
Whether MAR is plausible depends on how the study was run; when it is
not, an honest analysis shows how results vary with `odds_ratio`
(Kosinski and Barnhart 2003a).

### Varying the odds ratio

Without refitting,
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)
recomputes results from `fit = fit_mar` at
`odds_ratios = c(1, 1.5, 2, 3)` (1 is MAR), `unverified_priors = NULL`
(all profiles verified), `rules = NULL` (individual tests), and
`level = 0.95`, printing `prevalence`, `Se[A]`, and `Se[B]`:

``` r

grid <- sensitivity_analysis(
  fit = fit_mar,
  odds_ratios = c(1, 1.5, 2, 3),
  unverified_priors = NULL,
  rules = NULL,
  level = 0.95
)
grid[grid$quantity %in% c("prevalence", "Se[A]", "Se[B]"),
     c("odds_ratio", "quantity", "mean", "lower", "upper")]
#>    odds_ratio   quantity      mean     lower     upper
#> 1         1.0 prevalence 0.1601772 0.1484747 0.1722724
#> 2         1.0      Se[A] 0.8332101 0.7887815 0.8714441
#> 6         1.0      Se[B] 0.6766593 0.6327725 0.7184057
#> 10        1.5 prevalence 0.1531717 0.1422227 0.1642740
#> 11        1.5      Se[A] 0.8526903 0.8145941 0.8862198
#> 15        1.5      Se[B] 0.6985115 0.6578343 0.7378417
#> 19        2.0 prevalence 0.1492222 0.1386837 0.1598403
#> 20        2.0      Se[A] 0.8634706 0.8287950 0.8941691
#> 24        2.0      Se[B] 0.7112325 0.6721775 0.7487876
#> 28        3.0 prevalence 0.1448360 0.1347861 0.1552346
#> 29        3.0      Se[A] 0.8750960 0.8439579 0.9030690
#> 33        3.0      Se[B] 0.7254763 0.6881618 0.7608704
```

From `odds_ratio` 1.0 to 3.0, mean `prevalence` drops from 0.160 to
0.145, while `Se[A]` rises from 0.834 to 0.875 and `Se[B]` from 0.677 to
0.725, passing near the true values around 1.5 and 2.0. We plot `Se[A]`
and `Se[B]` from `grid` with [ggplot2](https://ggplot2.tidyverse.org):

``` r

library(ggplot2)
se <- grid[grid$quantity %in% c("Se[A]", "Se[B]"), ]
ggplot(se, aes(x = odds_ratio, y = mean, ymin = lower, ymax = upper,
               colour = quantity)) +
  geom_pointrange(position = position_dodge(width = 0.1)) +
  geom_line() +
  labs(x = "odds ratio of verification", y = "sensitivity", colour = NULL) +
  theme_bw()
```

![](baysesp_files/figure-html/unnamed-chunk-35-1.png)

Both sensitivities climb with `odds_ratio`, and their separated
intervals show `A` stays more sensitive than `B` across the range. If a
conclusion reversed within plausible odds ratios, the value where it
flips—the *tipping point*—is what to report.

### A prior on the odds ratio

Instead of a grid, you can place a prior on `odds_ratio` with
`verification = mnar()`. We fit `fit_mnar` to `d_mnar`, centering
`log(odds_ratio)` at `log(1.5)`:

``` r

fit_mnar <- baysesp(
  data = d_mnar,
  model = saturated(
    verification = mnar(
      odds_ratio_prior = prior_normal(mean = log(1.5), sd = 0.35),
      intercepts_prior = prior_normal(mean = 0, sd = 2.5),
      by_profile = FALSE
    )
  ),
  seed = 1
)
```

In `verification = mnar()`, the arguments are:

- `odds_ratio_prior`: prior on `log(odds_ratio)`;
  `prior_normal(mean = log(1.5), sd = 0.35)` puts the odds ratio near
  1.5, between 0.75 and 3 with 95% probability;
- `intercepts_prior`: prior on healthy verification probabilities, used
  only by [Section 9](#structured) models
  (`prior_normal(mean = 0, sd = 2.5)`, the default);
- `by_profile`: if `TRUE`, each profile has its own odds ratio with the
  same prior; `FALSE`, the default, shares one across profiles.

We call `test_accuracy(fit = fit_mnar)` to inspect the posterior
estimates and intervals:

``` r

test_accuracy(fit = fit_mnar)
#>     quantity      mean    median     lower     upper identified
#> 1 prevalence 0.1537740 0.1531621 0.1398583 0.1710589      FALSE
#> 2      Se[A] 0.8515086 0.8532857 0.7973739 0.8926636      FALSE
#> 3      Sp[A] 0.8929023 0.8930026 0.8826106 0.9027891      FALSE
#> 4     PPV[A] 0.5907086 0.5903189 0.5552961 0.6275223      FALSE
#> 5     NPV[A] 0.9705257 0.9712456 0.9567793 0.9798487      FALSE
#> 6      Se[B] 0.6968062 0.6980701 0.6401184 0.7448084      FALSE
#> 7      Sp[B] 0.9426991 0.9428449 0.9347885 0.9499352      FALSE
#> 8     PPV[B] 0.6881890 0.6881297 0.6513065 0.7258117      FALSE
#> 9     NPV[B] 0.9446480 0.9453485 0.9285191 0.9562560      FALSE
```

Compared with `fit_mar`, means move toward the true values (0.154 for
`prevalence`, 0.851 for `Se[A]`, 0.697 for `Se[B]`), and intervals widen
(0.140 to 0.171, 0.799 to 0.891, 0.642 to 0.743) to include uncertainty
on `odds_ratio`. Every row now shows `identified` as `FALSE`: since
`odds_ratio` is *not identified* in
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md),
more data cannot shrink these intervals to a point. Under this model,
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md)
and
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.md)
need a fixed `odds_ratio`. Next, [Section 9](#structured) introduces
models that assume how tests depend on each other.

## 9. Models for the dependence between tests

### Log-linear and random effects models

So far, every analysis has used `model = saturated()`, which puts no
restriction on how the tests depend on each other among diseased or
healthy subjects.
[baysesp](https://github.com/giovannitinervia9/baysesp) also provides
two structured model families that assume a form for that dependence
within each disease group.

The first,
[`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md),
models profile probabilities on the log scale: `interaction_order = 1`
assumes *conditional independence* (given disease status, one test gives
no information about another); `interaction_order = 2` allows pairwise
associations via log odds ratios; `interaction_order` equal to the
number of tests imposes no restriction (Baker 1995). The second,
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md),
links all tests within each disease group to a shared unobserved
(*latent*) normal variable, with one *loading* per test and disease
group (Qu et al. 1996; Dendukuri and Joseph 2001).

### A study with three dependent tests

Tests often err together: a mild case of disease may be missed by every
test at once (Vacek 1985; Torrance-Rynard and Walter 1997). To
illustrate, we simulate `n = 10000` subjects with three tests (`A`, `B`,
`C`), `prevalence = 0.2`, true sensitivities 0.9, 0.8, 0.7, true
specificities 0.85, 0.9, 0.95, `odds_ratio = 1` (MAR), and
`verification_prob = c(0.1, rep(0.8, 6), 1)`. We pass
`dependence = latent_dependence()`—the same structure used by
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md)—then
summarize the data with
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md)
into `d3` and print it:

``` r

set.seed(2026)
study3 <- simulate_study(
  n = 10000,
  prevalence = 0.2,
  sensitivity = c(A = 0.9, B = 0.8, C = 0.7),
  specificity = c(A = 0.85, B = 0.9, C = 0.95),
  verification_prob = c(0.1, rep(0.8, 6), 1),
  odds_ratio = 1,
  dependence = latent_dependence(
    diseased_loadings = c(1, 1, 0.5),
    healthy_loadings = c(0.5, 0.5, 0)
  )
)
d3 <- baysesp_data(
  data = study3,
  tests = c("A", "B", "C"),
  verified = "verified",
  reference = "reference",
  counts = NULL
)
d3
#> <baysesp_data> 3 tests, 8 profiles, 10000 subjects, 4041 verified
#> never-verified profiles: none
#> complete verification: no
#> 
#>  A B C positive negative unverified
#>  0 0 0        4      598       5360
#>  1 0 0       87      758        219
#>  0 1 0       27      461        127
#>  1 1 0      304      149        126
#>  0 0 1       34      232         75
#>  1 0 1      150       40         36
#>  0 1 1       44       24         16
#>  1 1 1     1121        8          0
```

The two arguments of
[`latent_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/latent_dependence.md)
are:

- `diseased_loadings`: one loading per test among the diseased, or a
  single value for all tests. A loading of 0 makes a test independent of
  the others. Two tests with loadings b_j and b_k have latent
  correlation b_j b_k / \sqrt{(1 + b_j^2)(1 + b_k^2)}, positive when the
  loadings have the same sign and negative when they have opposite
  signs;
- `healthy_loadings`: the same among the healthy.

With `diseased_loadings = c(1, 1, 0.5)` the latent correlation among the
diseased is 0.5 between `A` and `B` and about 0.32 between `C` and each
of the other two; with `healthy_loadings = c(0.5, 0.5, 0)` it is 0.2
between `A` and `B` among the healthy, and `C` is independent of them.

Here `A` and `B` depend strongly among diseased subjects and `C` weakly,
while among healthy subjects only `A` and `B` depend weakly;
`sensitivity` and `specificity` remain marginal
(`dependence = probit_dependence()` gives correlations of any sign). In
`d3`, look at the totals (3 tests, 8 profiles, 10000 subjects, 4041
verified, `never-verified profiles: none`) and counts: `0 0 0` has 4
diseased, 598 healthy, and 5360 unverified; `1 1 1` has 1121 diseased, 8
healthy, and 0 unverified.

### Fitting the structured models

We fit four models to `d3` with `seed = 1` and `verification = mar()`:
`model = saturated()`, `model = loglinear(interaction_order = 1)`,
`model = loglinear(interaction_order = 2)`, and
`model = random_effects()`:

``` r

fit3_sat <- baysesp(data = d3, model = saturated(), seed = 1)
fit3_ci <- baysesp(
  data = d3,
  model = loglinear(
    interaction_order = 1,
    prevalence_prior = prior_beta(mean = 0.5, precision = 2),
    sensitivity_prior = prior_beta(mean = 0.5, precision = 2),
    specificity_prior = prior_beta(mean = 0.5, precision = 2),
    interactions_prior = prior_normal(mean = 0, sd = 1),
    verification = mar()
  ),
  seed = 1
)
fit3_ll2 <- baysesp(data = d3, model = loglinear(interaction_order = 2), seed = 1)
fit3_re <- baysesp(
  data = d3,
  model = random_effects(
    prevalence_prior = prior_beta(mean = 0.5, precision = 2),
    sensitivity_prior = prior_beta(mean = 0.5, precision = 2),
    specificity_prior = prior_beta(mean = 0.5, precision = 2),
    loadings_prior = prior_normal(mean = 0, sd = 1),
    positive_loadings = TRUE,
    verification = mar()
  ),
  seed = 1
)
```

For
[`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md),
the seven arguments are:

- `interaction_order`: largest number of tests in an interaction, from 1
  up to the number of tests;
- `prevalence_prior`: prior on the prevalence;
- `sensitivity_prior` and `specificity_prior`: priors on the sensitivity
  and on the specificity, a beta prior
  ([`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.md)
  or
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md))
  for all tests or a list with one per test (default uniform). With
  `interaction_order = 1` they are the priors of \mathrm{Se}\_k and
  \mathrm{Sp}\_k. With order 2 or more they act on the sensitivity and
  specificity of test k among the subjects negative on all the other
  tests, P(T_k = 1 \mid D = 1, T_j = 0\\ (j \neq k)) and P(T_k = 0 \mid
  D = 0, T_j = 0\\ (j \neq k)); the priors implied on the marginal
  \mathrm{Se}\_k and \mathrm{Sp}\_k also depend on `interactions_prior`;
- `interactions_prior`: prior on the interactions (log odds ratios
  between tests); unused with order 1;
- `verification`: verification assumption (`verification = mar()` or
  `verification = mnar()`), as in
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md);
- `reference`: the reference standard, `reference = perfect()` (default)
  or `reference = imperfect()` ([Section 11](#imperfect)), as in
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md).

For
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md),
the seven arguments are:

- `prevalence_prior`: prior on the prevalence;
- `sensitivity_prior` and `specificity_prior`: priors on the sensitivity
  and on the specificity, as in
  [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md).
  Here they are exactly the priors of \mathrm{Se}\_k and \mathrm{Sp}\_k,
  whatever the loadings;
- `loadings_prior`: prior on the loadings;
- `positive_loadings`: `TRUE` (default) keeps loadings positive so tests
  correlate positively, as usual when measuring one condition; `FALSE`
  allows negative dependence but can make the MCMC sampler unreliable;
- `verification`: verification assumption (`verification = mar()` or
  `verification = mnar()`);
- `reference`: the reference standard, as in
  [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md).

To compare the four fits, a small helper `sensitivities()` calls
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md)
and extracts `prevalence`, `Se[A]`, `Se[B]`, and `Se[C]`:

``` r

sensitivities <- function(fits) {
  rows <- lapply(names(fits), function(m) {
    acc <- test_accuracy(fit = fits[[m]])
    acc <- acc[acc$quantity %in% c("prevalence", "Se[A]", "Se[B]", "Se[C]"), ]
    data.frame(model = m, acc[, c("quantity", "mean", "lower", "upper")])
  })
  do.call(rbind, rows)
}
sensitivities(list(saturated = fit3_sat, independence = fit3_ci,
                   order_2 = fit3_ll2, random_effects = fit3_re))
#>              model   quantity      mean     lower     upper
#> 1        saturated prevalence 0.1975868 0.1890037 0.2070433
#> 2        saturated      Se[A] 0.9100126 0.8853297 0.9297047
#> 6        saturated      Se[B] 0.8090733 0.7841821 0.8303680
#> 10       saturated      Se[C] 0.7076716 0.6827422 0.7324380
#> 11    independence prevalence 0.1945184 0.1868211 0.2026585
#> 21    independence      Se[A] 0.9292717 0.9165834 0.9413578
#> 61    independence      Se[B] 0.8289812 0.8115444 0.8460859
#> 101   independence      Se[C] 0.7162347 0.6950885 0.7364342
#> 12         order_2 prevalence 0.1971844 0.1888755 0.2056009
#> 22         order_2      Se[A] 0.9118878 0.8934664 0.9286490
#> 62         order_2      Se[B] 0.8110037 0.7901856 0.8312461
#> 102        order_2      Se[C] 0.7086037 0.6854871 0.7310606
#> 13  random_effects prevalence 0.1971092 0.1888146 0.2053050
#> 23  random_effects      Se[A] 0.9119951 0.8942614 0.9278114
#> 63  random_effects      Se[B] 0.8111520 0.7898761 0.8306977
#> 103 random_effects      Se[C] 0.7087627 0.6870552 0.7312027
```

Look at how each model compares with the true values (0.2, 0.9, 0.8,
0.7): `saturated` (0.198, 0.910, 0.809, 0.708), `order_2` (0.197, 0.911,
0.811, 0.709), and `random_effects` (0.197, 0.912, 0.811, 0.709) recover
them well. `independence` (`interaction_order = 1`) overestimates
`Se[A]` (0.929, 0.917 to 0.941) and `Se[B]` (0.829, 0.811 to 0.847),
excluding 0.9 and 0.8, because treating dependent tests as independent
makes shared errors look like accuracy. With every profile verified,
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
needs no dependence assumption, so structured models add little here.

Dependence also matters for rules combining tests. With
[`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.md),
a rule is a function taking the profile matrix (one row per profile,
columns named by test) and returning whether each is positive. We define
`confirmed` (“positive if `A` is positive and `B` or `C` confirms it”)
and compare `"A"` with `confirmed` via
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.md):

``` r

confirmed <- test_rule(
  name = "A confirmed",
  positive = function(profiles) {
    profiles[, "A"] == 1 & (profiles[, "B"] == 1 | profiles[, "C"] == 1)
  }
)
rule_accuracy(fit = fit3_sat, rules = list("A", confirmed))
#>           quantity      mean    median     lower     upper identified
#> 1            Se[A] 0.9100126 0.9110225 0.8853297 0.9297047       TRUE
#> 2            Sp[A] 0.8502528 0.8502589 0.8423825 0.8576693       TRUE
#> 3           PPV[A] 0.5993937 0.5995036 0.5814815 0.6170628       TRUE
#> 4           NPV[A] 0.9745750 0.9748771 0.9669782 0.9804640       TRUE
#> 5  Se[A confirmed] 0.8543964 0.8552998 0.8287026 0.8757106       TRUE
#> 6  Sp[A confirmed] 0.9691660 0.9692148 0.9648662 0.9731721       TRUE
#> 7 PPV[A confirmed] 0.8721592 0.8723020 0.8548828 0.8884455       TRUE
#> 8 NPV[A confirmed] 0.9643044 0.9645591 0.9570782 0.9700670       TRUE
```

In
[`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.md),
the two arguments are:

- `name`: label of the rule in the output table;
- `positive`: function returning `TRUE` for positive profiles and
  `FALSE` otherwise.

In the output, confirmation lowers sensitivity (`Se[A]` 0.910 to
`Se[A confirmed]` 0.854) while raising specificity (`Sp[A]` 0.850 to
0.969) and `PPV` (0.599 to 0.872, with `NPV` moving from 0.975 to
0.964), and `identified` is `TRUE` throughout. Combined rules must use a
model allowing dependence (`model = saturated()`,
`model = loglinear(interaction_order = 2)` or higher, or
`model = random_effects()`).

### When some profiles are never verified

The difference between models becomes critical when some profiles are
never verified. We simulate `study3_never` from the same population,
changing only `verification_prob = c(0, rep(0.8, 6), 1)` so
triple-negative subjects (`0 0 0`) are never verified, and build
`d3_never`:

``` r

set.seed(2026)
study3_never <- simulate_study(
  n = 10000,
  prevalence = 0.2,
  sensitivity = c(A = 0.9, B = 0.8, C = 0.7),
  specificity = c(A = 0.85, B = 0.9, C = 0.95),
  verification_prob = c(0, rep(0.8, 6), 1),
  odds_ratio = 1,
  dependence = latent_dependence(
    diseased_loadings = c(1, 1, 0.5),
    healthy_loadings = c(0.5, 0.5, 0)
  )
)
d3_never <- baysesp_data(
  data = study3_never,
  tests = c("A", "B", "C"),
  verified = "verified",
  reference = "reference",
  counts = NULL
)
```

Now we fit `model = loglinear(interaction_order = 1)`,
`model = loglinear(interaction_order = 2)`, and
`model = random_effects()` to `data = d3_never`, alongside
`model = saturated(unverified_prevalence_prior = elicit_beta(mean = 0.02, upper = 0.05))`.
Structured models take no prior on `0 0 0` because their assumed
structure fills it in:

``` r

fit3n_ci <- baysesp(data = d3_never, model = loglinear(interaction_order = 1), seed = 1)
fit3n_ll2 <- baysesp(data = d3_never, model = loglinear(interaction_order = 2), seed = 1)
fit3n_re <- baysesp(data = d3_never, model = random_effects(), seed = 1)
#> Warning: The largest R-hat is 1.53, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
fit3n_sat <- baysesp(
  data = d3_never,
  model = saturated(unverified_prevalence_prior = elicit_beta(mean = 0.02, upper = 0.05)),
  seed = 1
)
```

Notice the [rstan](https://mc-stan.org/rstan/) warnings on `fit3n_re`:
one divergent transition, `The largest R-hat is 1.53` (meaning the
Markov chains did not mix) and both bulk and tail effective sample sizes
are too low. Next, we run `sensitivities()` on the three structured
fits:

``` r

sensitivities(list(independence = fit3n_ci, order_2 = fit3n_ll2,
                   random_effects = fit3n_re))
#>              model   quantity      mean     lower     upper
#> 1     independence prevalence 0.1953353 0.1874344 0.2032667
#> 2     independence      Se[A] 0.9276658 0.9145406 0.9400566
#> 6     independence      Se[B] 0.8322502 0.8146705 0.8498236
#> 10    independence      Se[C] 0.7122842 0.6923109 0.7325706
#> 11         order_2 prevalence 0.1999705 0.1916471 0.2086709
#> 21         order_2      Se[A] 0.9028841 0.8775643 0.9224495
#> 61         order_2      Se[B] 0.8084350 0.7829065 0.8309064
#> 101        order_2      Se[C] 0.6979987 0.6736609 0.7211821
#> 12  random_effects prevalence 0.2931294 0.1913374 0.5879100
#> 22  random_effects      Se[A] 0.7497621 0.2781880 0.9230916
#> 62  random_effects      Se[B] 0.6708816 0.2481710 0.8299138
#> 102 random_effects      Se[C] 0.5798321 0.2156167 0.7216010
```

The three models give three different answers: `independence` again
overestimates `Se[A]` (0.928), `Se[B]` (0.832), and `Se[C]` (0.712)
without any warning; `order_2` stays near truth (0.200, 0.904, 0.809,
0.698); and `random_effects` gives a distorted `prevalence` mean (0.481,
0.194 to 0.594) and `Se[A]` (0.438, 0.276 to 0.918). To see why
`fit3n_re` failed, we check each chain’s mean `prevalence` via
[`posterior::extract_variable_matrix()`](https://mc-stan.org/posterior/reference/extract_variable_matrix.html):

``` r

colMeans(posterior::extract_variable_matrix(fit3n_re@draws, "prevalence"))
#>         1         2         3         4 
#> 0.5741164 0.1994698 0.1995423 0.1993891
```

Chain 3 averages 0.199 (near 0.2), while chains 1, 2, and 4 average
0.574, 0.575, and 0.575, placing most diseased subjects in `0 0 0`.
Without verified `0 0 0` subjects, both explanations fit the data under
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md),
splitting the chains across separated modes; a non-convergent fit like
`fit3n_re` must never be used.

By contrast,
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
exposes the full range compatible with the data, which we inspect via
`accuracy_bounds(fit = fit3n_sat)`:

``` r

accuracy_bounds(fit = fit3n_sat)
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1947730   0.7906172 0.1870416 0.7984846
#> 2      Se[A]   0.2284660   0.9274812 0.2190242 0.9391424
#> 3      Sp[A]   0.4301776   0.8518883 0.4088486 0.8596628
#> 4      Se[B]   0.2045237   0.8301409 0.1957153 0.8475305
#> 5      Sp[B]   0.6214616   0.9016596 0.5997606 0.9083200
#> 6      Se[C]   0.1765615   0.7168516 0.1681971 0.7375715
#> 7      Sp[C]   0.8153309   0.9520483 0.7979150 0.9567550
```

Look at `lower_bound` and `upper_bound` (and credible limits `lower` and
`upper`): `prevalence` can lie from 0.195 to 0.791 (0.187 to 0.799), and
`Se[A]` from 0.228 to 0.927 (0.219 to 0.939). Within this range only the
assumed structure chooses; `independence` sits at the edge (`prevalence`
0.196, `Se[A]` 0.928), implying almost no diseased subjects in `0 0 0`.

This precision comes from the assumed structure, not the data, so a
wrong structure gives a wrong answer with a confident interval (Albert
and Dodd 2004, 2008). The same holds for `odds_ratio` under
`verification = mnar()`, which structured models appear to estimate.
Their `identified` column is `TRUE` only for quantities not involving
never-verified profiles (and under MAR); quantities relying on
never-verified profiles or `odds_ratio` under MNAR are *not identified*
from the data alone. Use
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.md)
to see the induced prior on accuracy, and
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)
to refit for each `odds_ratio` (forwarding arguments like `seed` to
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)).

### Which model to choose

The table below summarizes which model and tools fit each setting:

| Situation | Model |
|----|----|
| Every profile has verified subjects | `model = saturated()`: structured models add little; use them to check that conclusions agree. |
| Some profiles are never verified | `model = saturated()` with an explicit `unverified_prevalence_prior`, paired with [`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.md), [`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md), and [`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md); a structured model is a check only if its structure is right and convergence is clean. |
| Verification may depend on the disease | Any model with a tipping-point [`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md) on `odds_ratio`, or `verification = mnar()` with an elicited `odds_ratio_prior`. |
| Rules that combine tests | A model not assuming conditional independence: `model = saturated()`, `model = loglinear(interaction_order = 2)` or higher, or `model = random_effects()`. |

## 10. Comparing models

### Predictive accuracy and posterior predictive checks

When several models are fitted to the same study,
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.md)
evaluates how well each one predicts the observed data. Every model
assigns probabilities to the cells of the observed table—for each
profile, the counts of verified subjects with a positive and with a
negative reference result (`positive` and `negative`; with a perfect
reference standard, the verified diseased and healthy), and of
unverified subjects. Predictive performance is measured by the *expected
log predictive density* (elpd) of a new subject, estimated by
leave-one-out cross-validation: each subject is predicted from all the
others, and the log predictive probabilities are summed (Vehtari et al.
2017), with higher values indicating better predictions. For
`model = saturated()` with a perfect reference standard, or with fixed
values of its accuracy, leave-one-out is computed in closed form; for
structured models, and for the saturated model with priors on the
reference accuracy, it is estimated by Pareto smoothed importance
sampling (Vehtari et al. 2024), refitting exactly for any cell where the
importance-sampling estimate is unreliable. The widely applicable
information criterion (WAIC) (Watanabe 2010) is reported alongside as a
second estimate. Each model is also evaluated with *posterior predictive
checks* (Gelman et al. 1996): replicated tables of the same size are
simulated from the posterior draws and compared with the observed
counts.

Alongside the four MAR fits to `d3` from [Section
9](#fitting-structured), we also fit a log-linear model of order 2 where
verification may depend on the disease (`verification = mnar()`):

``` r

fit3_ll2_mnar <- baysesp(
  data = d3,
  model = loglinear(interaction_order = 2, verification = mnar()),
  seed = 1
)
```

Now we compare all five fits to `d3` with
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.md)
after setting `set.seed(1)`:

``` r

set.seed(1)
comparison <- compare_models(
  saturated = fit3_sat,
  independence = fit3_ci,
  order_2 = fit3_ll2,
  order_2_mnar = fit3_ll2_mnar,
  random_effects = fit3_re,
  refit = TRUE,
  verified_prior = prior_beta(mean = 0.5, precision = 2),
  level = 0.95
)
comparison
#> Expected log predictive density of a new subject (leave-one-out)
#> 
#>  model           elpd_loo se_loo elpd_diff se_diff p_loo
#>  random_effects -18138.84 144.17      0.00    0.00 17.92
#>  order_2        -18140.27 144.21     -1.43    1.20 19.69
#>  order_2_mnar   -18141.28 144.26     -2.44    1.38 20.25
#>  saturated      -18142.39 144.22     -3.55    1.19 21.97
#>  independence   -18188.08 144.72    -49.24   10.95 14.04
#> 
#> Reliability of the estimates and fit to the data
#> 
#>  model          loo_method high_k elpd_waic p_waic ppc_pvalue
#>  random_effects psis            0 -18138.82  17.90       0.61
#>  order_2        psis            0 -18140.24  19.66       0.56
#>  order_2_mnar   psis            0 -18141.26  20.23       0.51
#>  saturated      exact           - -18142.40  21.98       0.48
#>  independence   psis            0 -18188.06  14.03       0.00
#> 
#> elpd_diff: difference from the first model, with standard error se_diff.
#> high_k: cells with Pareto k > 0.7 (- for exact leave-one-out, which has no k).
#> ppc_pvalue: posterior predictive p-value of the chi-square discrepancy
#> between observed and expected counts.
```

- `saturated`, `independence`, `order_2`, `order_2_mnar`,
  `random_effects`: the fitted models to compare, all fitted to the same
  data; the argument names label the rows of the output;
- `refit`: if `TRUE`, refits a structured model for any cell whose
  importance-sampling estimate is unreliable (Pareto k \> 0.7); if
  `FALSE`, only warns;
- `verified_prior`: prior on the probability that a subject with a given
  profile is verified, shared across all MAR models (default uniform).
  The observed table includes verification status so that models with
  `verification = mar()` and `verification = mnar()` can be compared on
  the same data. Under MAR, this verification component does not depend
  on test accuracy: using one prior for all MAR models keeps it
  identical across them so that it cancels in their differences (within
  the comparison only, it replaces the `verified_prior` of
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)).
  Models with `verification = mnar()` keep their own verification priors
  (`intercepts_prior` and `odds_ratio_prior` in
  `verification = mnar()`);
- `level`: probability of the posterior predictive intervals of the
  replicated counts (default 0.95).

Setting `set.seed(1)` makes the output reproducible, because the
replicated tables and the verification probabilities of the MAR models
are drawn in R.

Printing `comparison` produces two tables with one row per model, ranked
from best to worst predictive accuracy. The first table compares
out-of-sample predictive performance:

- `elpd_loo`: expected log predictive density from leave-one-out
  cross-validation—the sum over all subjects of the log predictive
  probability assigned to each subject’s observed cell (for instance,
  verified `positive` with profile `(1,1,0)`) when that subject is left
  out. Because `elpd_loo` is always negative and scales with sample
  size, its absolute value carries little meaning on its own; only
  differences between models matter, with higher (less negative) values
  being better;
- `se_loo`: standard error of `elpd_loo`, reflecting subject-to-subject
  variability shared by all models; do not use it to compare models;
- `elpd_diff`: difference in `elpd_loo` relative to the top-ranked model
  (0 for the first row, negative for the rest);
- `se_diff`: standard error of `elpd_diff`, computed subject by subject
  so the shared variability cancels; a difference smaller than about
  twice `se_diff` is not clear evidence in favor of either model;
- `p_loo`: effective number of parameters, measuring the gap between
  in-sample fit and out-of-sample predictive accuracy; it grows with
  model flexibility, and values far above the actual number of
  parameters warn that some observations strongly influence the fit.

The second table reports the reliability of these estimates and how well
each model reproduces the observed counts:

- `loo_method`: method used for `elpd_loo`—`"exact"` for
  `model = saturated()`, where leave-one-out has a closed form; `"psis"`
  for structured models estimated by Pareto smoothed importance
  sampling; or `"psis, 2 refits"` when two cells were recomputed with
  exact refits;
- `high_k`: number of cells with an unreliable importance-sampling
  estimate (Pareto k \> 0.7). With `refit = TRUE`, those cells are
  refitted so the estimate remains reliable; with `refit = FALSE`, any
  value above 0 produces a warning. For `model = saturated()`,
  leave-one-out is exact and has no Pareto k, so `high_k` is shown as
  `-`;
- `elpd_waic`, `p_waic`: the same two quantities estimated by WAIC, an
  approximation to leave-one-out; they should stay close to `elpd_loo`
  and `p_loo`, and a difference larger than 1 triggers a warning to
  trust `elpd_loo`;
- `ppc_pvalue`: posterior predictive p-value for the whole table. For
  each posterior draw, a table of the same size is simulated and its
  chi-square discrepancy from the expected counts is compared with the
  observed table’s; `ppc_pvalue` is the proportion of simulated tables
  at least as extreme as the observed one. Values near 0 indicate that
  the model fails to reproduce the data, whereas values away from 0
  (such as 0.3 or 0.6) indicate no detectable misfit rather than the
  probability that a model is true.

In the output, `random_effects`—the model that simulated `d3`—ranks
first (`elpd_loo` -18138.80). Both `order_2` (`elpd_diff` -1.50,
`se_diff` 1.19) and `order_2_mnar` (-2.43, `se_diff` 1.37) predict
essentially as well. `saturated` is 3.59 lower (`se_diff` 1.19), more
than twice `se_diff`: it reproduces the table just as well but uses more
parameters (`p_loo` 21.98 versus 17.87), and here the extra parameters
cost some predictive accuracy. The difference is still small on the
scale of `elpd_loo` (about 4 units over 10000 subjects), so it is a
preference for the structured models, not a sign that `saturated`
misfits. `independence` is clearly worse, trailing by 49.20 (`se_diff`
10.95). Across the structured models, `high_k` is 0 so no refits were
needed, `elpd_waic` agrees with `elpd_loo` within 0.2 for all five
models, and `ppc_pvalue` lies between 0.49 and 0.61 for four models but
drops to 0.00 for `independence`: conditional independence fails to
reproduce the observed table. Allowing verification to depend on the
disease (`order_2_mnar`) does not improve predictions, though this does
not confirm MAR because in structured models the verification odds ratio
is driven by the assumed dependence structure rather than directly by
the data.

To see which cells `independence` misses, we inspect the `checks` data
frame inside `comparison` (one row per model and cell) and filter for
`p_value < 0.05`:

``` r

checks <- comparison$checks
checks[checks$model == "independence" & checks$p_value < 0.05, ]
#>           model profile     cell observed  expected lower   upper p_value
#> 25 independence (0,0,0) positive        4   0.67150     0   3.000  0.0045
#> 35 independence (1,1,0) negative      149  87.50500    68 109.000  0.0000
#> 37 independence (0,0,1) positive       34  13.16975     6  22.000  0.0000
#> 40 independence (1,0,1) positive      150 185.22225   151 222.025  0.0480
#> 43 independence (0,1,1) positive       44  65.30150    46  87.000  0.0330
```

Each row reports the `observed` count, the `expected` count under the
model, the 95% interval of replicated counts (`lower` and `upper`), and
the two-sided cell `p_value`. Five cells fall outside their intervals.
The largest discrepancies are in `(1,1,0)` `negative` (verified
healthy)—149 observed against 87.5 expected (68 to 108), because `A` and
`B` err together among healthy subjects—and `(0,0,1)` `positive`
(verified diseased)—34 observed against 13.1 expected (6 to 21). In
`(0,0,0)` `positive`, 4 observed subjects also exceed what conditional
independence allows (0 to 3): when tests are dependent, a diseased
subject missed by one test is more likely to be missed by the others
too.

Calling `plot(comparison)` displays these posterior predictive checks
graphically, showing each cell’s observed count (orange) alongside the
95% interval of replicated counts (blue):

``` r

plot(comparison)
```

![](baysesp_files/figure-html/unnamed-chunk-50-1.png)

Counts are plotted on a square-root scale so both small and large cells
remain readable, and each model label repeats its `ppc_pvalue`. For
`random_effects`, `order_2`, `order_2_mnar`, and `saturated`, every
orange point lies inside its blue interval; for `independence`, several
points fall outside in the five cells listed above.

### What the comparison cannot tell

Because
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.md)
evaluates only the observed cells, it cannot separate models that assign
identical probabilities to the observed data. Two
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
models on `d3_never` that differ only in `unverified_prevalence_prior`
predict the observed table identically. We fit a second saturated model
with a higher prior on `(0,0,0)` (`mean = 0.1`, `upper = 0.2`) and
compare it with `fit3n_sat`:

``` r

fit3n_sat_high <- baysesp(
  data = d3_never,
  model = saturated(unverified_prevalence_prior = elicit_beta(mean = 0.1, upper = 0.2)),
  seed = 1
)
```

``` r

compare_models(
  low_prior = fit3n_sat,
  high_prior = fit3n_sat_high,
  refit = TRUE,
  verified_prior = prior_beta(mean = 0.5, precision = 2),
  level = 0.95
)
#> Warning: Models low_prior, high_prior give the same probability to the observed
#> data: they differ at most in the prior on the never-verified profiles, in the
#> verification mechanism or in verified_prior, which do not change the
#> comparison. The comparison cannot tell them apart: use sensitivity_analysis()
#> to see the effect of these choices.
#> Expected log predictive density of a new subject (leave-one-out)
#> 
#>  model       elpd_loo se_loo elpd_diff se_diff p_loo
#>  low_prior  -16167.90 148.65      0.00    0.00 19.96
#>  high_prior -16167.90 148.65      0.00    0.00 19.95
#> 
#> Reliability of the estimates and fit to the data
#> 
#>  model      loo_method high_k elpd_waic p_waic ppc_pvalue
#>  low_prior  exact           - -16167.97  20.02       0.49
#>  high_prior exact           - -16167.81  19.86       0.49
#> 
#> elpd_diff: difference from the first model, with standard error se_diff.
#> high_k: cells with Pareto k > 0.7 (- for exact leave-one-out, which has no k).
#> ppc_pvalue: posterior predictive p-value of the chi-square discrepancy
#> between observed and expected counts.
```

Both models share the exact same `elpd_loo` (-16167.90) and `elpd_diff`
(0.00), and the warning explains why: the proportion of diseased
subjects in the never-verified profile `(0,0,0)` is *not identified*—its
prior never enters the likelihood of the observed counts—so the data
cannot choose between the two priors even though they yield different
accuracy estimates.

For quantities that are *not identified*, use
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md)
and
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)
([Section 7](#never-verified) and [Section 8](#mnar)). For the same
reason, strong predictive accuracy on the observed cells does not
confirm what a structured model implies about never-verified profiles or
about `odds_ratio` under `verification = mnar()`.

## 11. An imperfect reference standard

### Why it matters

So far the reference standard was assumed to have no errors: a verified
subject with a positive reference result was diseased, and one with a
negative result was healthy. Many reference standards misclassify some
subjects, and treating them as perfect biases the accuracy of the tests
(Joseph et al. 1995). The verified subjects of a profile then show only
the proportion of *positive reference results*, which mixes the diseased
detected by the reference standard with the healthy it wrongly calls
positive. To separate the two, the sensitivity and specificity of the
reference standard are needed, and the data alone cannot estimate them
(Gustafson 2015): they enter as known values or as priors.

We simulate the population of [Section 2](#data) once more, now with a
reference standard of sensitivity 0.95 and specificity 0.98.
[`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.md)
returns both `disease`, the true status that a real study does not
observe, and `reference`, the result of the reference standard. We build
the data without `verified`: a missing `reference` then means that the
subject was not verified, and
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md)
reports how many were.

``` r

set.seed(2027)
study_ref <- simulate_study(
  n = 3000,
  prevalence = 0.15,
  sensitivity = c(A = 0.85, B = 0.70),
  specificity = c(A = 0.90, B = 0.95),
  verification_prob = c(0.1, 0.8, 0.8, 1),
  reference_sensitivity = 0.95,
  reference_specificity = 0.98
)
d_ref <- baysesp_data(data = study_ref, tests = c("A", "B"), reference = "reference")
#> verified subjects (reference not NA): 932
```

### Known accuracy

If the accuracy of the reference standard is known, for example from a
validation study, `imperfect(sensitivity = , specificity = )` fixes it.
We fit the model that treats the reference standard as perfect and the
one that uses its accuracy:

``` r

fit_naive <- baysesp(data = d_ref, seed = 1)
fit_known <- baysesp(
  data = d_ref,
  model = saturated(reference = imperfect(sensitivity = 0.95, specificity = 0.98)),
  seed = 1
)
```

``` r

acc_naive <- test_accuracy(fit = fit_naive)
acc_known <- test_accuracy(fit = fit_known)
fit_known
#> <baysesp_fit> saturated model, MAR verification, 4 chains x 1000 draws (rstan)
#> Convergence: max R-hat 1.002, min bulk ESS 2003, min tail ESS 899, 0 divergent transitions
#> 
#>    quantity  mean median lower upper identified
#>  prevalence 0.157  0.156 0.137 0.183      FALSE
#>       Se[A] 0.822  0.827 0.713 0.899      FALSE
#>       Sp[A] 0.906  0.906 0.893 0.918      FALSE
#>      PPV[A] 0.620  0.621 0.575 0.664      FALSE
#>      NPV[A] 0.964  0.966 0.935 0.981      FALSE
#>       Se[B] 0.694  0.698 0.599 0.770      FALSE
#>       Sp[B] 0.945  0.945 0.935 0.955      FALSE
#>      PPV[B] 0.701  0.701 0.651 0.749      FALSE
#>      NPV[B] 0.943  0.944 0.916 0.961      FALSE
#> 
#> Odds ratio of verification fixed at 1 (MAR).
#> Reference standard with sensitivity fixed at 0.95 and specificity fixed at 0.98: the results depend on these values.
```

Treating the reference standard as perfect gives a sensitivity of `A` of
0.741 and a prevalence of 0.168; with its accuracy, 0.822 and 0.157,
against the true 0.85 and 0.15. The false positives of the reference
standard fall mostly in the profile `(0,0)`, the most frequent, where
they add diseased subjects that both tests miss and lower the
sensitivities. The printout ends with a note: the column `identified` is
now `FALSE` everywhere, because every result depends on the values
assumed for the reference standard, as it depends on a fixed odds ratio
in [Section 8](#mnar).

### Uncertain accuracy

More often the accuracy of the reference standard is known only
approximately. `imperfect(sensitivity_prior = , specificity_prior = )`
gives it priors, which are required and have no default;
[`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md)
turns a plausible value and a bound into one:

``` r

fit_prior <- baysesp(
  data = d_ref,
  model = saturated(reference = imperfect(
    sensitivity_prior = prior_beta(mean = 0.95, precision = 100),
    specificity_prior = prior_beta(mean = 0.98, precision = 300)
  )),
  seed = 1
)
```

``` r

acc_prior <- test_accuracy(fit = fit_prior)
acc_prior[acc_prior$quantity %in% c("prevalence", "Se[A]", "Sp[A]", "Se[reference]",
                                    "Sp[reference]"), ]
#>         quantity      mean    median     lower     upper identified
#> 1     prevalence 0.1581051 0.1570316 0.1360230 0.1863706      FALSE
#> 2          Se[A] 0.8201038 0.8253667 0.7077183 0.8990570      FALSE
#> 3          Sp[A] 0.9063408 0.9065491 0.8923211 0.9193955      FALSE
#> 10 Se[reference] 0.9465914 0.9474711 0.9063087 0.9814697      FALSE
#> 11 Sp[reference] 0.9790705 0.9796908 0.9624567 0.9917412      FALSE
```

The intervals are wider than with known values: the uncertainty on the
reference standard carries over to the tests. The last two rows are the
posterior of the sensitivity and specificity of the reference standard.
The data cannot estimate them, but they exclude some values. Among the
verified subjects with profile `(1,1)` most results are positive, and a
reference standard less sensitive than that proportion could not produce
them, even among diseased subjects only; likewise the profile `(0,0)`
bounds the specificity from below.
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.md)
gives these limits, which are estimated from the data. It works from the
fit that treats the reference standard as perfect, `fit_naive`, whose
proportions of positive results are not restricted by an assumed
accuracy:

``` r

reference_bounds(fit = fit_naive)
#>            quantity      mean    median     lower     upper identified
#> 1 min Se[reference] 0.9112706 0.9120746 0.8759797 0.9415853       TRUE
#> 2 min Sp[reference] 0.9631776 0.9645322 0.9346900 0.9835772       TRUE
```

Any pair of values above both limits explains the data equally well; the
priors decide among them.

### How much the results depend on the reference standard

[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)
recomputes the accuracy for other reference standards without a new fit.
The proportions of positive reference results estimated by `fit_naive`
are paired with each sensitivity and specificity of the reference
standard;
[`reference_grid()`](https://giovannitinervia9.github.io/baysesp/reference/reference_grid.md)
builds the pairs:

``` r

sa <- sensitivity_analysis(
  fit = fit_naive,
  reference = reference_grid(sensitivity = c(0.95, 1), specificity = c(0.97, 0.98, 1))
)
sa[sa$quantity == "Se[A]", c("reference", "discarded", "mean", "lower", "upper")]
#>               reference discarded      mean     lower     upper
#> 2  Se = 0.95, Sp = 0.97   0.32475 0.8468797 0.7455834 0.9088273
#> 11    Se = 1, Sp = 0.97   0.32200 0.8465021 0.7477155 0.9090641
#> 20 Se = 0.95, Sp = 0.98   0.07200 0.8217870 0.7131075 0.8975547
#> 29    Se = 1, Sp = 0.98   0.06850 0.8205928 0.7115160 0.8976419
#> 38    Se = 0.95, Sp = 1   0.00350 0.7401668 0.6486670 0.8173759
#> 47              perfect   0.00000 0.7408667 0.6540862 0.8169917
```

The sensitivity of `A` depends mostly on the specificity of the
reference standard and hardly on its sensitivity: a few false positives
of the reference standard in the large profile `(0,0)` move it far. The
column `discarded` gives the proportion of posterior draws that a pair
of values does not fit; a large proportion means that the data
contradict that reference standard.

[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md),
again from `fit_naive`, gives the range of each quantity when the
accuracy of the reference standard varies over intervals, here every
sensitivity compatible with the data and a specificity of at least 0.95:

``` r

accuracy_bounds(fit = fit_naive, reference_sensitivity = c(0, 1),
                reference_specificity = c(0.95, 1))
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1365278   0.1831985 0.1235982 0.2107562
#> 2      Se[A]   0.7425461   0.8855233 0.6540862 0.9202350
#> 3      Sp[A]   0.8991996   0.9120367 0.8866718 0.9237301
#> 4      Se[B]   0.6231935   0.7484259 0.5447496 0.7967206
#> 5      Sp[B]   0.9383189   0.9495273 0.9281996 0.9583823
```

### Dependence between the reference standard and the tests

The models above assume that, given the disease, the errors of the
reference standard do not depend on the test results. When the cases
that the tests miss are also harder for the reference standard,
`imperfect(dependence = "test")` lets its accuracy change with each test
result, and `imperfect(dependence = "profile")` lets each profile have
its own accuracy around a typical value (Dendukuri and Joseph 2001).
Both need a further prior, with no default, and
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.md)
shows the accuracy of the reference standard by profile:

``` r

fit_dep <- baysesp(
  data = d_ref,
  model = saturated(reference = imperfect(
    sensitivity_prior = prior_beta(mean = 0.95, precision = 100),
    specificity_prior = prior_beta(mean = 0.98, precision = 300),
    dependence = "test",
    dependence_prior = prior_normal(mean = 0, sd = 0.5)
  )),
  seed = 1
)
reference_accuracy(fit = fit_dep)
```

The models of this section,
[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md)
with fixed values, priors and dependence, and
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.md)
are available for
[`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
and
[`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md)
too;
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.md),
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md)
and `sensitivity_analysis(reference = )` are available for
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
with a perfect reference standard. There, the structure assumed for the
tests can make the accuracy of the reference standard estimable, as a
further test of a latent class model; as in [Section 9](#structured),
this information comes from the assumed structure, not from the data
alone (Albert and Dodd 2004).

## References

Albert, Paul S., and Lori E. Dodd. 2004. “A Cautionary Note on the
Robustness of Latent Class Models for Estimating Diagnostic Error
Without a Gold Standard.” *Biometrics* 60 (2): 427–35.
<https://doi.org/10.1111/j.0006-341X.2004.00187.x>.

Albert, Paul S., and Lori E. Dodd. 2008. “On Estimating Diagnostic
Accuracy from Studies with Multiple Raters and Partial Gold Standard
Evaluation.” *Journal of the American Statistical Association* 103
(481): 61–73. <https://doi.org/10.1198/016214507000000329>.

Alonzo, Todd A. 2005. “Verification Bias-Corrected Estimators of the
Relative True and False Positive Rates of Two Binary Screening Tests.”
*Statistics in Medicine* 24 (3): 403–17.
<https://doi.org/10.1002/sim.1959>.

Baker, Stuart G. 1995. “Evaluating Multiple Diagnostic Tests with
Partial Verification.” *Biometrics* 51 (1): 330–37.
<https://doi.org/10.2307/2533339>.

Begg, Colin B., and Robert A. Greenes. 1983. “Assessment of Diagnostic
Tests When Disease Verification Is Subject to Selection Bias.”
*Biometrics* 39 (1): 207–15. <https://doi.org/10.2307/2530820>.

Buzoianu, Manuela, and Joseph B. Kadane. 2008. “Adjusting for
Verification Bias in Diagnostic Test Evaluation: A Bayesian Approach.”
*Statistics in Medicine* 27 (13): 2453–73.
<https://doi.org/10.1002/sim.3099>.

Carpenter, Bob, Andrew Gelman, Matthew D. Hoffman, et al. 2017. “Stan: A
Probabilistic Programming Language.” *Journal of Statistical Software*
76 (1): 1–32. <https://doi.org/10.18637/jss.v076.i01>.

Dendukuri, Nandini, and Lawrence Joseph. 2001. “Bayesian Approaches to
Modeling the Conditional Dependence Between Multiple Diagnostic Tests.”
*Biometrics* 57 (1): 158–67.
<https://doi.org/10.1111/j.0006-341X.2001.00158.x>.

Gelman, Andrew, Xiao-Li Meng, and Hal Stern. 1996. “Posterior Predictive
Assessment of Model Fitness via Realized Discrepancies.” *Statistica
Sinica* 6 (4): 733–807.
<https://www3.stat.sinica.edu.tw/statistica/j6n4/j6n41/j6n41.htm>.

Gustafson, Paul. 2015. *Bayesian Inference for Partially Identified
Models: Exploring the Limits of Limited Data*. Monographs on Statistics
and Applied Probability. Chapman & Hall/CRC.

Joseph, Lawrence, Theresa W. Gyorkos, and Louis Coupal. 1995. “Bayesian
Estimation of Disease Prevalence and the Parameters of Diagnostic Tests
in the Absence of a Gold Standard.” *American Journal of Epidemiology*
141 (3): 263–72. <https://doi.org/10.1093/oxfordjournals.aje.a117428>.

Kosinski, Andrzej S., and Huiman X. Barnhart. 2003a. “A Global
Sensitivity Analysis of Performance of a Medical Diagnostic Test When
Verification Bias Is Present.” *Statistics in Medicine* 22 (17):
2711–21. <https://doi.org/10.1002/sim.1517>.

Kosinski, Andrzej S., and Huiman X. Barnhart. 2003b. “Accounting for
Nonignorable Verification Bias in Assessment of Diagnostic Tests.”
*Biometrics* 59 (1): 163–71. <https://doi.org/10.1111/1541-0420.00019>.

Little, Roderick J. A., and Donald B. Rubin. 2002. *Statistical Analysis
with Missing Data*. 2nd ed. Wiley.

Martinez, Edson Zangiacomi, Jorge Alberto Achcar, and Francisco
Louzada-Neto. 2006. “Estimators of Sensitivity and Specificity in the
Presence of Verification Bias: A Bayesian Approach.” *Computational
Statistics & Data Analysis* 51 (2): 601–11.
<https://doi.org/10.1016/j.csda.2005.12.021>.

Pepe, Margaret Sullivan, and Todd A. Alonzo. 2001. “Comparing Disease
Screening Tests When True Disease Status Is Ascertained Only for Screen
Positives.” *Biostatistics* 2 (3): 249–60.
<https://doi.org/10.1093/biostatistics/2.3.249>.

Qu, Yinsheng, Ming Tan, and Michael H. Kutner. 1996. “Random Effects
Models in Latent Class Analysis for Evaluating Accuracy of Diagnostic
Tests.” *Biometrics* 52 (3): 797–810. <https://doi.org/10.2307/2533043>.

Rubin, Donald B. 1976. “Inference and Missing Data.” *Biometrika* 63
(3): 581–92. <https://doi.org/10.1093/biomet/63.3.581>.

Schatzkin, Arthur, Robert J. Connor, Philip R. Taylor, and Bill Bunnag.
1987. “Comparing New and Old Screening Tests When a Reference Procedure
Cannot Be Performed on All Screenees.” *American Journal of
Epidemiology* 125 (4): 672–78.
<https://doi.org/10.1093/oxfordjournals.aje.a114580>.

Torrance-Rynard, Vicki L., and Stephen D. Walter. 1997. “Effects of
Dependent Errors in the Assessment of Diagnostic Test Performance.”
*Statistics in Medicine* 16 (19): 2157–75.
<https://doi.org/10.1002/(SICI)1097-0258(19971015)16:19%3C2157::AID-SIM653%3E3.0.CO;2-X>.

Vacek, Pamela M. 1985. “The Effect of Conditional Dependence on the
Evaluation of Diagnostic Tests.” *Biometrics* 41 (4): 959–68.
<https://doi.org/10.2307/2530967>.

Vehtari, Aki, Andrew Gelman, and Jonah Gabry. 2017. “Practical Bayesian
Model Evaluation Using Leave-One-Out Cross-Validation and WAIC.”
*Statistics and Computing* 27 (5): 1413–32.
<https://doi.org/10.1007/s11222-016-9696-4>.

Vehtari, Aki, Andrew Gelman, Daniel Simpson, Bob Carpenter, and
Paul-Christian Bürkner. 2021. “Rank-Normalization, Folding, and
Localization: An Improved \widehat{R} for Assessing Convergence of MCMC
(with Discussion).” *Bayesian Analysis* 16 (2): 667–718.
<https://doi.org/10.1214/20-BA1221>.

Vehtari, Aki, Daniel Simpson, Andrew Gelman, Yuling Yao, and Jonah
Gabry. 2024. “Pareto Smoothed Importance Sampling.” *Journal of Machine
Learning Research* 25 (72): 1–58.
<https://jmlr.org/papers/v25/19-556.html>.

Watanabe, Sumio. 2010. “Asymptotic Equivalence of Bayes Cross Validation
and Widely Applicable Information Criterion in Singular Learning
Theory.” *Journal of Machine Learning Research* 11 (116): 3571–94.
<https://jmlr.org/papers/v11/watanabe10a.html>.

Zhou, Xiao-Hua. 1993. “Maximum Likelihood Estimators of Sensitivity and
Specificity Corrected for Verification Bias.” *Communications in
Statistics – Theory and Methods* 22 (11): 3177–98.
<https://doi.org/10.1080/03610929308831209>.

Zhou, Xiao-Hua. 1998. “Correcting for Verification Bias in Studies of a
Diagnostic Test’s Accuracy.” *Statistical Methods in Medical Research* 7
(4): 337–53. <https://doi.org/10.1177/096228029800700403>.
