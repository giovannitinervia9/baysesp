# Using baysesp

## 1. What `{baysesp}` does

In a diagnostic accuracy study, every subject receives one or more
binary tests, and a *reference standard* is used to assess true disease
status. In the ideal study, every subject is verified with a reference
standard that makes no errors. In practice, two complications
arise—separately or together:

- **Partial verification (*verification bias*).** When the reference
  standard is invasive, costly, or risky, only a subset of subjects is
  verified, usually more often those with positive test results.
  Computing *sensitivity* (how often diseased subjects test positive)
  and *specificity* (how often healthy subjects test negative) from
  verified subjects alone distorts both estimates ([Begg and Greenes
  1983](#ref-begg1983); [Zhou 1998](#ref-zhou1998)).
- **Imperfect reference standard.** Even among verified subjects, the
  reference standard may itself misclassify some diseased or healthy
  subjects; treating its result as error-free biases the accuracy
  estimates of the tests ([Joseph et al. 1995](#ref-joseph1995)).

[baysesp](https://github.com/giovannitinervia9/baysesp) estimates
sensitivity, specificity, and *predictive values* (disease or health
probabilities given a test result) of binary tests and combined decision
rules across all of these designs, including the ideal setting with
complete verification and a perfect reference standard. It models all
subjects—verified or not—in a Bayesian framework ([Martinez et al.
2006](#ref-martinez2006); [Buzoianu and Kadane 2008](#ref-buzoianu2008))
fitted with Stan ([Carpenter et al. 2017](#ref-carpenter2017)), drawing
samples from the *posterior distributions* that combine priors with the
observed data.

Every study design supported by
[baysesp](https://github.com/giovannitinervia9/baysesp) falls into one
cell of the verification-by-reference table below:

| Verification | Perfect reference ([`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)) | Imperfect reference ([`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)) |
|:---|:---|:---|
| **Complete** ([`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)) | Ideal design: no verification bias and no reference error ([Section 3](#complete-verification)) | Reference misclassification only, all subjects verified ([Section 9](#imperfect-complete), [Section 10](#structured-imperfect)) |
| **Partial: MAR or MNAR** ([`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html) or [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)) | Verification bias corrected under MAR ([Sections 3–7](#fitting)) or MNAR ([Section 8](#mnar)) | Both partial verification and reference misclassification ([Section 9](#imperfect-partial), [Section 10](#structured-imperfect)) |

A model in [baysesp](https://github.com/giovannitinervia9/baysesp) is
specified by three components:

1.  **`model`**: how the tests relate to each other given disease
    status—[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
    (no assumption on test dependence),
    [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
    (log-linear interactions up to a chosen order), or
    [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)
    (shared latent variable across tests);
2.  **`verification`**: how verification depends on the test results and
    possibly on disease
    status—[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
    (*missing at random*, depending only on test results, also used
    under complete verification) or
    [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
    (*missing not at random*, depending also on disease status);
3.  **`reference`**: whether the reference standard can
    misclassify—[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
    (no errors) or
    [`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
    (known or uncertain reference accuracy).

The shortest analysis takes three steps—preparing the data, fitting the
model, and reading accuracy—as previewed below:

``` r

library(baysesp)
d <- baysesp_data(data = study, tests = c("A", "B"), reference = "reference")
fit <- baysesp(data = d)
test_accuracy(fit = fit)
```

After [`library(baysesp)`](https://github.com/giovannitinervia9/baysesp)
loads [baysesp](https://github.com/giovannitinervia9/baysesp),
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
summarizes the study into `d` (the `verified` column is optional: when
omitted, any missing `reference` value marks an unverified subject),
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
fits the default
[`model = saturated(verification = mar(), reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
to produce `fit`, and
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
extracts posterior accuracy summaries from `fit = fit`.

The rest of the vignette walks through each step, its choices, and how
to read the results, following one simulated population through
progressively more demanding designs so each estimate can be compared
with the known truth:

- [Section 2](#data): preparing the data ([response
  profiles](#profiles)) and three checks before fitting;
- [Section 3](#fitting): fitting a model, reading accuracy, and
  [complete verification](#complete-verification);
- [Section 4](#sampler): checking sampler convergence and tuning Stan;
- [Section 5](#priors): inspecting and setting priors;
- [Section 6](#rules): combining tests into decision rules and comparing
  tests;
- [Section 7](#never-verified): response profiles that are never
  verified;
- [Section 8](#mnar): verification that depends on disease status
  (MNAR);
- [Section 9](#imperfect): an imperfect reference standard under
  [complete](#imperfect-complete) and [partial](#imperfect-partial)
  verification;
- [Section 10](#structured): [structured models](#fitting-structured)
  for test dependence, including with an [imperfect
  reference](#structured-imperfect);
- [Section 11](#comparison): comparing models and [choosing among
  them](#choosing).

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
[`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.html).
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

[`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.html)
takes the following arguments:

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
  [`dependence = independence()`](https://giovannitinervia9.github.io/baysesp/reference/independence.html)
  (default) assumes *conditional independence*, while
  [`dependence = latent_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/latent_dependence.html)
  and
  [`dependence = probit_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/probit_dependence.html)
  allow dependence ([Section 10](#structured));
- `reference_sensitivity`, `reference_specificity`: sensitivity and
  specificity of the reference standard (both default to `1`, a
  reference standard without errors; used in [Section 9](#imperfect)).

In `head(study)`, each row is one subject with test results `A` and `B`
(1 positive, 0 negative), `verified` (1 yes, 0 no), `disease` (1
diseased, 0 healthy), and `reference` (the result of the reference
standard, 1 positive, 0 negative). Unverified subjects have `verified`
equal to 0 and `NA` in both `disease` and `reference`. Because
`reference_sensitivity = 1` and `reference_specificity = 1` by default,
`reference` equals `disease` for every verified subject; a real study
observes only `reference`.

### From individual data to profiles

Next,
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
validates the columns of `study` and aggregates its individual rows into
summary counts stored in `d` ([Begg and Greenes 1983](#ref-begg1983);
[Baker 1995](#ref-baker1995)):

``` r

d <- baysesp_data(
  data = study,
  tests = c("A", "B"),
  reference = "reference",
  verified = "verified",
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

The arguments of
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
are:

- `data`: a data frame, by default with one row per subject;
- `tests`: column names for the test results, coded 0/1 or logical (1
  positive); no test column may be named `reference`, which is reserved
  for the reference standard;
- `reference`: column name for the result of the reference standard (1
  positive, 0 negative, `NA` if unverified); a missing value (`NA`)
  always means that the subject was not verified;
- `verified`: column name indicating verification (1 verified, 0 not),
  or `NULL` (the default); when supplied, it cannot contain `NA`,
  verified subjects must have a non-missing `reference`, and the
  `reference` of unverified subjects is ignored;
- `counts`: for aggregated data, the column name with subject counts;
  the default, `counts = NULL`, assumes one row per subject.

Because `verified` defaults to `NULL`, you can omit it whenever `NA` in
`reference` already marks unverified subjects. Calling
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
without `verified` prints a message reporting the number of verified
subjects and returns the same counts:

``` r

baysesp_data(
  data = study,
  tests = c("A", "B"),
  reference = "reference"
)
#> verified subjects (reference not NA): 911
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

Printing `d` shows the header (`2 tests`, `4 profiles`, 3000 subjects,
911 verified), `never-verified profiles: none`, and
`complete verification: no`, followed by the profile table. Each row is
a *response profile*—a combination of test results—with counts of
verified subjects with a `positive` and a `negative` reference result
(here diseased and healthy) and of `unverified` subjects. With `K` tests
there are `2^K` profiles, ordered with all tests negative first and the
first test changing fastest: `(0,0)` (1 positive, 210 negative, 1996
unverified), `(1,0)` (92, 194, 66), `(0,1)` (41, 97, 27), and `(1,1)`
(267, 9, 0). Every argument taking one value per profile, such as
`verification_prob`, follows this order.

The summary loses no information: the likelihood (probability of the
observed data given the parameters) depends on the data only through
these counts.

### Aggregated data

Published studies usually report a table of counts rather than
individual rows. Instead of expanding them back into 3000 rows, enter
one row per combination of test results, verification, and reference
result with a count column, and pass its name to `counts`. Below, we
build `published` from the counts of `study` and pass `counts = "n"` to
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html):

``` r

published <- data.frame(
  A         = c(0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1),
  B         = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
  verified  = c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1),
  reference = c(1, 0, NA, 1, 0, NA, 1, 0, NA, 1, 0),
  n         = c(1, 210, 1996, 92, 194, 66, 41, 97, 27, 267, 9)
)
baysesp_data(
  data = published,
  tests = c("A", "B"),
  reference = "reference",
  verified = "verified",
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
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
summarizes the data, three questions determine the model assumptions
needed next.

1.  *Is verification complete, or are any profiles never verified?* The
    printed `complete verification:` and `never-verified profiles:`
    lines answer this directly. When `complete verification:` is `yes`,
    every subject is verified and there is no verification bias
    ([Section 3](#complete-verification)). When verification is partial
    (`no`) and `never-verified profiles:` is `none` (as in `d`), every
    profile has verified subjects; if any profile has none, the counts
    give no direct information on how many diseased subjects it holds,
    so an explicit assumption is needed ([Section 7](#never-verified)).
2.  *Could verification depend on disease status beyond the test results
    (MAR vs. MNAR)?* This depends on how the study was run rather than
    on the counts alone. If only the test results guided verification,
    [`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
    applies; if symptoms, clinical judgment, or subjects’ willingness
    also mattered within a profile, verification may depend on disease
    status and
    [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
    is needed ([Section 8](#mnar)).
3.  *Can the reference standard misclassify (perfect vs. imperfect)?* If
    the reference standard establishes true disease status without
    error, use
    [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html);
    if it can yield false positives or false negatives, use
    [`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
    ([Section 9](#imperfect)).

In `study`, every profile has verified subjects, verification depends
only on test results (`odds_ratio = 1`), and the reference standard has
no errors—the setting analyzed in Sections [3](#fitting) to [6](#rules),
starting in [Section 3](#fitting).

## 3. Fitting a model

Before fitting a model to `d`, let us see what happens if we ignore
unverified subjects and compute the sensitivity of `A` on
`verified == 1` alone:

``` r

verified <- study[study$verified == 1, ]
naive_se_A <- mean(verified$A[verified$reference == 1])
naive_se_A
#> [1] 0.8952618
```

The naive estimate, 0.895, is well above the true sensitivity 0.85. This
upward bias occurs because diseased subjects missed by both tests are
verified with probability 0.1 instead of 0.8 or 1, leaving verified
diseased subjects disproportionately positive on `A`.

To correct this bias using both verified and unverified counts in `d`
([Begg and Greenes 1983](#ref-begg1983); [Zhou 1993](#ref-zhou1993)), we
fit the Bayesian model with
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
and store the result in `fit`:

``` r

fit <- baysesp(
  data = d,
  model = saturated(verification = mar(), reference = perfect()),
  backend = "rstan",
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 1
)
```

Here are the arguments of
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html):

- `data`: the data object prepared by
  [`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html);
- `model`: the model, setting the priors, the verification mechanism,
  and the reference standard;
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  makes no assumption on how tests depend on each other given disease
  status,
  [`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
  (*missing at random*) ([Rubin 1976](#ref-rubin1976); [Little and Rubin
  2002](#ref-littlerubin2002)) assumes verification depends only on test
  results, and
  [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
  assumes the reference standard has no errors
  ([`model = saturated(verification = mar(), reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  is the default);
- `backend`: the Stan interface used to run the sampler, either
  `"rstan"` (the default, which uses the Stan programs compiled when
  [baysesp](https://github.com/giovannitinervia9/baysesp) is installed)
  or `"cmdstanr"` (which needs [cmdstanr](https://mc-stan.org/cmdstanr/)
  and CmdStan, and compiles the programs at first use);
- `chains`: the number of independent Markov chains (default 4);
- `iter_warmup`: the number of warmup iterations per chain used to tune
  the sampler and discarded (default 1000);
- `iter_sampling`: the number of sampling iterations per chain kept for
  inference (default 1000);
- `seed`: the random seed (default `NULL`, drawing a seed from R’s
  random number generator; 1 here, the only non-default argument in this
  call, so
  [`baysesp(data = d, seed = 1)`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
  gives the same fit) for reproducible results;
- `...`: further arguments passed to the Stan backend, such as `control`
  or `cores` (explained in [Section 4](#sampler) and used in [Section
  9](#imperfect-complete)).

[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
returns the fitted model without printing anything. Printing `fit` shows
the model, the sampler diagnostics, and the estimates:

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
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
uses Markov chain Monte Carlo (MCMC) to draw samples from the posterior
distribution, the `Convergence:` line checks whether the chains
converged, reporting the worst diagnostic across all parameters: largest
R-hat 1.004 (measuring agreement across chains; values below 1.01
indicate good mixing), smallest bulk and tail effective sample sizes
3620 and 1410 (effectively independent draws in the center and tails of
the posterior; values above a few hundred are desirable), and 0
divergent transitions (a nonzero count warns of numerical sampling
trouble). All four checks look healthy; [Section 4](#sampler) shows how
to check a fit with
[`summary()`](https://giovannitinervia9.github.io/baysesp/reference/summary.baysesp_fit.html),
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
shrinks around the true value with more data)—under the assumptions
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
because every profile has verified subjects. That flag reflects
identifiability under the assumed model: when
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
is used instead, the reference accuracy is not identified and
`identified` becomes `FALSE` ([Section 9](#imperfect)). The posterior
means (0.149 prevalence, 0.855 and 0.710 sensitivities, 0.903 and 0.951
specificities) closely recover the simulation truth (0.15, 0.85, 0.70,
0.90, 0.95).

Fourth, the closing line states that the odds ratio of verification is
fixed at 1 under MAR (diseased and healthy subjects with the same test
results have equal odds of verification). Under *missing not at random*
(MNAR) verification, this odds ratio is estimated instead and appears as
an `odds_ratio` row in the table ([Section 8](#mnar)).

To obtain the same summary table as a data frame—for further
computations or to change the credible level—call
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html):

``` r

acc <- test_accuracy(fit = fit, level = 0.95)
acc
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

[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
takes two arguments:

- `fit`: the fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html);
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

![](baysesp_files/figure-html/s3-plot-1.png)

The resulting figure shows each quantity’s estimate and 95% credible
interval side by side, making the higher sensitivity of `A` (0.855
vs. 0.710) and higher specificity of `B` (0.951 vs. 0.903) immediate.

### Complete verification

[baysesp](https://github.com/giovannitinervia9/baysesp) also handles the
ideal design in which every subject is verified
(`verification_prob = 1`) with an error-free reference standard—no
verification bias and no reference misclassification. Below, we simulate
`study_complete` with `n = 2000` subjects and prepare `d_complete`
without passing `verified`:

``` r

set.seed(2026)
study_complete <- simulate_study(
  n = 2000,
  prevalence = 0.15,
  sensitivity = c(A = 0.85, B = 0.70),
  specificity = c(A = 0.90, B = 0.95),
  verification_prob = 1
)
d_complete <- baysesp_data(
  data = study_complete,
  tests = c("A", "B"),
  reference = "reference"
)
#> verified subjects (reference not NA): 2000
d_complete
#> <baysesp_data> 2 tests, 4 profiles, 2000 subjects, 2000 verified
#> never-verified profiles: none
#> complete verification: yes
#> 
#>  A B positive negative unverified
#>  0 0        9     1456          0
#>  1 0       77      154          0
#>  0 1       32       78          0
#>  1 1      188        6          0
```

Because `reference` has no missing values,
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
reports all 2000 subjects as verified, sets
`complete verification: yes`, and shows zeros in the `unverified`
column.

Fitting
[`model = saturated(verification = mar(), reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
to `d_complete` works without any special setting:

``` r

fit_complete <- baysesp(
  data = d_complete,
  model = saturated(verification = mar(), reference = perfect()),
  seed = 1
)
#> Every subject is verified: the verification probabilities are 1.
```

[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
prints the message
`Every subject is verified: the verification probabilities are 1.` Under
complete verification, the verification probabilities v_t = 1 are fixed
rather than estimated as parameters, and the model reduces to estimating
the profile frequencies and disease proportions directly from the
verified counts. Extracting the accuracy table with
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html):

``` r

acc_complete <- test_accuracy(fit = fit_complete)
acc_complete
#>     quantity      mean    median     lower     upper identified
#> 1 prevalence 0.1538289 0.1534762 0.1381267 0.1701887       TRUE
#> 2      Se[A] 0.8631314 0.8640561 0.8238555 0.8995548       TRUE
#> 3      Sp[A] 0.9049019 0.9049778 0.8905047 0.9188282       TRUE
#> 4     PPV[A] 0.6226409 0.6227746 0.5751080 0.6691806       TRUE
#> 5     NPV[A] 0.9732380 0.9734095 0.9648830 0.9807991       TRUE
#> 6      Se[B] 0.7164554 0.7167557 0.6649786 0.7661758       TRUE
#> 7      Sp[B] 0.9498615 0.9499976 0.9393314 0.9594827       TRUE
#> 8     PPV[B] 0.7219949 0.7223943 0.6724485 0.7710096       TRUE
#> 9     NPV[B] 0.9485287 0.9487575 0.9375048 0.9585604       TRUE
```

Every row has `identified = TRUE`, and the posterior means (0.154
prevalence, 0.863 and 0.716 sensitivities, 0.905 and 0.950
specificities) closely recover the simulation truth (0.15, 0.85, 0.70,
0.90, 0.95).

The same applies to the structured models
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)
([Section 10](#structured)): for instance,
[`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
fits the classical conditional-independence model directly to completely
verified data. By contrast,
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
is not allowed under complete verification, because with no unverified
subjects there is no missing-data verification mechanism to model:

``` r

baysesp(
  data = d_complete,
  model = saturated(verification = mnar(), reference = perfect()),
  seed = 1
)
#> Error:
#> ! Every subject is verified, so verification cannot depend on the disease: use `verification = mar()`.
```

Next, [Section 4](#sampler) examines the sampler diagnostics of `fit` in
detail.

## 4. Checking the sampler

Before relying on the estimates from `fit`, we must check that the
sampler converged. Because
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
uses Markov chain Monte Carlo (chains of correlated posterior draws),
poor mixing or numerical trouble can bias results.
[rstan](https://mc-stan.org/rstan/) warns about divergent transitions
(step-size errors), high R-hat, or low effective sample size; no warning
appeared for `fit`.

The first and simplest way to check a fit is
[`summary()`](https://giovannitinervia9.github.io/baysesp/reference/summary.baysesp_fit.html):
one call gathers the model, the verification assumption, the reference
standard, the priors, the never-verified profiles, the sampler
diagnostics, and the accuracy table:

``` r

s <- summary(object = fit, level = 0.95)
s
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

The two arguments of
[`summary()`](https://giovannitinervia9.github.io/baysesp/reference/summary.baysesp_fit.html)
are:

- `object`: the fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html);
- `level`: probability of the credible intervals (default 0.95).

The summary confirms that `fit` is a saturated model (transparent
parametrization) under `MAR` verification with `Reference: perfect` and
no never-verified profiles, using the three default priors of
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
(`Dirichlet(concentration = 1)` for `frequency_prior`,
`Beta(mean = 0.5, precision = 2)` for `verified_prior`, and
`Beta(mean = 0.5, precision = 1)` for `positive_prior`). Under
`Sampling:`, the 4 chains of 1000 draws each converged cleanly: the
largest R-hat is 1.004 (below the 1.01 threshold), the smallest
effective sample sizes are 3620 in the bulk and 1410 in the tails (well
above the usual target of at least 100 per chain), and there are 0
divergent transitions ([Vehtari et al. 2021](#ref-vehtari2021)). Below
the diagnostics, `Accuracy` repeats the 95% credible interval table of
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html),
such as `prevalence` 0.149 (0.135 to 0.165), `Se[A]` 0.855 (0.785 to
0.901), and `Sp[A]` 0.903 (0.891 to 0.914). The returned object is also
a list: `$diagnostics` extracts the sampler diagnostics as a one-row
data frame, `$priors` returns the priors as a data frame, `$reference`
gives the reference-standard description (`"perfect"` here), and `$note`
holds a reminder whenever fixed values are assumed for an imperfect
reference standard (`NULL` otherwise).

For a detailed check across individual parameters,
[`posterior::summarise_draws()`](https://mc-stan.org/posterior/reference/summarise_draws.html)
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
is (1,0), 3 is (0,1), and 4 is (1,1). An index in brackets refers to one
profile:

- `omega[j]`: the frequency of profile `j` in the population;
- `v[j]`: the fraction of subjects with profile `j` that are verified;
- `phi1[j]`: the proportion of diseased among the verified subjects with
  profile `j`;
- `prevalence`: the proportion of diseased subjects in the population;
- `theta_diseased[j]`, `theta_healthy[j]`: the probability that a
  diseased, or a healthy, subject has profile `j`.

The model is written in terms of `omega`, `v`, and `phi1`, the three
quantities the data estimate directly. Everything else is computed from
them. Under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
the proportion of diseased among all subjects with profile `j` equals
`phi1[j]`, so the prevalence is the sum of `omega[j] * phi1[j]` over the
profiles, and `theta_diseased[j]` is `omega[j] * phi1[j] / prevalence`.
The accuracy measures then add up the profiles in which a test is
positive or negative: `Se[A]` is
`theta_diseased[2] + theta_diseased[4]`, the probability that a diseased
subject falls in a profile where `A` is positive, and `Sp[A]` is
`theta_healthy[1] + theta_healthy[3]`. The predictive values follow from
sensitivity, specificity, and prevalence by Bayes’ theorem. A
convergence problem in any of these parameters would carry over to the
measures computed from it, which is why the diagnostics are checked on
all of them.

The exact set of variables in `fit@draws` adapts to the design and
model. When every subject is verified (`complete_verification = TRUE`),
`v[j]` is constant at 1 for every profile and is skipped when computing
the worst R-hat and effective sample sizes. When
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
is used ([Section 9](#imperfect)), `fit@draws` also includes `rho[j]`
(in
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
the proportion of positive reference results among verified subjects in
profile `j`), `reference_sensitivity` and `reference_specificity`
(whenever priors are placed on the reference accuracy), and—when the
reference accuracy varies across profiles—`reference_positive[d, j]`
together with either `reference_intercepts` and `reference_dependence`
(for
[`reference = imperfect(dependence = "test")`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html))
or `reference_location` and `reference_heterogeneity` (for
[`reference = imperfect(dependence = "profile")`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)).

Across all 21 parameters of `fit`, `rhat` (agreement across chains,
ideally below 1.01) is at most 1.004, while `ess_bulk` and `ess_tail`
(effective independent draws in the center and in the tails of the
posterior, ideally above a few hundred) are at least 3620 and 1410,
matching the values reported by
[`summary()`](https://giovannitinervia9.github.io/baysesp/reference/summary.baysesp_fit.html).

If divergent transitions occur, pass a higher target acceptance rate to
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
for a smaller step size, for example
`control = list(adapt_delta = 0.99)` with `backend = "rstan"` (or
`adapt_delta = 0.99` with `backend = "cmdstanr"`). By default,
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
sets `adapt_delta = 0.95` for
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
raises it to `0.99` for any model with
[`reference = imperfect(dependence = "test")`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
or
[`reference = imperfect(dependence = "profile")`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html),
and uses the Stan default `0.8` in all other cases. If effective sample
sizes are small, increase `iter_sampling`. `cores = 4` runs the four
chains in parallel, and `fit@stan_fit` holds the Stan object for other
diagnostics. Having checked the sampler, [Section 5](#priors) turns to
the priors.

## 5. Priors

Every parameter in a Bayesian model needs a *prior*—a probability
distribution expressing knowledge before seeing the data. In
[baysesp](https://github.com/giovannitinervia9/baysesp), priors for
single probabilities use the Beta distribution on `(0, 1)`:
[`prior_beta(mean, precision)`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html)
centers the distribution at `mean` (larger `precision` gives narrower
spread, while `mean = 0.5` and `precision = 2` give the uniform
distribution), and
[`elicit_beta(mean, upper, lower, prob = 0.95)`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
builds a
[`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html)
from two statements—the most plausible value `mean` and either an upper
bound `upper` (`P(X <= upper) = prob`, such as
[`elicit_beta(mean = 0.005, upper = 0.015)`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
for a small prevalence) or a lower bound `lower`
(`P(X >= lower) = prob`, such as
[`elicit_beta(mean = 0.90, lower = 0.82)`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
for the sensitivity of an imperfect reference standard). Give exactly
one of `upper` and `lower`. For real-valued parameters,
[`prior_normal(mean, sd)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html)
and
[`prior_student(df, location, scale)`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.html)
act on the logit (`log(p / (1 - p))`) when passed for a probability,
while
[`prior_dirichlet(concentration)`](https://giovannitinervia9.github.io/baysesp/reference/prior_dirichlet.html)
sets a Dirichlet prior for probabilities summing to 1.

Because a prior on the logit scale can behave unexpectedly as a
probability, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
shows both the real-line prior and the distribution it induces on
`(0, 1)`. Below, we plot
[`prior_normal(mean = 0, sd = 1.5)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html):

``` r

plot(prior_normal(mean = 0, sd = 1.5))
```

![](baysesp_files/figure-html/s5-plot-prior-1.png)

Compare the induced probability curve with the Normal density to check
that `mean = 0` and `sd = 1.5` spread mass across `(0, 1)` rather than
piling up near 0 and 1.

To see what the priors of a model act on, recall the parameters of
[Section 4](#sampler).
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
describes the study profile by profile in three steps: how frequent each
profile is in the population (`omega`), what fraction of the subjects
with that profile is verified (`v`), and how many of the verified
subjects with that profile are diseased (`phi1`). Each step has its own
prior, and these are the arguments of
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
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

Each argument of
[`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
sets one piece of the model:

- `frequency_prior`: the prior on the frequencies of the profiles,
  `omega`. They sum to 1, so the prior is a Dirichlet distribution. With
  `concentration = 1` every combination of frequencies is equally
  plausible; a larger concentration pulls the frequencies toward being
  equal. The concentration works like a number of extra subjects added
  to each profile, so with thousands of subjects it has almost no
  effect.
- `verified_prior`: the prior on the fraction verified in each profile,
  `v`. Under
  [`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
  the accuracy measures do not depend on `v` at all, so this prior does
  not change them; it matters only with
  [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
  ([Section 8](#mnar)). When every subject is verified
  (`complete_verification = TRUE`), `v` is fixed at 1 and
  `verified_prior` is not used.
- `positive_prior`: the prior on the proportion of diseased among the
  verified subjects of each profile, `phi1`. With
  [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
  `phi1` is also the proportion of positive reference results among
  verified subjects; with
  [`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
  ([Section 9](#imperfect)), `positive_prior` remains the prior on
  `phi1`, while the proportion of positive reference results `rho` is
  linked to `phi1` through the reference sensitivity and specificity.
  Keeping the prior on `phi1` rather than on `rho` avoids distorting
  estimates in extreme profiles whose true `phi1` lies close to 0 or 1
  (where `rho` sits near the boundaries set by the reference accuracy).
  [`prior_beta(mean, precision)`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html)
  works like adding `mean * precision` diseased and
  `(1 - mean) * precision` healthy subjects to the verified subjects of
  every profile: the default, the Jeffreys prior
  [`prior_beta(mean = 0.5, precision = 1)`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html),
  adds half of each. This is the prior that can move the accuracy, as
  shown below.
- `unverified_prevalence_prior`: the prior on the proportion of diseased
  in profiles that are never verified. It is `NULL` by default and
  needed only when such profiles exist ([Section 7](#never-verified)).
- `verification` and `reference`: the verification assumption
  ([`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
  by default, [Section 8](#mnar)) and the reference standard
  ([`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
  by default, [Section 9](#imperfect)).

A first check of how much the data update the priors is
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html).
It fits the same model again without the data, so that the draws come
from the prior alone, and puts the prior and posterior intervals of each
accuracy measure side by side:

``` r

pp <- prior_posterior(fit = fit, rules = NULL, level = 0.95, seed = 1)
```

[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html)
accepts these arguments:

- `fit`: the fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html);
- `rules`: the tests or rules to compare ([Section 6](#rules)); `NULL`,
  the default, means the individual tests;
- `level`: the probability of the intervals (0.95 by default);
- `seed`: passed, together with any other argument after `level`, to the
  fit without the data.

[`plot(pp)`](https://giovannitinervia9.github.io/baysesp/reference/plot.prior_posterior.html)
draws the two sets of intervals:

``` r

plot(pp)
```

![](baysesp_files/figure-html/s5-plot-pp-1.png)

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
the prevalence, and of the sensitivity of `A`:

``` r

prior_effect <- function(f) {
  acc <- test_accuracy(fit = f, level = 0.95)
  c(phi1_00 = mean(posterior::extract_variable(f@draws, "phi1[1]")),
    prevalence = acc$mean[acc$quantity == "prevalence"],
    Se_A = acc$mean[acc$quantity == "Se[A]"])
}
prior_tab <- rbind(
  "precision = 1 (default)" = prior_effect(fit),
  "precision = 2 (uniform)" = prior_effect(fit_uniform),
  "precision = 20" = prior_effect(fit_strong)
)
round(prior_tab, 3)
#>                         phi1_00 prevalence  Se_A
#> precision = 1 (default)   0.007      0.149 0.855
#> precision = 2 (uniform)   0.009      0.150 0.845
#> precision = 20            0.048      0.178 0.705
```

The observed proportion in profile (0,0) is 1 out of 211, about 0.005.
With the default `precision = 1` (half a diseased and half a healthy
subject added) the estimate of `phi1[1]` stays close to it (0.007, with
prevalence 0.149 and `Se[A]` 0.855), and with the uniform
`precision = 2` it is slightly higher (0.009, lowering `Se[A]` to
0.845). In simulations with few verified negatives the uniform prior
underestimated the sensitivities by about twice as much as the default;
with the default,
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
raises the target acceptance rate `adapt_delta` of the sampler to 0.95
for
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
because the posterior of `phi1` in such profiles has a long tail. With
`precision = 20`, ten diseased and ten healthy subjects are added to a
profile that has only one diseased: `phi1[1]` rises to 0.048, the
prevalence goes up to 0.178, and the sensitivity of `A` falls to 0.705,
well below its true value of 0.85, because the extra diseased subjects
all fall in the profile where `A` is negative. A prior on `phi1` should
therefore be weak, as the default is, unless there is real knowledge
about the proportion of diseased in each profile; with more verified
subjects in profile (0,0) the differences between the three fits would
shrink.

By contrast, priors on *not identified* quantities—whose posteriors stay
governed by the prior regardless of sample size ([Gustafson
2015](#ref-gustafson2015))—decide the results: prevalence in
never-verified profiles ([Section 7](#never-verified)), the dependence
of verification on disease status ([Section 8](#mnar)), and the accuracy
of an imperfect reference standard ([Section 9](#imperfect)). Before
those cases, [Section 6](#rules) shows how to combine and compare tests.

## 6. Combining and comparing tests

With the priors on `fit` checked in [Section 5](#priors), we now use
`fit` to combine tests into decision rules and compare them. Both
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html)
and
[`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.html)
work for any fitted model
([`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
or
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)),
and mark quantities `identified = FALSE` whenever not-identified
parameters enter the model—such as with
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
or
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
(or, for quantities that depend on them, never-verified profiles).

### Combining tests with rules

A *rule* maps each subject’s test results to one positive or negative
call:
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.html)
requires at least one positive test,
[`all_positive()`](https://giovannitinervia9.github.io/baysesp/reference/all_positive.html)
requires all tests positive,
[`min_positive(k)`](https://giovannitinervia9.github.io/baysesp/reference/min_positive.html)
requires at least `k`, and
[`single_test(test)`](https://giovannitinervia9.github.io/baysesp/reference/single_test.html)
matches `test` alone. Custom rules use
[`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.html)
([Section 10](#fitting-structured)).

Because tests on the same subjects can depend on one another, a rule’s
accuracy depends on the full joint profile distribution, which
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
estimates directly. Below, we call
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html)
on `fit = fit` with
[`rules = list(any_positive(), all_positive())`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.html)
and `level = 0.95`:

``` r

ra <- rule_accuracy(
  fit = fit,
  rules = list(any_positive(), all_positive()),
  level = 0.95
)
ra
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

The arguments passed to
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html)
are:

- `fit`: the fitted model;
- `rules`: a rule, a test name, or a list of them;
- `level`: credible interval probability (default 0.95).

Each rule has four rows (`Se`, `Sp`, `PPV`, `NPV`), all with
`identified` equal to `TRUE`.
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.html)
lifts sensitivity to 0.965 while lowering specificity (0.857) and `PPV`
(0.541);
[`all_positive()`](https://giovannitinervia9.github.io/baysesp/reference/all_positive.html)
raises specificity to 0.996 and `PPV` to 0.966 at the cost of
sensitivity (0.599).

### Comparing two tests

To compare two tests or rules directly on the same subjects,
[`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.html)
summarizes differences and ratios across the joint posterior draws. Here
we compare `first = "A"` against `second = "B"` on `fit = fit` at
`level = 0.95`:

``` r

ct <- compare_tests(fit = fit, first = "A", second = "B", level = 0.95)
ct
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

[`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.html)
takes four arguments:

- `fit`: the fitted model;
- `first`: the first test (by name) or rule;
- `second`: the second test (by name) or rule;
- `level`: credible interval probability (default 0.95).

Each row is computed draw by draw: for every posterior draw the
difference or the ratio between the two tests is taken, and the columns
summarize these values as in
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html).
The first three rows are differences, `first` minus `second`: in
sensitivity, in specificity, and in the Youden index,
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
  subjects than `B`, with a 95% interval from 0.086 to 0.203. The
  posterior probability is 1.000: in every draw `A` is the more
  sensitive test. This agrees with the sensitivities of [Section
  3](#fitting), 0.855 for `A` and 0.710 for `B`.
- `Sp[A] - Sp[B]`: the difference is negative, -0.048 on average, with
  an interval from -0.062 to -0.033 that does not include 0. The
  posterior probability is 0.000: in no draw is `A` more specific, so
  `B` is the more specific test with posterior probability 1.000. Again
  this agrees with [Section 3](#fitting), where the specificities are
  0.903 for `A` and 0.951 for `B`.
- `Youden[A] - Youden[B]`: the Youden index weighs a missed diseased
  subject and a false alarm equally. The difference is 0.097 (interval
  0.033 to 0.161) with posterior probability 0.9988, so under this
  weighting the sensitivity that `A` gains outweighs the specificity it
  loses.
- `TPR[A] / TPR[B]`: `A` declares positive about 1.20 times as many
  diseased subjects as `B`.
- `FPR[A] / FPR[B]`: `A` declares positive about 1.98 times as many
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
was estimated in each and all accuracy measures were *identified* under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html).
Often, however, some profiles are never verified by design—for instance,
when only subjects positive to at least one test receive the reference
standard. We simulate `n = 5000` subjects from the same population
(`prevalence = 0.15`, `odds_ratio = 1`) with
`verification_prob = c(0, 0.9, 0.9, 1)` so `(0,0)` has verification
probability 0, and build `d_never` with
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html):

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
  reference = "reference",
  verified = "verified",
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
[`baysesp(data = d_never)`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
with default settings stops and says so:

``` r

baysesp(data = d_never)
#> Error:
#> ! No subject is verified in the profiles (0,0). The proportion of diseased in these profiles cannot be estimated from the data: give it a prior with `saturated(unverified_prevalence_prior = )`, for example with elicit_beta().
```

The error reports zero verified subjects in `(0,0)` and asks for a prior
via
[`model = saturated(unverified_prevalence_prior = )`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
such as
[`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html).

### A prior for the unverified profile

The missing information goes into the argument of
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
that [Section 5](#priors) left aside, `unverified_prevalence_prior`: the
prior on the proportion of diseased among the subjects of a
never-verified profile. Here it is the proportion of diseased among the
subjects negative to both tests, that is, the share of diseased subjects
that both tests miss. In the draws and in the plots of the package this
proportion is called `q`, with `q[1]`, `q[2]`, … when several profiles
are never verified, and we use the same name below.

No verified subject carries information on `q`, so its posterior equals
its prior whatever the sample size: `q` is *not identified* ([Gustafson
2015](#ref-gustafson2015)), and the prior given to
`unverified_prevalence_prior` is the assumption on which the results
rest. For this reason the argument has no default, and
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
stops, as above, when a profile is never verified and no prior is given.
It takes one prior, used for every never-verified profile, or a list
with one prior per never-verified profile, in the order of the profiles.
The prior should come from outside the study: from studies that verified
every subject, from a follow-up of the unverified subjects, or from
expert judgment.

When the knowledge is a judgment such as “the proportion is about 1%,
and almost certainly below 3%”,
[`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
turns it into a Beta prior. We build this prior, print it, and plot its
density:

``` r

q_prior <- elicit_beta(mean = 0.01, upper = 0.03, prob = 0.95)
q_prior
#> <prior_beta> Beta(mean = 0.01, precision = 98.19)
#>   acts on a probability
plot(q_prior)
```

![](baysesp_files/figure-html/s7-prior-1.png)

The arguments of
[`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
are:

- `mean`: the most plausible value of the proportion;
- `upper`: a value that the proportion is unlikely to exceed;
- `lower`: a value that the proportion is unlikely to fall below, given
  instead of `upper` (used in [Section 9](#imperfect-complete));
- `prob`: the probability that the proportion is below `upper` or above
  `lower` (default 0.95).

The printed prior is `Beta(mean = 0.01, precision = 98.19)`, and the
plot shows a density concentrated near 0.01 with little mass above 0.03.

We can now fit the model, passing the prior as
`unverified_prevalence_prior = q_prior`. The other arguments of
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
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
    verification = mar(),
    reference = perfect()
  ),
  seed = 1
)
```

and look at the accuracy with
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html):

``` r

acc_never <- test_accuracy(fit = fit_never)
acc_never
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

Now `identified` is `FALSE` for `prevalence` (0.150), `Se[A]` (0.859),
`Se[B]` (0.718), both specificities, and both negative predictive
values: they depend on `q`, so more data would not shrink their
intervals to a point. Only `PPV[A]` (0.579) and `PPV[B]` (0.688) have
`identified` equal to `TRUE`, since test-positive subjects never fall in
`(0,0)`—this holds under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
where the reference standard is assumed to have no errors.

### Results that do not depend on the prior

Some quantities do not depend on `q` at all. Diseased subjects in
`(0,0)` are missed by both tests, lowering both sensitivities by the
same factor, which cancels in their *ratio*; the same holds for the
ratio of false positive rates (1 minus specificity) ([Schatzkin et al.
1987](#ref-schatzkin1987); [Pepe and Alonzo 2001](#ref-pepe2001);
[Alonzo 2005](#ref-alonzo2005rtpr)). Under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
these ratios are *identified* from the data alone. Below,
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html)
computes them for `"A"`, `"B"`, and
[`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.html)
on `fit = fit_never`:

``` r

ratios_never <- accuracy_ratios(
  fit = fit_never,
  rules = list("A", "B", any_positive()),
  odds_ratio = NULL,
  level = 0.95
)
ratios_never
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

In
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html),
the arguments are:

- `fit`: a model fitted with
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  and
  [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html);
- `rules`: the tests (by name) or rules to compare, in pairs (defaulting
  to the individual tests);
- `odds_ratio`: the odds ratio of verification between diseased and
  healthy subjects ([Section 8](#mnar)); `NULL` (the default) takes 1
  from a model with
  [`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html);
- `reference_sensitivity`, `reference_specificity`: fixed sensitivity
  and specificity of an imperfect reference standard, both `NULL` by
  default for a perfect reference (used in [Section
  9](#imperfect-screen));
- `level`: the probability of the credible intervals (default 0.95).

`TPR[A] / TPR[B]` has mean 1.198 (1.134 to 1.265): `A` detects about 20%
more diseased subjects than `B` (posterior probability 100%). Likewise,
`FPR[A] / FPR[B]` (1.926, posterior probability 100%) shows `B` is more
specific. Regardless of the prior on `q`, under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
the data identify which test is more sensitive and which is more
specific.

Absolute accuracy is only bounded without a prior on `q`. Letting `q`
vary from 0 to 1 yields bounds that hold under any prior via
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html):

``` r

bounds_never <- accuracy_bounds(
  fit = fit_never,
  rules = c("A", "B"),
  odds_ratio = NULL,
  level = 0.95
)
bounds_never
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1422155   0.8647101 0.1328991 0.8740796
#> 2      Se[A]   0.1483395   0.9018964 0.1376593 0.9222941
#> 3      Sp[A]   0.3106466   0.8914272 0.2764652 0.9005359
#> 4      Se[B]   0.1239174   0.7532095 0.1142345 0.7858433
#> 5      Sp[B]   0.6415044   0.9434329 0.6041909 0.9500716
```

The arguments match
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html),
with `rules` defaulting to individual tests. Here `lower_bound` and
`upper_bound` give the bounds (0.142 to 0.865 for `prevalence`; 0.148 to
0.902 for `Se[A]`), while `lower` and `upper` widen them into a `level`
(0.95) credible region. The upper bounds on sensitivity and
specificity—and the lower bound on prevalence—treat all unverified
`(0,0)` subjects as healthy; the opposite bounds treat all of them as
diseased. Bounds this wide show why an assumption on `q` is needed.

Both
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html)
and
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html)
also handle an imperfect reference standard through their
`reference_sensitivity` and `reference_specificity` arguments, as shown
in [Section 9](#imperfect).

### Changing the prior

Because `q` stays outside the likelihood, draws of the other parameters
remain valid under any prior on `q`.
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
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

[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
accepts the following arguments:

- `fit`: the fitted model;
- `odds_ratios`: values of the odds ratio of verification ([Section
  8](#mnar)); `NULL` (the default) keeps that of the model;
- `unverified_priors`: a list of alternative priors on `q` (`NULL` by
  default, keeping the model’s prior); each element is a prior, or a
  list with one prior per never-verified profile;
- `reference`: alternative reference standards to evaluate without
  refitting, `NULL` by default (used in [Section 9](#imperfect-screen));
- `rules`: the tests or rules; `NULL` (the default) means the individual
  tests;
- `level`: the probability of the credible intervals (default 0.95);
- `...`: for structured models, additional arguments passed to
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
  when refitting (noted in [Section 10](#structured)).

From `Beta(mean = 0.005, precision = 197.8)` to
`Beta(mean = 0.03, precision = 44.65)`, placing more diseased subjects
in `(0,0)` raises `prevalence` (0.146 to 0.164) and lowers `Se[A]`
(0.880 to 0.791) and `Se[B]` (0.735 to 0.660).

To see this graphically, we call
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html)
on `fit = fit_never` (`rules = NULL`, `level = 0.95`, `seed = 1`):

``` r

pp_never <- prior_posterior(fit = fit_never, rules = NULL, level = 0.95, seed = 1)
```

[`plot(pp_never)`](https://giovannitinervia9.github.io/baysesp/reference/plot.prior_posterior.html)
places prior and posterior densities side by side:

``` r

plot(pp_never)
```

![](baysesp_files/figure-html/s7-pp-plot-1.png)

The prior and posterior of `q[1]` overlap completely—confirming `q` is
*not identified*—while the other quantities are learned from the data up
to the uncertainty in `q`. Next, [Section 8](#mnar) examines
verification that occurs in every profile but depends on disease status.

## 8. Verification that depends on the disease

### Bias under MAR

So far, verification has been assumed to be missing at random,
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html):
among subjects with the same test results, diseased and healthy subjects
have the same probability of being verified. This assumption fails when
verification depends on the disease itself, beyond the test results.
Clinicians do not know who is diseased, but they see symptoms, and
diseased subjects, who tend to have more symptoms, may be sent to the
reference standard more often. Unlike the problem of [Section
7](#never-verified), this can happen even when every profile has
verified subjects.

[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
(*missing not at random*) describes this with an odds ratio ([Kosinski
and Barnhart 2003b](#ref-kosinski2003biometrics); [Buzoianu and Kadane
2008](#ref-buzoianu2008)): among subjects with the same test results,
the odds of being verified are `odds_ratio` times higher for a diseased
subject than for a healthy one. Under
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html),
the verification probability always depends on the *true* disease status
D, never on the result R of an imperfect reference standard—the
reference test is performed only after a subject has been selected for
verification, so its classification errors cannot affect who is
verified. Also note that
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
is not allowed when every subject is verified
(`complete_verification = TRUE`), because there are no unverified
subjects and therefore no verification selection to model. When
`odds_ratio` is greater than 1, the unverified subjects are less often
diseased than the verified subjects with the same results, and an
analysis that assumes
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
overestimates the number of diseased among them.

To see this bias, we simulate `n = 5000` subjects from the same
population (`prevalence = 0.15`,
`verification_prob = c(0.2, 0.7, 0.7, 0.9)`) with `odds_ratio = 2` and
build `d_mnar` via
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html):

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
  reference = "reference",
  verified = "verified",
  counts = NULL
)
```

Next, we fit the saturated model to `d_mnar` while mistakenly keeping
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html):

``` r

fit_mar <- baysesp(
  data = d_mnar,
  model = saturated(verification = mar(), reference = perfect()),
  seed = 1
)
```

We call
[`test_accuracy(fit = fit_mar)`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
to inspect the posterior estimates under MAR:

``` r

acc_mar <- test_accuracy(fit = fit_mar)
acc_mar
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
`Se[A]` 0.833 (0.85), and `Se[B]` 0.677 (0.70). Treating unverified
subjects—mostly double-negative—as equally diseased as verified ones
with the same results imputes too many missed cases. True values still
sit inside the 95% intervals (0.148 to 0.172, 0.789 to 0.871, 0.633 to
0.718), yet bias grows with `odds_ratio` and never shrinks with more
data. `identified` is `TRUE` only because
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
fixes `odds_ratio` at 1 (and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
assumes no reference errors).

### The odds ratio is not identified

Can the data tell whether verification is missing at random? They
cannot. Because the disease status of unverified subjects is never
observed, the observed data follow the same distribution for every
`odds_ratio`. In
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
`odds_ratio` is *not identified*: its posterior equals its prior
regardless of sample size ([Buzoianu and Kadane
2008](#ref-buzoianu2008); [Gustafson 2015](#ref-gustafson2015)). Whether
MAR is plausible depends on how the study was run; when it is not, an
honest analysis shows how results vary with `odds_ratio` ([Kosinski and
Barnhart 2003a](#ref-kosinski2003statmed)).

### Varying the odds ratio

Without refitting,
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
recomputes results from `fit = fit_mar` over `odds_ratios`—a numeric
vector of positive odds ratios (1 is MAR; default `NULL` keeps the
model’s assumption)—here `odds_ratios = c(1, 1.5, 2, 3)`,
`unverified_priors = NULL` (all profiles verified), `rules = NULL`
(individual tests), and `level = 0.95`, printing `prevalence`, `Se[A]`,
and `Se[B]`:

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
0.145, while `Se[A]` rises from 0.833 to 0.875 and `Se[B]` from 0.677 to
0.725, passing near the true values around 1.5 and 2.0. We plot `Se[A]`
and `Se[B]` from `grid` with [ggplot2](https://ggplot2.tidyverse.org):

``` r

library(ggplot2)
se <- grid[grid$quantity %in% c("Se[A]", "Se[B]"), ]
ggplot(se, aes(x = odds_ratio, y = mean, ymin = lower, ymax = upper,
               color = quantity)) +
  geom_pointrange(position = position_dodge(width = 0.1)) +
  geom_line() +
  labs(x = "odds ratio of verification", y = "sensitivity", color = NULL) +
  theme_bw()
```

![](baysesp_files/figure-html/s8-sensitivity-plot-1.png)

Both sensitivities climb with `odds_ratio`, and their separated
intervals show `A` stays more sensitive than `B` across the range. If a
conclusion reversed within plausible odds ratios, the value where it
flips—the *tipping point*—is what to report.

### A prior on the odds ratio

Instead of a grid, you can place a prior on `odds_ratio` with
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html).
We fit `fit_mnar` to `d_mnar`, centering `log(odds_ratio)` at
`log(1.5)`:

``` r

fit_mnar <- baysesp(
  data = d_mnar,
  model = saturated(
    verification = mnar(
      odds_ratio_prior = prior_normal(mean = log(1.5), sd = 0.35),
      intercepts_prior = prior_normal(mean = 0, sd = 2.5),
      by_profile = FALSE
    ),
    reference = perfect()
  ),
  seed = 1
)
```

In
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html),
the arguments are:

- `odds_ratio_prior`: real-line prior on `log(odds_ratio)` (default
  [`prior_normal(mean = 0, sd = 1)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html));
  [`prior_normal(mean = log(1.5), sd = 0.35)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html)
  puts the odds ratio near 1.5, between 0.76 and 2.98 with 95%
  probability;
- `intercepts_prior`: prior on healthy verification probabilities, used
  only by [Section 10](#structured) models
  ([`prior_normal(mean = 0, sd = 2.5)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html),
  the default);
- `by_profile`: if `TRUE`, each profile has its own odds ratio with the
  same prior; `FALSE`, the default, shares one across profiles.

We call
[`test_accuracy(fit = fit_mnar)`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
to inspect the posterior estimates and intervals:

``` r

acc_mnar <- test_accuracy(fit = fit_mnar)
acc_mnar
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
`prevalence`, 0.852 for `Se[A]`, 0.697 for `Se[B]`), and intervals widen
(0.140 to 0.171, 0.797 to 0.893, 0.640 to 0.745) to include uncertainty
on `odds_ratio`. Every row now shows `identified` as `FALSE`: since
`odds_ratio` is *not identified* in
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
more data cannot shrink these intervals to a point. Under
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html),
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html)
accepts either a single fixed value of `odds_ratio` or an interval
`odds_ratio = c(lower, upper)` (taking the bounds across the whole
range), whereas
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html)
requires a single fixed `odds_ratio`. Next, [Section 9](#imperfect)
drops the assumption that the reference standard is free of errors.

## 9. An imperfect reference standard

### Why it matters

So far the reference standard was assumed to have no errors: a verified
subject with a positive reference result was diseased, and one with a
negative result was healthy. In many diagnostic studies, however, the
reference standard can misclassify some subjects, and treating it as
perfect biases the estimated accuracy of the tests and the prevalence
([Joseph et al. 1995](#ref-joseph1995)).

The distortion can be large even when the reference standard is very
accurate, especially at low disease prevalence. Suppose prevalence is 5%
and the reference standard has sensitivity 0.90 and specificity 0.95.
Among 10,000 subjects, roughly 500 are diseased (of whom 450 test
positive on the reference standard) and 9,500 are healthy (of whom 475
test positive by mistake). More than half of the 925 reference-positive
subjects are actually healthy, so even a perfect index test would appear
to have a sensitivity of only 450 / 925 \approx 0.49.

In general, the verified subjects of a response profile show only the
proportion of *positive reference results*, which mixes diseased
subjects detected by the reference standard with healthy subjects it
wrongly calls positive. To separate the two, the sensitivity and
specificity of the reference standard are needed. In
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
the data alone cannot estimate them—they are *not identified*
([Gustafson 2015](#ref-gustafson2015))—so they must enter either as
known values or as explicit priors.

### Complete verification with an imperfect reference

An imperfect reference standard causes bias even when every subject is
verified (`verification_prob = 1`). We illustrate this in a
low-prevalence population (`prevalence = 0.05`) with two accurate tests
(`A` and `B`) evaluated against a reference standard of sensitivity 0.90
and specificity 0.95:

``` r

set.seed(2027)
study_ref_full <- simulate_study(
  n = 3000,
  prevalence = 0.05,
  sensitivity = c(A = 0.90, B = 0.80),
  specificity = c(A = 0.95, B = 0.95),
  verification_prob = 1,
  reference_sensitivity = 0.90,
  reference_specificity = 0.95
)
d_ref_full <- baysesp_data(
  data = study_ref_full,
  tests = c("A", "B"),
  reference = "reference"
)
```

In
[`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.html),
`reference_sensitivity` and `reference_specificity` each take a number
in `[0, 1]` for all profiles—or a vector with one value per profile in
binary order—summing to more than 1 in every profile (both default to
`1`, an error-free reference standard). Because every subject is
verified,
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
fixes the verification probabilities to 1 (as in [Section
3](#complete-verification)). We compare
[`model = saturated(reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
(the default) with
[`model = saturated(reference = imperfect(...))`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
where
[`elicit_beta(mean = , lower = )`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
turns a plausible value and a lower bound `lower` (with
`0 < lower < mean`, given instead of `upper` and exceeded with default
probability `prob = 0.95`) into a Beta prior—the lower-tail counterpart
of
[`elicit_beta(mean = , upper = )`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
from [Section 7](#never-verified). Because the low-prevalence posterior
sits close to the boundary of the compatible region, we also pass
`control = list(adapt_delta = 0.99)` ([Section 4](#sampler)) to avoid
divergent transitions:

``` r

fit_ref_full_naive <- baysesp(data = d_ref_full, seed = 1)
fit_ref_full_prior <- baysesp(
  data = d_ref_full,
  model = saturated(reference = imperfect(
    sensitivity_prior = elicit_beta(mean = 0.90, lower = 0.82),
    specificity_prior = elicit_beta(mean = 0.95, lower = 0.90)
  )),
  control = list(adapt_delta = 0.99),
  seed = 1
)
```

[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
has the following arguments:

- `sensitivity_prior`, `specificity_prior`: priors on the sensitivity
  and specificity of the reference standard, each a prior on a
  probability such as
  [`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html)
  or
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html)
  (both `NULL` by default; required with no default prior when reference
  accuracy is uncertain);
- `sensitivity`, `specificity`: fixed known sensitivity and specificity
  of the reference standard (both `NULL` by default; used in [Partial
  verification](#imperfect-partial));
- `dependence`: how reference errors depend on the tests given disease
  status, `"none"` (default), `"test"`, or `"profile"` (the last two are
  used at the end of this section);
- `dependence_prior`, `heterogeneity_prior`: real-line priors required
  for `dependence = "test"` and `dependence = "profile"`, respectively
  (both `NULL` by default; used at the end of this section).

Next, we extract the accuracy tables for both fits:

``` r

acc_ref_full_naive <- test_accuracy(fit = fit_ref_full_naive)
acc_ref_full_prior <- test_accuracy(fit = fit_ref_full_prior)
acc_ref_full_naive
#>     quantity       mean     median      lower     upper identified
#> 1 prevalence 0.09096169 0.09084554 0.08083823 0.1016886       TRUE
#> 2      Se[A] 0.41724438 0.41705952 0.35898788 0.4764459       TRUE
#> 3      Sp[A] 0.94766366 0.94771475 0.93913624 0.9557375       TRUE
#> 4     PPV[A] 0.44372921 0.44386903 0.38084594 0.5047833       TRUE
#> 5     NPV[A] 0.94203501 0.94210411 0.93301519 0.9506763       TRUE
#> 6      Se[B] 0.38061986 0.37983918 0.32453493 0.4389410       TRUE
#> 7      Sp[B] 0.93738353 0.93747268 0.92749562 0.9462887       TRUE
#> 8     PPV[B] 0.37825955 0.37840344 0.32190994 0.4391104       TRUE
#> 9     NPV[B] 0.93797820 0.93810610 0.92867613 0.9468035       TRUE
acc_ref_full_prior
#>         quantity      mean     median      lower      upper identified
#> 1     prevalence 0.0570387 0.05393267 0.03762015 0.08789626      FALSE
#> 2          Se[A] 0.7316815 0.74603130 0.46663678 0.94852939      FALSE
#> 3          Sp[A] 0.9516917 0.95182842 0.94252282 0.96014527      FALSE
#> 4         PPV[A] 0.4674136 0.46659923 0.38844295 0.54653321      FALSE
#> 5         NPV[A] 0.9813542 0.98513727 0.95001609 0.99755126      FALSE
#> 6          Se[B] 0.6525220 0.66510953 0.42057239 0.85157979      FALSE
#> 7          Sp[B] 0.9408358 0.94099932 0.93092634 0.94989428      FALSE
#> 8         PPV[B] 0.3902640 0.38982309 0.31975685 0.46415770      FALSE
#> 9         NPV[B] 0.9765289 0.98042684 0.94481373 0.99309285      FALSE
#> 10 Se[reference] 0.8986118 0.89950035 0.83004361 0.96273867      FALSE
#> 11 Sp[reference] 0.9579114 0.95535991 0.94001233 0.98517985      FALSE
```

Treating the reference standard as perfect estimates a prevalence of
0.091 (true 0.05) and sensitivities of 0.417 for `A` (true 0.90) and
0.381 for `B` (true 0.80): the false positives of the reference standard
inflate the apparent prevalence and pull both sensitivities sharply
downward. Accounting for the imperfect reference standard with priors
moves prevalence to 0.057 (0.038 to 0.088) and the sensitivities to
0.732 (0.467 to 0.949) and 0.653 (0.421 to 0.852), with wider credible
intervals that cover the true values and reflect uncertainty in the
reference accuracy; the last two rows (`Se[reference]` and
`Sp[reference]`) report the marginal posterior accuracy of the reference
standard itself.

Even with complete verification, the data cannot pinpoint the reference
standard’s accuracy, but they do bound it from below.
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html)
computes these limits from `fit_ref_full_naive`:

``` r

rb_ref_full <- reference_bounds(fit = fit_ref_full_naive)
rb_ref_full
#>            quantity      mean    median     lower     upper identified
#> 1 min Se[reference] 0.8539364 0.8559642 0.7797578 0.9173129       TRUE
#> 2 min Sp[reference] 0.9456654 0.9457660 0.9365937 0.9542367       TRUE
```

The data exclude reference sensitivities below about 0.854 and
specificities below about 0.946; every pair above both limits explains
the observed counts equally well.

### Partial verification: known and uncertain accuracy

Now we combine partial verification with an imperfect reference standard
([Lu et al. 2010](#ref-lu2010)), returning to the population of [Section
2](#data) (`prevalence = 0.15`, `Se = (0.85, 0.70)`,
`Sp = (0.90, 0.95)`) with a reference standard of sensitivity 0.95 and
specificity 0.98.
[`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.html)
returns both `disease` (the true status, unobserved in practice) and
`reference` (the reference result, `NA` when unverified):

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
```

When the accuracy of the reference standard is known—for instance from
an external validation
study—[`reference = imperfect(sensitivity = , specificity = )`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
fixes it, taking two single numbers in `(0, 1]` with
`sensitivity + specificity > 1` (both default to `NULL`, are mutually
exclusive with `sensitivity_prior` and `specificity_prior`, and require
`dependence = "none"`). We compare `fit_naive`
([`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html))
with `fit_known`:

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

Treating the reference standard as perfect yields a sensitivity of `A`
of 0.741 and a prevalence of 0.168; with its known accuracy, they become
0.822 and 0.157, against the true 0.85 and 0.15. The false positives of
the reference standard fall mostly in profile `(0,0)`, the largest
profile, where they appear as diseased subjects missed by both tests and
lower the estimated sensitivities. The printout ends with a note and
marks `identified` as `FALSE` for every row: every estimate depends on
the values assumed for the reference standard, just as it depends on a
fixed odds ratio in [Section 8](#mnar).

More often, the accuracy of the reference standard is known only
approximately. Passing `sensitivity_prior` and `specificity_prior` to
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)—both
required, with no default—propagates that uncertainty into the
posterior:

``` r

fit_prior <- baysesp(
  data = d_ref,
  model = saturated(reference = imperfect(
    sensitivity_prior = elicit_beta(mean = 0.95, lower = 0.90),
    specificity_prior = elicit_beta(mean = 0.98, lower = 0.95)
  )),
  seed = 1
)
```

``` r

acc_prior <- test_accuracy(fit = fit_prior)
acc_prior[acc_prior$quantity %in% c("prevalence", "Se[A]", "Sp[A]",
                                    "Se[reference]", "Sp[reference]"), ]
#>         quantity      mean    median     lower     upper identified
#> 1     prevalence 0.1603575 0.1591055 0.1351093 0.1915481      FALSE
#> 2          Se[A] 0.8104518 0.8140643 0.6930999 0.8992574      FALSE
#> 3          Sp[A] 0.9061357 0.9063027 0.8914353 0.9197641      FALSE
#> 10 Se[reference] 0.9465562 0.9470471 0.9017011 0.9862099      FALSE
#> 11 Sp[reference] 0.9808097 0.9823031 0.9551579 0.9981816      FALSE
```

The credible intervals are wider than in `fit_known` because the
uncertainty in the reference standard carries over to the tests. As
before,
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
appends `Se[reference]` and `Sp[reference]` when priors are given (they
are omitted when fixed values are used, as in `fit_known`).

To see what the data themselves rule out, we apply
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html)
to `fit_naive`:

``` r

rb_ref <- reference_bounds(fit = fit_naive)
rb_ref
#>            quantity      mean    median     lower     upper identified
#> 1 min Se[reference] 0.9112706 0.9120746 0.8759797 0.9415853       TRUE
#> 2 min Sp[reference] 0.9631776 0.9645322 0.9346900 0.9835772       TRUE
```

[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html)
requires a saturated model fitted with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html):
in `fit_naive`, the proportions of positive reference results among
verified subjects are estimated without being restricted by an assumed
reference accuracy. Among verified subjects in `(1,1)` most reference
results are positive, so a reference standard less sensitive than that
proportion (0.911) could not produce them even if every subject in
`(1,1)` were diseased; likewise, `(0,0)` bounds the specificity from
below (0.963). Any pair above both limits explains the data equally
well, and the priors decide among them.

[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html)
compares the priors with the posteriors for `fit_prior`:

``` r

pp_ref <- prior_posterior(fit = fit_prior, seed = 1)
plot(pp_ref)
```

![](baysesp_files/figure-html/s9-prior-posterior-1.png)

For `Se[reference]` and `Sp[reference]`, the prior intervals come from
sampling the elicited priors under the constraint that the reference
standard is better than chance (\mathrm{Se}\_R + \mathrm{Sp}\_R \> 1),
while the posterior intervals show how the data truncate values below
the lower limits from
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html)
while leaving values inside the compatible region governed by the
priors.

### Sensitivity analysis, bounds, and a never-verified profile

[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
recomputes test accuracy across alternative reference standards without
refitting Stan. Starting from `fit_naive`
([`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)),
it pairs the posterior draws of the positive-reference proportions
\rho_t with each `(Se, Sp)` pair built by
[`reference_grid()`](https://giovannitinervia9.github.io/baysesp/reference/reference_grid.html).
Setting the seed ensures reproducible resampling:

``` r

set.seed(1)
sa <- sensitivity_analysis(
  fit = fit_naive,
  reference = reference_grid(sensitivity = c(0.95, 1), specificity = c(0.97, 0.98, 1))
)
sa[sa$quantity == "Se[A]", c("reference", "discarded", "pareto_k", "mean", "lower", "upper")]
#>               reference discarded  pareto_k      mean     lower     upper
#> 2  Se = 0.95, Sp = 0.97   0.32475 0.4680274 0.8468293 0.7477219 0.9088273
#> 11    Se = 1, Sp = 0.97   0.32200 0.4957661 0.8457267 0.7442524 0.9083198
#> 20 Se = 0.95, Sp = 0.98   0.07200 0.5724611 0.8217310 0.7140957 0.8975547
#> 29    Se = 1, Sp = 0.98   0.06850 0.4463338 0.8212966 0.7141996 0.8974277
#> 38    Se = 0.95, Sp = 1   0.00350 0.6039857 0.7405855 0.6541050 0.8171390
#> 47              perfect   0.00000        NA 0.7408667 0.6540862 0.8169917
```

In
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html),
`reference` accepts a single reference
standard—[`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
or
[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
with fixed values or priors under `dependence = "none"`—or a list of
them (default `NULL`, keeping the fitted model’s reference; available
only for
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
fitted with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)).
Here
[`reference_grid()`](https://giovannitinervia9.github.io/baysesp/reference/reference_grid.html)
builds that list from two arguments:

- `sensitivity`, `specificity`: numeric vectors of values in `(0, 1]`
  (no defaults), with `sensitivity + specificity > 1` for every pair;
  the pair `(1, 1)` becomes
  [`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html).

The sensitivity of `A` depends mainly on the specificity of the
reference standard and hardly on its sensitivity, because even small
changes in reference false positives in the large `(0,0)` profile shift
`Se[A]` substantially. Two columns check the approximation:

- `discarded`: the proportion of posterior draws incompatible with that
  reference standard (giving a diseased proportion outside \[0, 1\] in
  some profile); a large proportion means the data contradict that pair.
- `pareto_k`: the Pareto \hat{k} diagnostic from Pareto-smoothed
  importance sampling ([Vehtari et al. 2024](#ref-vehtari2024)). Because
  `fit_naive` places `positive_prior` on the positive-reference
  proportions \rho_t whereas a model with
  [`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
  places it on the diseased proportions \phi^{(1)}\_t among the
  verified, the compatible draws are reweighted by the prior ratio and
  resampled (`pareto_k` is `NA` for a perfect reference standard, which
  needs no reweighting). When `pareto_k` exceeds 0.7 or more than 90% of
  draws are discarded,
  [`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
  warns and recommends fitting the model directly with
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html).
  Here every finite `pareto_k` stays below 0.7 and at most 32.5% of
  draws are discarded, so no refit is needed.

[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html),
again from `fit_naive`, accepts `reference_sensitivity` and
`reference_specificity`—each a single number in `(0, 1]`, an interval
`c(lower, upper)`, or `NULL` (the default, meaning `1`, an error-free
reference standard)—and reports the range of each quantity across them.
Here we allow every sensitivity compatible with the data (`c(0, 1)`) and
a specificity of at least 0.95:

``` r

bounds_ref_mar <- accuracy_bounds(
  fit = fit_naive,
  reference_sensitivity = c(0, 1),
  reference_specificity = c(0.95, 1)
)
bounds_ref_mar
#>     quantity lower_bound upper_bound     lower     upper
#> 1 prevalence   0.1365278   0.1831985 0.1235982 0.2107562
#> 2      Se[A]   0.7425461   0.8855233 0.6540862 0.9202350
#> 3      Sp[A]   0.8991996   0.9120367 0.8866718 0.9237301
#> 4      Se[B]   0.6231935   0.7484259 0.5447496 0.7967206
#> 5      Sp[B]   0.9383189   0.9495273 0.9281996 0.9583823
```

Allowing reference specificity down to 0.95 widens the identification
interval of `Se[A]` to 0.743–0.886 (95% credible region 0.654 to 0.920),
while `Sp[A]` moves only between 0.899 and 0.912. Under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html),
each quantity is a ratio of linear functions of the reference accuracy,
so its extremes lie at the vertices of the compatible rectangle and are
evaluated almost instantly. When `odds_ratio` is also different from 1
or given as an interval (combining MNAR verification with an imperfect
reference standard), the extremes can lie inside the box;
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html)
then runs a coarse grid search followed by local optimization for each
posterior draw, which takes noticeably longer (around a minute for 4,000
draws):

``` r

accuracy_bounds(
  fit = fit_naive,
  odds_ratio = c(1, 2),
  reference_sensitivity = c(0.90, 1),
  reference_specificity = c(0.95, 1)
)
```

Finally, a screen-positive design—where profile `(0,0)` is never
verified—can also have an imperfect reference standard. We simulate this
setting (`verification_prob = c(0, 0.9, 0.9, 1)`,
`reference_sensitivity = 0.95`, `reference_specificity = 0.98`) and fit
a saturated model with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
and an explicit `unverified_prevalence_prior`:

``` r

set.seed(2028)
study_ref_screen <- simulate_study(
  n = 5000,
  prevalence = 0.15,
  sensitivity = c(A = 0.85, B = 0.70),
  specificity = c(A = 0.90, B = 0.95),
  verification_prob = c(0, 0.9, 0.9, 1),
  reference_sensitivity = 0.95,
  reference_specificity = 0.98
)
d_ref_screen <- baysesp_data(
  data = study_ref_screen,
  tests = c("A", "B"),
  reference = "reference"
)
```

``` r

fit_ref_screen_naive <- baysesp(
  data = d_ref_screen,
  model = saturated(
    unverified_prevalence_prior = elicit_beta(mean = 0.01, upper = 0.03)
  ),
  seed = 1
)
```

With an imperfect reference standard, even relative accuracy ratios are
no longer identified by the data alone, because they depend on the
reference accuracy. Under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html),
however, the ratio of sensitivities (`rTPR`) depends only on the
specificity of the reference standard (and not on its sensitivity or on
the diseased proportion in `(0,0)`), while the ratio of false positive
rates (`rFPR`) depends only on its sensitivity. Passing
`reference_specificity = 0.98` to
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html)
therefore computes `TPR[A] / TPR[B]` directly:

``` r

ratios_ref_screen <- accuracy_ratios(
  fit = fit_ref_screen_naive,
  reference_specificity = 0.98
)
ratios_ref_screen
#>          quantity     mean   median    lower    upper probability
#> 1 TPR[A] / TPR[B] 1.278264 1.276245 1.200149 1.367931           1
```

The estimated ratio 1.278 (95% interval 1.200 to 1.368) covers the true
0.85 / 0.70 = 1.214 (both `reference_sensitivity` and
`reference_specificity` take a single number in `(0, 1]` or `NULL` by
default for a perfect reference, with their sum above 1 when both are
given; passing `reference_sensitivity` alone returns `FPR[A] / FPR[B]`,
and under MNAR with `odds_ratio` different from 1 both are required).

For absolute accuracy,
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html)
combines both sources of non-identification at once, varying the
diseased proportion in `(0,0)` over \[0, 1\] and the reference accuracy
over the compatible subset of the intervals given:

``` r

bounds_ref_screen <- accuracy_bounds(
  fit = fit_ref_screen_naive,
  reference_sensitivity = c(0.90, 1),
  reference_specificity = c(0.95, 1)
)
bounds_ref_screen
#>     quantity lower_bound upper_bound      lower     upper
#> 1 prevalence   0.1331154   0.8905059 0.12330970 0.8997557
#> 2      Se[A]   0.1373693   0.8973380 0.12725005 0.9215162
#> 3      Sp[A]   0.3282781   0.9168868 0.29067269 0.9255660
#> 4      Se[B]   0.1081475   0.7062751 0.09872915 0.7428900
#> 5      Sp[B]   0.5925417   0.9523660 0.55238901 0.9594621
```

With `(0,0)` never verified and the reference accuracy allowed to vary
over `[0.90, 1]` and `[0.95, 1]`, the identification interval for
`Se[A]` spans from 0.137 to 0.897, reflecting how much the absolute
quantities rely on external assumptions when both problems occur
together.

### Dependence between the reference standard and the tests

All models above assume `dependence = "none"`: given disease status, the
errors of the reference standard do not depend on the test results. When
the cases missed by the tests are also harder for the reference standard
to detect,
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
offers two ways to allow conditional dependence ([Dendukuri and Joseph
2001](#ref-dendukuri2001)):

- `dependence = "test"` models an explicit, directional dependence on
  each test result through log odds ratios \gamma\_{d,k}, with a
  required real-line `dependence_prior` such as
  [`prior_normal()`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html)
  or
  [`prior_student()`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.html)
  (default `NULL`, allowed only for `dependence = "test"`). Here
  `sensitivity_prior` and `specificity_prior` act on the accuracy of the
  reference standard in subjects with all tests negative.
- `dependence = "profile"` assigns each response profile its own
  sensitivity and specificity around typical values via a hierarchical
  normal prior on the logit scale, with a required real-line
  `heterogeneity_prior` such as
  [`prior_normal()`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html)
  or
  [`prior_student()`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.html)
  (default `NULL`, allowed only for `dependence = "profile"`, and
  truncated to positive values so
  [`heterogeneity_prior = prior_normal(mean = 0, sd = 0.5)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html)
  is a half-normal). The profile deviations are exchangeable, allowing
  arbitrary profile-level heterogeneity without assuming a direction
  across tests.

For both `dependence = "test"` and `dependence = "profile"`,
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
automatically raises Stan’s `adapt_delta` to `0.99` (for every model
class) to prevent divergent transitions, which makes sampling somewhat
slower.
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.html)
extracts the posterior sensitivity and specificity of the reference
standard in each profile (while
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
continues to report the marginal `Se[reference]` and `Sp[reference]`
averaged over profiles):

``` r

fit_dep <- baysesp(
  data = d_ref,
  model = saturated(reference = imperfect(
    sensitivity_prior = elicit_beta(mean = 0.95, lower = 0.90),
    specificity_prior = elicit_beta(mean = 0.98, lower = 0.95),
    dependence = "test",
    dependence_prior = prior_normal(mean = 0, sd = 0.5)
  )),
  seed = 1
)
```

``` r

reference_accuracy(fit = fit_dep)
#>             quantity      mean    median     lower     upper identified
#> 1 Se[reference](0,0) 0.9471069 0.9510500 0.8879680 0.9862134      FALSE
#> 2 Sp[reference](0,0) 0.9801958 0.9813281 0.9547920 0.9976830      FALSE
#> 3 Se[reference](1,0) 0.9558887 0.9610731 0.8934333 0.9920128      FALSE
#> 4 Sp[reference](1,0) 0.9838714 0.9869566 0.9534004 0.9985074      FALSE
#> 5 Se[reference](0,1) 0.9558796 0.9614926 0.8913537 0.9912199      FALSE
#> 6 Sp[reference](0,1) 0.9838545 0.9864205 0.9532813 0.9986161      FALSE
#> 7 Se[reference](1,1) 0.9635537 0.9689910 0.9113020 0.9949474      FALSE
#> 8 Sp[reference](1,1) 0.9868293 0.9901595 0.9544290 0.9990467      FALSE
```

``` r

fit_prof <- baysesp(
  data = d_ref,
  model = saturated(reference = imperfect(
    sensitivity_prior = elicit_beta(mean = 0.95, lower = 0.90),
    specificity_prior = elicit_beta(mean = 0.98, lower = 0.95),
    dependence = "profile",
    heterogeneity_prior = prior_normal(mean = 0, sd = 0.5)
  )),
  seed = 1
)
#> Warning: There were 1 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
```

``` r

reference_accuracy(fit = fit_prof)
#>             quantity      mean    median     lower     upper identified
#> 1 Se[reference](0,0) 0.9437548 0.9512252 0.8482068 0.9895641      FALSE
#> 2 Sp[reference](0,0) 0.9810072 0.9827748 0.9536877 0.9982700      FALSE
#> 3 Se[reference](1,0) 0.9434267 0.9513534 0.8457022 0.9898808      FALSE
#> 4 Sp[reference](1,0) 0.9766652 0.9826376 0.9160693 0.9985408      FALSE
#> 5 Se[reference](0,1) 0.9442042 0.9513304 0.8480036 0.9898330      FALSE
#> 6 Sp[reference](0,1) 0.9770714 0.9827223 0.9177894 0.9983765      FALSE
#> 7 Se[reference](1,1) 0.9486589 0.9497245 0.9025285 0.9894214      FALSE
#> 8 Sp[reference](1,1) 0.9777217 0.9829633 0.9294966 0.9983556      FALSE
```

In both tables every row has `identified = FALSE`: in
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
profile-specific reference accuracies are not identified by the data and
reflect the priors combined with the observed proportions of positive
reference results. With `dependence = "profile"` the data give no
information on the reference accuracy in each profile, so the prevalence
and the accuracy of every test follow entirely from the priors. With
`dependence = "test"` the data restrict the reference accuracy only
weakly, especially when the tests are close to conditionally independent
given disease, and `dependence_prior` largely decides the results. In
both cases it is worth comparing prior and posterior with
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html)
and refitting with different priors to see how much the conclusions
change.

Everything introduced here for
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)—fixed
values, priors, all three dependence levels (`"none"`, `"test"`, and
`"profile"`), and
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.html)—is
also available for
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html).
By contrast,
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html),
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html),
[`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html),
and
[`sensitivity_analysis(reference = )`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
are available for
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
fitted with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html).
In structured models, the dependence structure assumed for the tests can
make the reference standard’s accuracy estimable, as a further test in a
latent-class model; as discussed in [Section 10](#structured), that
information comes from the assumed structure rather than from the data
alone ([Albert and Dodd 2004](#ref-albert2004)).

## 10. Models for the dependence between tests

### Log-linear and random effects models

So far, every analysis has used
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
which puts no restriction on how the tests depend on each other among
diseased or healthy subjects.
[baysesp](https://github.com/giovannitinervia9/baysesp) also provides
two structured model families that assume a form for that dependence
within each disease group.

The first,
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
models profile probabilities on the log scale: `interaction_order = 1`
assumes *conditional independence* (given disease status, one test gives
no information about another); `interaction_order = 2` allows pairwise
associations via log odds ratios; `interaction_order` equal to the
number of tests imposes no restriction ([Baker 1995](#ref-baker1995)).
The second,
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
links all tests within each disease group to a shared unobserved
(*latent*) normal variable, with one *loading* per test and disease
group ([Qu et al. 1996](#ref-qu1996); [Dendukuri and Joseph
2001](#ref-dendukuri2001)).

### A study with three dependent tests

Tests often err together: a mild case of disease may be missed by every
test at once ([Vacek 1985](#ref-vacek1985); [Torrance-Rynard and Walter
1997](#ref-torrancerynard1997)). To illustrate, we simulate `n = 10000`
subjects with three tests (`A`, `B`, `C`), `prevalence = 0.2`, true
sensitivities 0.9, 0.8, 0.7, true specificities 0.85, 0.9, 0.95,
`odds_ratio = 1` (MAR), and
`verification_prob = c(0.1, rep(0.8, 6), 1)`. We pass
[`dependence = latent_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/latent_dependence.html)—the
same structure used by
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)—then
summarize the data with
[`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.html)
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
  reference = "reference",
  verified = "verified",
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
[`latent_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/latent_dependence.html)
are:

- `diseased_loadings`: one loading per test among the diseased, or a
  single value for all tests (default 0, conditional independence). A
  loading of 0 makes a test independent of the others. Two tests with
  loadings b_j and b_k have latent correlation b_j b_k / \sqrt{(1 +
  b_j^2)(1 + b_k^2)}, positive when the loadings have the same sign and
  negative when they have opposite signs;
- `healthy_loadings`: the same among the healthy (default 0).

With `diseased_loadings = c(1, 1, 0.5)` the latent correlation among the
diseased is 0.5 between `A` and `B` and about 0.32 between `C` and each
of the other two; with `healthy_loadings = c(0.5, 0.5, 0)` it is 0.2
between `A` and `B` among the healthy, and `C` is independent of them.

Here `A` and `B` depend strongly among diseased subjects and `C` weakly,
while among healthy subjects only `A` and `B` depend weakly;
`sensitivity` and `specificity` remain marginal
([`dependence = probit_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/probit_dependence.html)
gives correlations of any sign). In `d3`, look at the totals (3 tests, 8
profiles, 10000 subjects, 4041 verified,
`never-verified profiles: none`) and counts: `0 0 0` has 4 positive, 598
negative, and 5360 unverified; `1 1 1` has 1121 positive, 8 negative,
and 0 unverified.

### Fitting the structured models

We fit four models to `d3` with `seed = 1`,
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html),
and
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html):
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
[`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
[`model = loglinear(interaction_order = 2)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html).
Notice how `fit3_ll2` is fitted with
[`update()`](https://giovannitinervia9.github.io/baysesp/reference/update.baysesp_fit.html):
it reuses the data, backend, and sampling settings (chains, iterations,
seed, and any additional backend arguments) from `fit3_sat`, replacing
only `model`:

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
    verification = mar(),
    reference = perfect()
  ),
  seed = 1
)
fit3_ll2 <- update(fit3_sat, model = loglinear(interaction_order = 2))
fit3_re <- baysesp(
  data = d3,
  model = random_effects(
    prevalence_prior = prior_beta(mean = 0.5, precision = 2),
    sensitivity_prior = prior_beta(mean = 0.5, precision = 2),
    specificity_prior = prior_beta(mean = 0.5, precision = 2),
    loadings_prior = prior_normal(mean = 0, sd = 1),
    positive_loadings = TRUE,
    verification = mar(),
    reference = perfect()
  ),
  seed = 1
)
```

For
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
the seven arguments are:

- `interaction_order`: largest number of tests in an interaction, from 1
  (default, conditional independence) up to the number of tests;
- `prevalence_prior`: prior on the prevalence (default uniform,
  [`prior_beta(mean = 0.5, precision = 2)`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html));
- `sensitivity_prior` and `specificity_prior`: priors on the sensitivity
  and on the specificity, a beta prior
  ([`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html)
  or
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.html))
  for all tests or a list with one per test (default uniform). With
  `interaction_order = 1` they are the priors of \mathrm{Se}\_k and
  \mathrm{Sp}\_k. With order 2 or more they act on the sensitivity and
  specificity of test k among the subjects negative on all the other
  tests, P(T_k = 1 \mid D = 1, T_j = 0\\ (j \neq k)) and P(T_k = 0 \mid
  D = 0, T_j = 0\\ (j \neq k)); the priors implied on the marginal
  \mathrm{Se}\_k and \mathrm{Sp}\_k also depend on `interactions_prior`;
- `interactions_prior`: real-line prior on the interactions (log odds
  ratios between tests; default
  [`prior_normal(mean = 0, sd = 1)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html)),
  unused with order 1;
- `verification`: verification assumption
  ([`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html),
  default, or
  [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)),
  as in
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html);
- `reference`: the reference standard,
  [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
  (default) or
  [`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
  ([Section 9](#imperfect)), as in
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html).

For
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
the seven arguments are:

- `prevalence_prior`: prior on the prevalence (default uniform,
  [`prior_beta(mean = 0.5, precision = 2)`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.html));
- `sensitivity_prior` and `specificity_prior`: priors on the sensitivity
  and on the specificity, as in
  [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html).
  Here they are exactly the priors of \mathrm{Se}\_k and \mathrm{Sp}\_k,
  whatever the loadings;
- `loadings_prior`: real-line prior on the loadings (default
  [`prior_normal(mean = 0, sd = 1)`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.html));
- `positive_loadings`: `TRUE` (default) keeps loadings positive so tests
  correlate positively, as usual when measuring one condition; `FALSE`
  allows negative dependence but can make the MCMC sampler unreliable.
  Under `positive_loadings = TRUE`, conditional independence (all
  loadings equal to 0) lies on the boundary of the parameter space: when
  the tests are in fact conditionally independent, the posterior retains
  some positive dependence, so individual test accuracies are still well
  estimated, whereas credible-interval coverage for combined rules such
  as
  [`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.html)
  is reduced. In that setting, compare
  [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)
  with
  [`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
  using
  [`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html)
  ([Section 11](#comparison)) before relying on combined-rule estimates;
- `verification`: verification assumption
  ([`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html),
  default, or
  [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html));
- `reference`: the reference standard, as in
  [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html).

To compare the four fits, a small helper `sensitivities()` calls
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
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
tab3 <- sensitivities(list(saturated = fit3_sat, independence = fit3_ci,
                           order_2 = fit3_ll2, random_effects = fit3_re))
tab3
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
0.7): `saturated` (0.198, 0.910, 0.809, 0.708), `order_2` (0.197, 0.912,
0.811, 0.709), and `random_effects` (0.197, 0.912, 0.811, 0.709) recover
them well. `independence` (`interaction_order = 1`) overestimates
`Se[A]` (0.929, 0.917 to 0.941) and `Se[B]` (0.829, 0.812 to 0.846),
excluding 0.9 and 0.8, because treating dependent tests as independent
makes shared errors look like accuracy. With every profile verified,
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
needs no dependence assumption, so structured models add little here.

Dependence also matters for rules combining tests. With
[`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.html),
a rule is a function taking the profile matrix (one row per profile,
columns named by test) and returning whether each is positive. We define
`confirmed` (“positive if `A` is positive and `B` or `C` confirms it”)
and compare `"A"` with `confirmed` via
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html):

``` r

confirmed <- test_rule(
  name = "A confirmed",
  positive = function(profiles) {
    profiles[, "A"] == 1 & (profiles[, "B"] == 1 | profiles[, "C"] == 1)
  }
)
acc3_rules <- rule_accuracy(fit = fit3_sat, rules = list("A", confirmed))
acc3_rules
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
[`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.html),
the two arguments are:

- `name`: label of the rule in the output table;
- `positive`: function returning `TRUE` for positive profiles and
  `FALSE` otherwise.

In the output, confirmation lowers sensitivity (`Se[A]` 0.910 to
`Se[A confirmed]` 0.854) while raising specificity (`Sp[A]` 0.850 to
0.969) and `PPV` (0.599 to 0.872, with `NPV` moving from 0.975 to
0.964), and `identified` is `TRUE` throughout. Combined rules must use a
model allowing dependence
([`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
[`model = loglinear(interaction_order = 2)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
or higher, or
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)).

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
  reference = "reference",
  verified = "verified",
  counts = NULL
)
```

Now we fit
[`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
[`model = loglinear(interaction_order = 2)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)
to `data = d3_never`, alongside
[`model = saturated(unverified_prevalence_prior = elicit_beta(mean = 0.02, upper = 0.05))`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html).
Structured models take no prior on `0 0 0` because their assumed
structure fills it in:

``` r

fit3n_ci <- baysesp(data = d3_never, model = loglinear(interaction_order = 1), seed = 1)
fit3n_ll2 <- update(fit3n_ci, model = loglinear(interaction_order = 2))
fit3n_re <- update(fit3n_ci, model = random_effects())
#> Warning: The largest R-hat is 1.53, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
#> Warning: The Gauss-Hermite quadrature with 32 nodes may be inaccurate for the
#> loadings of this fit: on 200 posterior draws, the profile probabilities differ
#> by up to 0.015 from those computed with 64 nodes. Refit with
#> `random_effects(quad_nodes = 64)`.
fit3n_sat <- update(
  fit3n_ci,
  model = saturated(unverified_prevalence_prior = elicit_beta(mean = 0.02, upper = 0.05))
)
```

Notice the [rstan](https://mc-stan.org/rstan/) warnings on `fit3n_re`: 0
divergent transitions, largest R-hat equal to 1.53 (meaning the Markov
chains did not mix), and both bulk and tail effective sample sizes too
low. Next, we run `sensitivities()` on the three structured fits:

``` r

tab3n <- sensitivities(list(independence = fit3n_ci, order_2 = fit3n_ll2,
                            random_effects = fit3n_re))
tab3n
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
without any warning; `order_2` stays near truth (0.200, 0.903, 0.808,
0.698); and `random_effects` gives a distorted `prevalence` mean (0.293,
0.191 to 0.588) and `Se[A]` (0.750, 0.278 to 0.923). To see why
`fit3n_re` failed, we check each chain’s mean `prevalence` via
[`posterior::extract_variable_matrix()`](https://mc-stan.org/posterior/reference/extract_variable_matrix.html):

``` r

re_chain_means <- colMeans(posterior::extract_variable_matrix(fit3n_re@draws, "prevalence"))
re_chain_means
#>         1         2         3         4 
#> 0.5741164 0.1994698 0.1995423 0.1993891
```

One chain averages 0.199 (near 0.2), while the other chains average up
to 0.574, placing most diseased subjects in `0 0 0`. Without verified
`0 0 0` subjects, both explanations fit the data under
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
splitting the chains across separated modes; a non-convergent fit like
`fit3n_re` must never be used.

By contrast,
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
exposes the full range compatible with the data, which we inspect via
[`accuracy_bounds(fit = fit3n_sat)`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html):

``` r

bounds3n_sat <- accuracy_bounds(fit = fit3n_sat)
bounds3n_sat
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
`upper`): `prevalence` can lie from 0.195 to 0.791 (0.187 to 0.798), and
`Se[A]` from 0.228 to 0.927 (0.219 to 0.939). Within this range only the
assumed structure chooses; `independence` sits at the edge (`prevalence`
0.195, `Se[A]` 0.928), implying almost no diseased subjects in `0 0 0`.

This precision comes from the assumed structure, not the data, so a
wrong structure gives a wrong answer with a confident interval ([Albert
and Dodd 2004](#ref-albert2004), [2008](#ref-albert2008)). The same
holds for `odds_ratio` under
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html),
which structured models appear to estimate. Their `identified` column is
`TRUE` only for quantities not involving never-verified profiles (and
under
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html));
quantities relying on never-verified profiles or `odds_ratio` under
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
are *not identified* from the data alone. Use
[`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html)
to see the induced prior on accuracy, and
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
to refit for each `odds_ratio` (forwarding arguments like `seed` to
[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)).

### Structured models with an imperfect reference

Both
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)
accept
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
at every dependence level (`dependence = "none"`, `"test"`, and
`"profile"`). In this setting, the structured model acts as a
latent-class model ([Joseph et al. 1995](#ref-joseph1995); [Qu et al.
1996](#ref-qu1996); [Dendukuri and Joseph 2001](#ref-dendukuri2001)):
because the dependence between the tests is restricted, the sensitivity
and specificity of the reference standard (`Se[reference]` and
`Sp[reference]`) become formally estimable alongside the accuracy of the
tests. As with never-verified profiles and MNAR verification, however,
this extra information comes entirely from the assumed dependence
structure rather than from the data alone, and estimates can be badly
biased if that structure is wrong ([Albert and Dodd
2004](#ref-albert2004)). For this reason,
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
marks `identified` as `FALSE` for every row when
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html).

Because a latent-class posterior also has a symmetric mode with the
diseased and healthy labels swapped—which the better-than-chance
constraint excludes, yet chains started near it can stick at the
boundary—[`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html)
automatically initializes the chains of structured models with
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
from a short pilot fit of the same model with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
unless the user passes `init`.

To illustrate, we simulate `n = 5000` subjects with three conditionally
independent tests (`A`, `B`, `C`), complete verification
(`verification_prob = 1`), and an imperfect reference standard with true
sensitivity 0.90 and true specificity 0.95:

``` r

set.seed(2028)
study3_ref <- simulate_study(
  n = 5000,
  prevalence = 0.2,
  sensitivity = c(A = 0.9, B = 0.8, C = 0.7),
  specificity = c(A = 0.85, B = 0.9, C = 0.95),
  verification_prob = 1,
  dependence = independence(),
  reference_sensitivity = 0.90,
  reference_specificity = 0.95
)
d3_ref <- baysesp_data(data = study3_ref, tests = c("A", "B", "C"), reference = "reference")
```

We fit
[`model = loglinear(interaction_order = 1, reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
and then use
[`update()`](https://giovannitinervia9.github.io/baysesp/reference/update.baysesp_fit.html)
to switch to
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
with elicited priors on the reference standard:

``` r

fit3_ref_perf <- baysesp(
  data = d3_ref,
  model = loglinear(interaction_order = 1, reference = perfect()),
  seed = 1
)
fit3_ref_imp <- update(
  fit3_ref_perf,
  model = loglinear(
    interaction_order = 1,
    reference = imperfect(
      sensitivity_prior = elicit_beta(mean = 0.90, lower = 0.82),
      specificity_prior = elicit_beta(mean = 0.95, lower = 0.90)
    )
  )
)
```

Next, we compare the posterior summaries from
[`test_accuracy(fit = fit3_ref_perf)`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
and
[`test_accuracy(fit = fit3_ref_imp)`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html):

``` r

acc3_ref_perf <- test_accuracy(fit = fit3_ref_perf)
acc3_ref_imp <- test_accuracy(fit = fit3_ref_imp)
qty_ref <- c("prevalence", "Se[A]", "Se[B]", "Se[C]",
             "Sp[A]", "Sp[B]", "Sp[C]", "Se[reference]", "Sp[reference]")
i_perf <- match(qty_ref, acc3_ref_perf$quantity)
i_imp <- match(qty_ref, acc3_ref_imp$quantity)
data.frame(
  quantity = qty_ref,
  perfect_mean = acc3_ref_perf$mean[i_perf],
  imperfect_mean = acc3_ref_imp$mean[i_imp],
  imperfect_lower = acc3_ref_imp$lower[i_imp],
  imperfect_upper = acc3_ref_imp$upper[i_imp]
)
#>        quantity perfect_mean imperfect_mean imperfect_lower imperfect_upper
#> 1    prevalence    0.2270067      0.2006506       0.1879758       0.2139259
#> 2         Se[A]    0.7459025      0.8972900       0.8745851       0.9192662
#> 3         Se[B]    0.6586581      0.7978356       0.7688882       0.8255448
#> 4         Se[C]    0.5747985      0.7051423       0.6728592       0.7364089
#> 5         Sp[A]    0.8368482      0.8554843       0.8437170       0.8673327
#> 6         Sp[B]    0.8831566      0.9001103       0.8896912       0.9100551
#> 7         Sp[C]    0.9309775      0.9467928       0.9389784       0.9540449
#> 8 Se[reference]           NA      0.9024554       0.8781886       0.9245260
#> 9 Sp[reference]           NA      0.9425840       0.9338239       0.9509127
```

Treating the imperfect reference as error-free (`fit3_ref_perf`) pulls
the estimated sensitivities down to 0.746, 0.659, and 0.575 (true values
0.9, 0.8, 0.7) and the specificities down to 0.837, 0.883, and 0.931
(true values 0.85, 0.9, 0.95), because reference errors are attributed
to the tests. Under `fit3_ref_imp`, the model recovers the test
sensitivities (0.897, 0.798, 0.705), the test specificities (0.855,
0.900, 0.947), and the prevalence (0.201, true 0.2), while estimating
`Se[reference]` at 0.902 (0.878 to 0.925) and `Sp[reference]` at 0.943
(0.934 to 0.951).

Before turning to model comparison in [Section 11](#comparison), we
inspect the conditional dependence that each model estimates or
assumes—both among the tests and between an imperfect reference standard
and the tests.

### The estimated dependence between tests

While
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
and
[`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html)
summarize clinical performance,
[`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.html)
inspects the conditional dependence within each disease group—among the
tests, and also between the reference standard and each test when
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
is used. Because its pairwise measures are computed from the same
profile probabilities for every model, they allow a direct comparison
between what
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
estimates freely and what each structured model estimates or assumes. We
start with the saturated fit `fit3_sat` on the three-test study `d3`
from [earlier in this section](#fitting-structured):

``` r

dep_sat <- test_dependence(fit = fit3_sat)
dep_sat
#> Conditional dependence between tests (correlation): saturated model, transparent parametrization
#>     class pair     measure   mean median  lower upper identified
#>  diseased  A:B correlation  0.243  0.240  0.142 0.351       TRUE
#>  diseased  A:C correlation  0.102  0.099  0.013 0.201       TRUE
#>  diseased  B:C correlation  0.124  0.122  0.054 0.200       TRUE
#>   healthy  A:B correlation  0.090  0.090  0.063 0.118       TRUE
#>   healthy  A:C correlation -0.002 -0.002 -0.024 0.023       TRUE
#>   healthy  B:C correlation  0.000 -0.001 -0.021 0.024       TRUE
```

[`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.html)
takes three arguments:

- `fit`: a fitted model returned by
  [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.html);
- `measure`: `"correlation"` (default), `"covariance"`, `"odds_ratio"`,
  or `"parameters"`, choosing the scale on which dependence is reported;
- `level`: probability of the credible intervals (default 0.95).

The three pairwise measures summarize the 2 \times 2 joint distribution
of each pair of tests j and k within disease class d (letting p\_{j \mid
d} and p\_{k \mid d} be the probabilities that each test is positive and
p\_{jk \mid d} the probability that both are positive):

- `"covariance"`: the conditional covariance p\_{jk \mid d} - p\_{j \mid
  d} p\_{k \mid d} ([Vacek 1985](#ref-vacek1985)). Under conditional
  independence, both tests would be positive together with probability
  p\_{j \mid d} p\_{k \mid d}; the covariance measures how far the
  actual joint probability departs from that product. For example, if
  two tests with sensitivities 0.90 and 0.80 are both positive in 75% of
  diseased subjects rather than 0.90 \times 0.80 = 72\\, their
  conditional covariance is +0.03.
- `"correlation"`: the conditional covariance scaled by \sqrt{p\_{j \mid
  d}(1 - p\_{j \mid d})\\ p\_{k \mid d}(1 - p\_{k \mid d})}. Zero means
  independence, positive values mean agreement beyond chance, and
  negative values mean disagreement; because binary variables have
  bounds set by their marginal probabilities, the largest attainable
  correlation depends on the tests’ sensitivities or specificities.
- `"odds_ratio"`: the pairwise odds ratio p\_{11} p\_{00} / (p\_{10}
  p\_{01}) within each disease class. Values above 1 mean the two tests
  agree more often than under independence (testing positive on one
  raises the odds of testing positive on the other at the same disease
  status), values below 1 mean they tend to disagree, and 1 means
  conditional independence. Unlike covariance and correlation, the odds
  ratio is not constrained by the marginal accuracies of the two tests.

Calling
[`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.html)
with `measure = "odds_ratio"` on `fit3_sat` highlights the simulated
structure (`diseased_loadings = c(1, 1, 0.5)`,
`healthy_loadings = c(0.5, 0.5, 0)`):

``` r

or_sat <- test_dependence(fit = fit3_sat, measure = "odds_ratio")
or_sat
#> Conditional dependence between tests (odds_ratio): saturated model, transparent parametrization
#>     class pair    measure  mean median lower upper identified
#>  diseased  A:B odds_ratio 5.280  5.093 2.955 8.596       TRUE
#>  diseased  A:C odds_ratio 2.111  2.014 1.115 3.615       TRUE
#>  diseased  B:C odds_ratio 1.938  1.900 1.353 2.731       TRUE
#>   healthy  A:B odds_ratio 2.028  2.021 1.666 2.424       TRUE
#>   healthy  A:C odds_ratio 0.984  0.975 0.700 1.317       TRUE
#>   healthy  B:C odds_ratio 1.000  0.991 0.680 1.382       TRUE
```

Among diseased subjects, all three odds ratios sit clearly above
1—strongest for `A:B` (5.280, 95% interval 2.955 to 8.596) and more
moderate for `A:C` (2.111) and `B:C` (1.938). Among healthy subjects,
`A:B` shows clear positive association (2.028, interval 1.666 to 2.424),
whereas `A:C` (0.984) and `B:C` (1.000) straddle 1, reflecting that `C`
was simulated independently of `A` and `B` among the healthy.

Comparing the default pairwise correlations across all four fits to `d3`
shows what each model estimates or imposes:

``` r

dep_ci <- test_dependence(fit = fit3_ci)
dep_ll2 <- test_dependence(fit = fit3_ll2)
dep_re <- test_dependence(fit = fit3_re)
dep_ci
#> Conditional dependence between tests (correlation): log-linear model of order 1
#>     class pair     measure mean median lower upper identified
#>  diseased  A:B correlation    0      0     0     0       TRUE
#>  diseased  A:C correlation    0      0     0     0       TRUE
#>  diseased  B:C correlation    0      0     0     0       TRUE
#>   healthy  A:B correlation    0      0     0     0       TRUE
#>   healthy  A:C correlation    0      0     0     0       TRUE
#>   healthy  B:C correlation    0      0     0     0       TRUE
#> Note: Zero by assumption of the model (conditional independence of the tests): A:B, A:C, B:C.
dep_ll2
#> Conditional dependence between tests (correlation): log-linear model of order 2
#>     class pair     measure   mean median  lower upper identified
#>  diseased  A:B correlation  0.231  0.230  0.152 0.312       TRUE
#>  diseased  A:C correlation  0.098  0.096  0.033 0.171       TRUE
#>  diseased  B:C correlation  0.120  0.120  0.062 0.181       TRUE
#>   healthy  A:B correlation  0.088  0.088  0.062 0.116       TRUE
#>   healthy  A:C correlation -0.003 -0.004 -0.025 0.019       TRUE
#>   healthy  B:C correlation -0.002 -0.003 -0.023 0.021       TRUE
dep_re
#> Conditional dependence between tests (correlation): random effects model, Gauss-Hermite quadrature with 32 nodes
#>     class pair     measure  mean median lower upper identified
#>  diseased  A:B correlation 0.233  0.232 0.155 0.311       TRUE
#>  diseased  A:C correlation 0.094  0.092 0.041 0.159       TRUE
#>  diseased  B:C correlation 0.116  0.115 0.061 0.173       TRUE
#>   healthy  A:B correlation 0.088  0.088 0.062 0.117       TRUE
#>   healthy  A:C correlation 0.006  0.004 0.000 0.021       TRUE
#>   healthy  B:C correlation 0.006  0.004 0.000 0.019       TRUE
```

`fit3_ci` fixes every pair to 0 (with a printed note recording that
conditional independence is assumed rather than estimated). Both
`fit3_ll2` and `fit3_re` agree closely with `fit3_sat` where true
dependence exists—for instance, `A:B` averages 0.243 under `fit3_sat`,
0.231 under `fit3_ll2`, and 0.233 under `fit3_re` among the diseased,
and 0.090, 0.088, and 0.088 among the healthy—while the structured
models yield slightly tighter credible intervals. A subtle contrast
appears for the independent healthy pairs `A:C` and `B:C`: `fit3_sat`
(-0.002 and 0.000) and `fit3_ll2` (-0.003 and -0.002) center on zero,
whereas `fit3_re` stays slightly positive (0.006, interval 0.000 to
0.021) because `positive_loadings = TRUE` restricts all loadings to
positive values.

Calling [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
pairwise result draws two upper-triangular matrices side by side, one
for `diseased` and one for `healthy`:

``` r

plot(dep_sat)
```

![](baysesp_files/figure-html/s10-dependence-plot-1.png)

In each panel, the rows from top to bottom give the first test of every
pair and the columns—labeled along the top—give the second test. Each
tile displays the posterior mean and credible interval and is shaded
from orange (negative) through white (independence) to blue (positive;
on the log scale for `measure = "odds_ratio"`). The color scale is fixed
(from -1 to 1 for correlations), so the intensity of a tile shows how
strong the dependence is, not how it compares with the other pairs. When
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
is used, the reference standard is added as the last column, and any
pair fixed at independence by assumption of the model appears as a gray
tile labeled “assumed”.

Finally, `measure = "parameters"` returns each structured model’s own
dependence parameters on their native scale, together with a legend
underneath the table defining each parameter type:

``` r

par_ll2 <- test_dependence(fit = fit3_ll2, measure = "parameters")
par_re <- test_dependence(fit = fit3_re, measure = "parameters")
par_ll2
#> Dependence parameters: log-linear model of order 2
#>     class        parameter   mean median  lower upper
#>  diseased interaction[A:B]  1.506  1.508  1.083 1.913
#>  diseased interaction[A:C]  0.516  0.513  0.101 0.939
#>  diseased interaction[B:C]  0.541  0.542  0.273 0.810
#>   healthy interaction[A:B]  0.689  0.691  0.507 0.865
#>   healthy interaction[A:C] -0.052 -0.048 -0.378 0.239
#>   healthy interaction[B:C] -0.044 -0.043 -0.415 0.304
#> 
#> interaction[j:k]: log odds ratio between tests j and k among the subjects
#>   negative on the other tests (with order 2, whatever the other tests);
#>   exp() gives the odds ratio.
par_re
#> Dependence parameters: random effects model, Gauss-Hermite quadrature with 32 nodes
#>     class               parameter  mean median lower upper
#>  diseased              loading[A] 0.965  0.907 0.525 1.768
#>  diseased              loading[B] 1.055  0.978 0.603 1.992
#>  diseased              loading[C] 0.318  0.318 0.178 0.470
#>  diseased latent_correlation[A:B] 0.463  0.464 0.339 0.576
#>  diseased latent_correlation[A:C] 0.204  0.202 0.096 0.329
#>  diseased latent_correlation[B:C] 0.210  0.209 0.115 0.305
#>   healthy              loading[A] 0.659  0.502 0.216 1.890
#>   healthy              loading[B] 0.660  0.509 0.215 1.885
#>   healthy              loading[C] 0.041  0.033 0.002 0.121
#>   healthy latent_correlation[A:B] 0.203  0.203 0.149 0.259
#>   healthy latent_correlation[A:C] 0.020  0.015 0.001 0.065
#>   healthy latent_correlation[B:C] 0.020  0.014 0.001 0.067
#> 
#> loading[k]: weight of the latent variable shared by the tests on test k
#>   (probit scale); 0 means that test k is independent of the others.
#> latent_correlation[j:k]: correlation between the continuous latent variables
#>   of tests j and k, before they are reduced to 0/1 results.
```

These scales differ from the pairwise summaries above:

- In
  [`model = loglinear(interaction_order = 2)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
  as the printed legend summarizes, each `interaction[j:k]` parameter is
  a *conditional* log odds ratio between two tests given the remaining
  test and disease status, so [`exp()`](https://rdrr.io/r/base/Log.html)
  converts it to the corresponding conditional odds ratio. Among the
  diseased, `interaction[A:B]` is 1.506 (conditional odds ratio 4.51),
  smaller than the marginal pairwise odds ratio 5.280 from `or_sat`
  because both `A` and `B` also associate positively with `C` (0.516 and
  0.541). Among the healthy, `interaction[A:B]` is 0.689 while
  `interaction[A:C]` (-0.052) and `interaction[B:C]` (-0.044) lie near
  zero.
- In
  [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
  `measure = "parameters"` reports the loadings and the *latent*
  correlations b_j b_k / \sqrt{(1 + b_j^2)(1 + b_k^2)} between the
  underlying continuous variables ([Dendukuri and Joseph
  2001](#ref-dendukuri2001)). Here the estimated loadings (0.965, 1.055,
  0.318 diseased; 0.659, 0.660, 0.041 healthy) and latent correlations
  (`A:B` 0.463, `A:C` 0.204, `B:C` 0.210 diseased; `A:B` 0.203, `A:C`
  0.020, `B:C` 0.020 healthy) are close to the simulated values for
  `A:B` (0.50 among the diseased, 0.20 among the healthy) and for the
  healthy pairs with `C` (0), and somewhat lower for the diseased pairs
  with `C` (0.32). Notice that latent correlations are substantially
  larger than the corresponding binary correlations (0.463 vs. 0.233 for
  diseased `A:B`), because reducing continuous latent variables to 0/1
  test outcomes attenuates correlation. Calling
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
  `"parameters"` result displays each parameter’s posterior mean and
  credible interval against a vertical line at zero.

To check whether pairwise associations depend on the third test, we can
fit a third-order log-linear model (`interaction_order = 3`) and inspect
its parameters:

``` r

fit3_ll3 <- update(fit3_sat, model = loglinear(interaction_order = 3))
par_ll3 <- test_dependence(fit = fit3_ll3, measure = "parameters")
par_ll3
#> Dependence parameters: log-linear model of order 3
#>     class          parameter   mean median  lower upper
#>  diseased   interaction[A:B]  1.203  1.206  0.447 1.924
#>  diseased   interaction[A:C]  0.218  0.219 -0.542 0.927
#>  diseased   interaction[B:C]  0.168  0.166 -0.582 0.917
#>  diseased interaction[A:B:C]  0.404  0.406 -0.353 1.192
#>   healthy   interaction[A:B]  0.701  0.700  0.511 0.884
#>   healthy   interaction[A:C] -0.028 -0.025 -0.358 0.294
#>   healthy   interaction[B:C] -0.010 -0.004 -0.425 0.355
#>   healthy interaction[A:B:C] -0.155 -0.158 -0.954 0.609
#> 
#> interaction[j:k]: log odds ratio between tests j and k among the subjects
#>   negative on the other tests (with order 2, whatever the other tests);
#>   exp() gives the odds ratio.
#> interaction[j:k:l]: change in the log odds ratio between any two of the three
#>   tests when the third is positive (and so on for higher orders).
```

With `interaction_order = 3`, each pairwise term `interaction[j:k]` is
the log odds ratio between tests j and k when the third test is
negative, whereas when the third test is positive the log odds ratio is
`interaction[j:k] + interaction[j:k:l]` (and symmetrically across all
pairs). For instance, among the diseased, the log odds ratio between `A`
and `B` is 1.203 when `C` is negative and 1.607 when `C` is positive.
The three-way interaction `interaction[A:B:C]` therefore measures how
much a pairwise association shifts when the third test turns positive; a
value of `0` means pairwise associations are constant regardless of the
third test, which is the assumption made by `interaction_order = 2`. In
`par_ll3`, the 95% credible intervals for `interaction[A:B:C]` include
`0` in both classes (0.404, 95% interval -0.353 to 1.192 among the
diseased; -0.155, 95% interval -0.954 to 0.609 among the healthy),
giving no evidence of three-way interaction. Note also that with K = 3
tests,
[`model = loglinear(interaction_order = 3)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
leaves the joint distribution of the three tests unrestricted within
each class, matching
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
while expressing that unrestricted dependence on the log-linear
interaction scale.

Because
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
and
[`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
have no test-dependence parameters, `measure = "parameters"` raises an
error for them under
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html).
With
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
([Section 9](#imperfect)), the reference standard enters pairwise tables
as an additional test (`reference:A`, `reference:B`, and so on), and the
`identified` column is `FALSE` in every row—matching
[`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html)
and
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.html).
Calling
[`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.html)
on `fit3_ref_imp`
([`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
with
[`reference = imperfect(dependence = "none")`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
from [Structured models with an imperfect
reference](#structured-imperfect)) illustrates this:

``` r

dep_ref_imp <- test_dependence(fit = fit3_ref_imp)
dep_ref_imp
#> Conditional dependence between tests (correlation): log-linear model of order 1
#>     class        pair     measure mean median lower upper identified
#>  diseased         A:B correlation    0      0     0     0      FALSE
#>  diseased         A:C correlation    0      0     0     0      FALSE
#>  diseased         B:C correlation    0      0     0     0      FALSE
#>  diseased reference:A correlation    0      0     0     0      FALSE
#>  diseased reference:B correlation    0      0     0     0      FALSE
#>  diseased reference:C correlation    0      0     0     0      FALSE
#>   healthy         A:B correlation    0      0     0     0      FALSE
#>   healthy         A:C correlation    0      0     0     0      FALSE
#>   healthy         B:C correlation    0      0     0     0      FALSE
#>   healthy reference:A correlation    0      0     0     0      FALSE
#>   healthy reference:B correlation    0      0     0     0      FALSE
#>   healthy reference:C correlation    0      0     0     0      FALSE
#> Note: Zero by assumption of the model (conditional independence of the tests; a reference standard whose accuracy is the same in every profile): A:B, A:C, B:C, reference:A, reference:B, reference:C.
```

In `fit3_ref_imp`, every pair is fixed at `0` by assumption—the test
pairs (`A:B`, `A:C`, `B:C`) by conditional independence and the
reference pairs (`reference:A`, `reference:B`, `reference:C`) by
constant reference accuracy across profiles (`dependence = "none"`, the
same assumption made when reference accuracy is passed as fixed
values)—as recorded in the printed note, and `identified` is `FALSE`
throughout.

When
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
allows dependence between the reference standard and the tests, the
`reference` pairs are estimated instead. We inspect `fit_dep` from
[Section
9](#imperfect)—[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
with
[`reference = imperfect(dependence = "test", dependence_prior = prior_normal(mean = 0, sd = 0.5))`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
fitted to the two-test study `d_ref`—both on the correlation and on the
odds-ratio scale:

``` r

dep_dep <- test_dependence(fit = fit_dep)
dep_dep
#> Conditional dependence between tests (correlation): saturated model, transparent parametrization
#>     class        pair     measure   mean median  lower upper identified
#>  diseased         A:B correlation  0.092  0.113 -0.212 0.392      FALSE
#>  diseased reference:A correlation  0.021  0.018 -0.036 0.091      FALSE
#>  diseased reference:B correlation  0.023  0.022 -0.047 0.098      FALSE
#>   healthy         A:B correlation  0.008  0.013 -0.069 0.082      FALSE
#>   healthy reference:A correlation -0.008 -0.008 -0.032 0.025      FALSE
#>   healthy reference:B correlation -0.006 -0.006 -0.025 0.020      FALSE
or_dep <- test_dependence(fit = fit_dep, measure = "odds_ratio")
or_dep
#> Conditional dependence between tests (odds_ratio): saturated model, transparent parametrization
#>     class        pair    measure  mean median lower upper identified
#>  diseased         A:B odds_ratio 2.084  1.837 0.011 6.092      FALSE
#>  diseased reference:A odds_ratio 1.448  1.295 0.622 3.164      FALSE
#>  diseased reference:B odds_ratio 1.442  1.303 0.595 3.069      FALSE
#>   healthy         A:B odds_ratio 1.154  1.193 0.025 2.382      FALSE
#>   healthy reference:A odds_ratio 0.813  0.753 0.321 1.627      FALSE
#>   healthy reference:B odds_ratio 0.816  0.765 0.321 1.638      FALSE
```

All pairs (`A:B`, `reference:A`, `reference:B`) are estimated rather
than fixed by assumption, with `identified = FALSE` in every row. Both
correlations and odds ratios carry wide intervals spanning independence
(`0` for correlations, `1` for odds ratios): among the diseased,
`reference:A` and `reference:B` have mean correlations 0.021 (-0.036 to
0.091) and 0.023 (-0.047 to 0.098) and mean odds ratios 1.448 (0.622 to
3.164) and 1.442 (0.595 to 3.069), while among the healthy they average
-0.008 and -0.006 (odds ratios 0.813 and 0.816). Plotting `dep_dep`
shows how the reference standard enters the matrix:

``` r

plot(dep_dep)
```

![](baysesp_files/figure-html/s10-dependence-reference-plot-1.png)

In both panels, `reference` appears as the last column alongside `B`,
with faint shading and credible intervals crossing zero for every pair
(none of the tiles are gray “assumed”, because neither `A:B` nor the
reference pairs are fixed by assumption).

Even under
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
`measure = "parameters"` returns the reference-dependence parameters on
their native scale: `reference_dependence[k]` (\gamma\_{d,k}) when
`dependence = "test"`, as in `fit_dep`, and `reference_heterogeneity`
(\tau_d) when `dependence = "profile"`, as in `fit_prof` from [Section
9](#imperfect), each defined by the legend printed underneath the table
(complementing
[`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.html)):

``` r

par_dep <- test_dependence(fit = fit_dep, measure = "parameters")
par_dep
#> Dependence parameters: saturated model, transparent parametrization
#>     class               parameter   mean median  lower upper
#>  diseased reference_dependence[A]  0.259  0.238 -0.480 1.092
#>  diseased reference_dependence[B]  0.253  0.241 -0.546 1.073
#>   healthy reference_dependence[A] -0.291 -0.284 -1.133 0.492
#>   healthy reference_dependence[B] -0.288 -0.269 -1.140 0.499
#> 
#> reference_dependence[k]: log odds ratio between the reference standard and
#>   test k; exp() gives the odds ratio.
par_prof <- test_dependence(fit = fit_prof, measure = "parameters")
par_prof
#> Dependence parameters: saturated model, transparent parametrization
#>     class               parameter  mean median lower upper
#>  diseased reference_heterogeneity 0.379  0.314 0.017 1.087
#>   healthy reference_heterogeneity 0.388  0.324 0.015 1.100
#> 
#> reference_heterogeneity: standard deviation across profiles of the logit of
#>   the reference sensitivity (diseased) or specificity (healthy).
```

Comparing these numbers with how `d_ref` was generated shows what
[`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.html)
can and cannot tell when the reference standard is imperfect. In
[Section 9](#imperfect-partial), `d_ref` was simulated with constant
reference accuracy (`reference_sensitivity = 0.95` and
`reference_specificity = 0.98` in every profile) and conditionally
independent tests, so the true conditional dependence between the
reference standard and each test is zero. In
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
neither the log odds ratios \gamma\_{d,k} (`reference_dependence[k]`)
nor the profile standard deviations \tau_d (`reference_heterogeneity`)
are identified: the data carry no information about them, so their
posteriors reflect almost entirely the priors
(`dependence_prior = prior_normal(mean = 0, sd = 0.5)` in `fit_dep`;
`heterogeneity_prior = prior_normal(mean = 0, sd = 0.5)` truncated to
positive values in `fit_prof`, yielding posterior means 0.379, interval
0.017 to 1.087, among the diseased and 0.388, interval 0.015 to 1.100,
among the healthy) together with the model’s constraints. In `par_dep`,
`reference_dependence[A]` and `reference_dependence[B]` average 0.259
(-0.480 to 1.092) and 0.253 (-0.546 to 1.073) among the diseased, versus
-0.291 (-1.133 to 0.492) and -0.288 (-1.140 to 0.499) among the
healthy—a shift mirrored in `dep_dep` and `or_dep`. This difference is
not a signal in the data—every 95% credible interval includes `0`—but an
effect of the constraint \gamma\_{1,k} \ge \gamma\_{0,k} that ensures
\mathrm{Se}\_R + \mathrm{Sp}\_R \> 1 in every profile, pulling diseased
\gamma\_{1,k} toward positive values and healthy \gamma\_{0,k} toward
negative values relative to the zero-centered prior. Under
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html),
these quantities therefore serve to show what the model assumes and how
uncertainty about reference dependence propagates through the fit,
rather than estimating that dependence from the data; structured models
([`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html))
can supply some information through their assumed test-dependence
structure, with the same fragility to misspecification discussed in
[Structured models with an imperfect reference](#structured-imperfect).

[Section 11](#comparison) shows how to compare fitted models on
predictive accuracy and how to match models and tools to the study
design.

## 11. Comparing models and choosing an analysis

### Predictive accuracy and posterior predictive checks

When several models are fitted to the same study,
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html)
evaluates how well each one predicts the observed data. Every model
assigns probabilities to the cells of the observed table—for each
profile, the counts of verified subjects with a positive and with a
negative reference result (`positive` and `negative`; with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
the verified diseased and healthy), and of `unverified` subjects (when
verification is partial). Predictive performance is measured by the
*expected log predictive density* (elpd) of a new subject, estimated by
leave-one-out cross-validation: each subject is predicted from all the
others, and the log predictive probabilities are summed ([Vehtari et al.
2017](#ref-vehtari2017)), with higher values indicating better
predictions. For
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html),
or with fixed values of the reference accuracy
([`reference = imperfect(sensitivity = , specificity = )`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)),
leave-one-out is computed in closed form; for
[`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
and
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
with priors on the reference accuracy (`sensitivity_prior` and
`specificity_prior`), it is estimated by Pareto smoothed importance
sampling ([Vehtari et al. 2024](#ref-vehtari2024)), refitting exactly
for any cell where the importance-sampling estimate is unreliable. The
widely applicable information criterion (WAIC) ([Watanabe
2010](#ref-watanabe2010)) is reported alongside as a second estimate.
Each model is also evaluated with *posterior predictive checks* ([Gelman
et al. 1996](#ref-gelman1996)): replicated tables of the same size are
simulated from the posterior draws and compared with the observed
counts.

Alongside the four MAR fits to `d3` from [Section
10](#fitting-structured), we use
[`update()`](https://giovannitinervia9.github.io/baysesp/reference/update.baysesp_fit.html)
on `fit3_ll2` to fit a log-linear model of order 2 where verification
may depend on the disease
([`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)),
reusing the data, backend, and sampling settings:

``` r

fit3_ll2_mnar <- update(
  fit3_ll2,
  model = loglinear(
    interaction_order = 2,
    verification = mnar(),
    reference = perfect()
  )
)
```

Now we compare all five fits to `d3` with
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html)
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
#>  order_2_mnar   -18141.29 144.25     -2.45    1.39 20.29
#>  saturated      -18142.39 144.22     -3.55    1.19 21.97
#>  independence   -18188.08 144.72    -49.24   10.95 14.04
#> 
#> Reliability of the estimates and fit to the data
#> 
#>  model          loo_method high_k elpd_waic p_waic ppc_pvalue
#>  random_effects psis            0 -18138.82  17.90       0.62
#>  order_2        psis            0 -18140.24  19.66       0.56
#>  order_2_mnar   psis            0 -18141.27  20.27       0.52
#>  saturated      exact           - -18142.40  21.98       0.48
#>  independence   psis            0 -18188.06  14.03       0.00
#> 
#> elpd_diff: difference from the first model, with standard error se_diff.
#> high_k: cells with Pareto k > 0.7 (- for exact leave-one-out, which has no k).
#> ppc_pvalue: posterior predictive p-value of the chi-square discrepancy
#> between observed and expected counts.
```

In this call,
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html)
takes the following arguments:

- `saturated`, `independence`, `order_2`, `order_2_mnar`,
  `random_effects`: the fitted models to compare, all fitted to the same
  data; the argument names label the rows of the output;
- `refit`: if `TRUE` (the default), refits any model whose leave-one-out
  is estimated by PSIS
  ([`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
  [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
  and
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  with priors on the reference accuracy) for any cell whose
  importance-sampling estimate is unreliable (Pareto k \> 0.7); if
  `FALSE`, only warns;
- `verified_prior`: prior on the probability that a subject with a given
  profile is verified, shared across all models where verification
  separates from test accuracy (default uniform). Under partial
  verification, the observed table includes verification status so that
  models with
  [`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
  and
  [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
  can be compared on the same data. Under MAR, this verification
  component does not depend on test accuracy: using one prior for all
  MAR models keeps it identical across them so that it cancels in their
  differences (within the comparison only, it replaces the
  `verified_prior` of
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)).
  Models with
  [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)
  in
  [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
  and
  [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)
  keep their own verification priors (`intercepts_prior` and
  `odds_ratio_prior` in
  [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html)).
  Under complete verification, every subject is verified, there are no
  `unverified` cells (v = 1), and `verified_prior` does not enter the
  comparison;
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
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  with
  [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
  or fixed values
  ([`reference = imperfect(sensitivity = , specificity = )`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)),
  where leave-one-out has a closed form; `"psis"` for
  [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
  [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html),
  and
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  with priors on the reference accuracy (`sensitivity_prior` and
  `specificity_prior`), estimated by Pareto smoothed importance
  sampling; or `"psis, 2 refits"` when two cells were recomputed with
  exact refits;
- `high_k`: number of cells with an unreliable importance-sampling
  estimate (Pareto k \> 0.7). With `refit = TRUE`, those cells are
  refitted so the estimate remains reliable; with `refit = FALSE`, any
  value above 0 produces a warning. For
  [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
  with
  [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
  or fixed reference accuracy
  ([`reference = imperfect(sensitivity = , specificity = )`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)),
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
first (`elpd_loo` -18138.84). Both `order_2` (`elpd_diff` -1.43,
`se_diff` 1.20) and `order_2_mnar` (-2.45, `se_diff` 1.39) predict
essentially as well. `saturated` is 3.55 lower (`se_diff` 1.19), more
than twice `se_diff`: it reproduces the table just as well but uses more
parameters (`p_loo` 21.97 versus 17.92), and here the extra parameters
cost some predictive accuracy. The difference is still small on the
scale of `elpd_loo` (a few units over 10000 subjects), so it reflects
the parsimony of the structured models rather than misfit of
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html).
`independence` is clearly worse, trailing by 49.24 (`se_diff` 10.95).
Across the models estimated by PSIS, `high_k` is 0 so no refits were
needed, `elpd_waic` agrees closely with `elpd_loo` for all five models,
and `ppc_pvalue` lies between 0.48 and 0.62 for four models but drops to
0.00 for `independence`: conditional independence fails to reproduce the
observed table. Allowing verification to depend on the disease
(`order_2_mnar`) does not improve predictions, though this does not
confirm MAR because in structured models the verification odds ratio is
driven by the assumed dependence structure rather than directly by the
data.

To see which cells `independence` misses, we inspect the `checks` data
frame inside `comparison` (one row per model and cell) and filter for
`p_value < 0.05`:

``` r

checks <- comparison$checks
ind_bad <- checks[checks$model == "independence" & checks$p_value < 0.05, ]
ind_bad
#>           model profile     cell observed  expected lower   upper p_value
#> 25 independence (0,0,0) positive        4   0.67150     0   3.000  0.0045
#> 35 independence (1,1,0) negative      149  87.50500    68 109.000  0.0000
#> 37 independence (0,0,1) positive       34  13.16975     6  22.000  0.0000
#> 40 independence (1,0,1) positive      150 185.22225   151 222.025  0.0480
#> 43 independence (0,1,1) positive       44  65.30150    46  87.000  0.0330
```

Each row reports the `observed` count, the `expected` count under the
model, the 95% interval of replicated counts (`lower` and `upper`), and
the two-sided cell `p_value`. Here 5 cells fall outside their intervals.
The largest discrepancies are in `(1,1,0)` `negative` (verified
healthy)—149 observed against 87.5 expected (68 to 109), because `A` and
`B` err together among healthy subjects—and `(0,0,1)` `positive`
(verified diseased)—34 observed against 13.2 expected (6 to 22). In
`(0,0,0)` `positive`, 4 observed subjects also exceed what conditional
independence allows (0 to 3): when tests are dependent, a diseased
subject missed by one test is more likely to be missed by the others
too.

Calling
[`plot(comparison)`](https://giovannitinervia9.github.io/baysesp/reference/plot.model_comparison.html)
displays these posterior predictive checks graphically, showing each
cell’s observed count (orange) alongside the 95% interval of replicated
counts (blue):

``` r

plot(comparison)
```

![](baysesp_files/figure-html/s11-plot-compare-1.png)

Counts are plotted on a square-root scale so both small and large cells
remain readable, and each model label repeats its `ppc_pvalue`. For
`random_effects`, `order_2`, `order_2_mnar`, and `saturated`, every
orange point lies inside its blue interval; for `independence`, several
points fall outside in the cells listed above.

### What the comparison cannot tell

Because
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html)
evaluates only the observed cells, it cannot separate models that assign
identical probabilities to the observed data. Two
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
fits on `d3_never` that differ only in `unverified_prevalence_prior` (or
only in
[`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html)
versus
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html),
or in their own `verified_prior`) predict the observed table
identically. We use
[`update()`](https://giovannitinervia9.github.io/baysesp/reference/update.baysesp_fit.html)
on `fit3n_sat` to fit a second saturated model with a higher prior on
`(0,0,0)` (`mean = 0.1`, `upper = 0.2`) and compare it with `fit3n_sat`:

``` r

fit3n_sat_high <- update(
  fit3n_sat,
  model = saturated(
    unverified_prevalence_prior = elicit_beta(mean = 0.1, upper = 0.2)
  )
)
```

``` r

set.seed(1)
cmp_never <- compare_models(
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
cmp_never
#> Expected log predictive density of a new subject (leave-one-out)
#> 
#>  model       elpd_loo se_loo elpd_diff se_diff p_loo
#>  low_prior  -16167.90 148.65      0.00    0.00 19.99
#>  high_prior -16167.90 148.65      0.00    0.00 19.93
#> 
#> Reliability of the estimates and fit to the data
#> 
#>  model      loo_method high_k elpd_waic p_waic ppc_pvalue
#>  low_prior  exact           - -16167.98  20.06       0.50
#>  high_prior exact           - -16168.01  20.03       0.49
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

The same limitation applies to the reference standard in
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html):
its accuracy is *not identified*. Two
[`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html)
fits that differ only in
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
versus
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)—as
long as the assumed reference accuracy or priors remain compatible with
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html)—assign
nearly the same probability to the observed counts, so
[`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html)
cannot distinguish them either. Only a reference accuracy that excludes
the proportions of positive reference results observed in the data
alters the fit to the observed table.

By contrast, in structured models
([`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
and
[`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html)),
the assumed dependence among tests links the reference results to the
test profiles. Comparing the two
[`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html)
fits to `d3_ref` from [Section 10](#structured-imperfect)—one with
[`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html)
and one with
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)—illustrates
this:

``` r

set.seed(1)
cmp_ref <- compare_models(
  perfect = fit3_ref_perf,
  imperfect = fit3_ref_imp
)
cmp_ref
#> Expected log predictive density of a new subject (leave-one-out)
#> 
#>  model     elpd_loo se_loo elpd_diff se_diff p_loo
#>  imperfect -8625.72  96.26      0.00    0.00  8.91
#>  perfect   -8909.40 101.16   -283.68   28.04  6.91
#> 
#> Reliability of the estimates and fit to the data
#> 
#>  model     loo_method high_k elpd_waic p_waic ppc_pvalue
#>  imperfect psis            0  -8625.71   8.90       0.32
#>  perfect   psis            0  -8909.39   6.90       0.00
#> 
#> elpd_diff: difference from the first model, with standard error se_diff.
#> high_k: cells with Pareto k > 0.7 (- for exact leave-one-out, which has no k).
#> ppc_pvalue: posterior predictive p-value of the chi-square discrepancy
#> between observed and expected counts.
```

Because `d3_ref` has complete verification, there are no `unverified`
cells and `verified_prior` does not enter the comparison. Here
`imperfect` achieves a higher `elpd_loo` (-8625.72, `ppc_pvalue` 0.32),
whereas `perfect` has `elpd_diff` -283.68 (`se_diff` 28.04, `ppc_pvalue`
0.00): under the conditional-independence structure assumed by
[`model = loglinear(interaction_order = 1)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html),
the model with
[`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html)
fits the observed table far better. However, this distinction depends on
the assumed test-dependence structure, not on the data alone: if the
dependence structure among the tests were misspecified, the comparison
could favor the wrong reference assumption ([Albert and Dodd
2004](#ref-albert2004), [2008](#ref-albert2008)).

For quantities that are *not identified*, use
[`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html),
[`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html),
and
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html)
([Section 7](#never-verified), [Section 8](#mnar), and [Section
9](#imperfect)). For the same reason, strong predictive accuracy on the
observed cells does not confirm what a structured model implies about
never-verified profiles, about `odds_ratio` under
[`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html),
or about an imperfect reference standard.

### Matching models and tools to the study

The table below summarizes what each model assumes and which
post-estimation tools address each study setting:

| Study setting | Models and what they assume | Post-estimation tools |
|----|----|----|
| Complete verification, perfect reference ([Section 3](#complete-verification)) | [`model = saturated(verification = mar(), reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html) makes no assumption on test dependence; [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html) and [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html) with [`verification = mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.html) and [`reference = perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.html) assume a dependence structure among tests. Verification probabilities are fixed at 1. | [`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html), [`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html), [`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.html), [`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html) |
| Partial verification (MAR), every profile verified ([Section 3](#fitting), [Section 10](#structured)) | [`model = saturated(verification = mar(), reference = perfect())`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html) assumes MAR and makes no assumption on test dependence, so all test accuracies are *identified*; [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html) and [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html) additionally assume a test-dependence structure. | [`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.html), [`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html), [`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.html), [`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html), [`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.html) |
| Never-verified profiles ([Section 7](#never-verified), [Section 10](#structured)) | [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html) makes no assumption on test dependence and requires an explicit `unverified_prevalence_prior` because disease prevalence in never-verified profiles is *not identified*; [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html) and [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html) extrapolate to never-verified profiles from the assumed test-dependence structure. | [`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html) (*identified* ratios and orderings), [`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html), [`sensitivity_analysis(unverified_priors = )`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html), [`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.html) |
| Verification depending on disease ([Section 8](#mnar), [Section 10](#structured)) | [`verification = mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.html) with an elicited `odds_ratio_prior` (and `by_profile = TRUE` when the odds ratio varies by profile). In [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html), `odds_ratio` is *not identified*; in [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html) and [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html), estimates of `odds_ratio` rely on the assumed test-dependence structure. | [`sensitivity_analysis(odds_ratios = )`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html), [`accuracy_bounds(odds_ratio = )`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html), [`accuracy_ratios(odds_ratio = )`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html) |
| Imperfect reference standard ([Section 9](#imperfect), [Section 10](#structured-imperfect)) | [`reference = imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.html) with fixed `sensitivity` and `specificity` or elicited `sensitivity_prior` and `specificity_prior`, and `dependence = "none"`, `"test"` (with `dependence_prior`), or `"profile"` (with `heterogeneity_prior`). In [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html), reference accuracy is *not identified*; in [`model = loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html) and [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html), the assumed test dependence acts as a latent-class structure. | [`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.html), [`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.html) (for `"test"` and `"profile"`), [`sensitivity_analysis(reference = )`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.html), [`accuracy_bounds(reference_sensitivity = , reference_specificity = )`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.html), [`accuracy_ratios(reference_sensitivity = , reference_specificity = )`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.html) |
| Combined decision rules ([Section 6](#rules), [Section 10](#structured)) | Models that do not assume conditional independence: [`model = saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.html), [`model = loglinear(interaction_order = 2)`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.html) or higher, or [`model = random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.html). | [`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.html) with [`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.html), [`all_positive()`](https://giovannitinervia9.github.io/baysesp/reference/all_positive.html), [`min_positive()`](https://giovannitinervia9.github.io/baysesp/reference/min_positive.html), or [`test_rule()`](https://giovannitinervia9.github.io/baysesp/reference/test_rule.html), and [`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.html) |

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

Lu, Ying, Nandini Dendukuri, Ian Schiller, and Lawrence Joseph. 2010. “A
Bayesian Approach to Simultaneously Adjusting for Verification and
Reference Standard Bias in Diagnostic Test Studies.” *Statistics in
Medicine* 29 (24): 2532–43. <https://doi.org/10.1002/sim.4018>.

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
