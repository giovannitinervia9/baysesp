# Study data

Summarizes a study in which `K` binary tests are performed on every
subject and the reference standard is applied only to the verified
subjects (Begg and Greenes, 1983; Baker, 1995). The data are reduced,
without loss of information, to the counts of verified subjects with a
positive and with a negative reference result and of unverified subjects
for each of the `J = 2^K` response profiles.

## Usage

``` r
baysesp_data(data, tests, reference, verified = NULL, counts = NULL)
```

## Arguments

- data:

  A data frame. By default one row per subject; with `counts`, one row
  per combination of test results, verification and reference result.

- tests:

  A character vector with the names of the columns with the test
  results, one per test, all different. No test may be called
  `reference`.

- reference:

  A single string, the name of the column with the result of the
  reference standard (`1` positive, `0` negative). With a reference
  standard without errors it is the disease status. A missing value
  (`NA`) always means that the subject was not verified.

- verified:

  A single string, the name of the column that says whether the subject
  was verified (`1` verified, `0` not), or `NULL` (the default). With
  `NULL`, a subject is verified when its `reference` is not missing, and
  a message reports the number of verified subjects. When the column is
  given, it must not be missing, and a verified subject must have a
  non-missing `reference`; the `reference` of an unverified subject is
  ignored.

- counts:

  A single string, the name of a column with the number of subjects in
  each row (non-negative whole numbers), for data that are already
  aggregated, or `NULL` (the default) for one row per subject.

## Value

An object of class `baysesp_data`.

## Details

Test results, verification and the reference result must be coded as
`0`/`1` or as logical values, with `1` (`TRUE`) meaning a positive test,
a verified subject and a positive reference result.

The object has the properties `@tests`, `@profiles` (a `J x K` matrix of
the response profiles, in binary order: the first row has all tests
negative and the first test varies fastest), `@n_positive`,
`@n_negative` and `@n_unverified` (counts for each profile of verified
subjects with a positive and a negative reference result, and of
unverified subjects), and the read-only `@never_verified` (profiles
without any verified subject) and `@complete_verification` (`TRUE` when
every subject is verified).
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the aggregated table.

## References

Baker, S. G. (1995). Evaluating multiple diagnostic tests with partial
verification. *Biometrics*, 51(1), 330–337.
[doi:10.2307/2533339](https://doi.org/10.2307/2533339)

Begg, C. B. and Greenes, R. A. (1983). Assessment of diagnostic tests
when disease verification is subject to selection bias. *Biometrics*,
39(1), 207–215. [doi:10.2307/2530820](https://doi.org/10.2307/2530820)

## Examples

``` r
d <- simulate_study(n = 1000, prevalence = 0.1,
                    sensitivity = c(A = 0.9, B = 0.8),
                    specificity = c(A = 0.95, B = 0.9),
                    verification_prob = c(0.1, 0.8, 0.8, 1))
baysesp_data(d, tests = c("A", "B"), reference = "reference", verified = "verified")
#> <baysesp_data> 2 tests, 4 profiles, 1000 subjects, 291 verified
#> never-verified profiles: none
#> complete verification: no
#> 
#>  A B positive negative unverified
#>  0 0        0       88        683
#>  1 0       14       30         12
#>  0 1        7       74         14
#>  1 1       72        6          0

# without `verified`: a missing reference result means not verified
baysesp_data(d, tests = c("A", "B"), reference = "reference")
#> verified subjects (reference not NA): 291
#> <baysesp_data> 2 tests, 4 profiles, 1000 subjects, 291 verified
#> never-verified profiles: none
#> complete verification: no
#> 
#>  A B positive negative unverified
#>  0 0        0       88        683
#>  1 0       14       30         12
#>  0 1        7       74         14
#>  1 1       72        6          0

# aggregated data
agg <- data.frame(T1 = c(0, 1, 0, 1, 0, 1),
                  V  = c(1, 1, 1, 1, 0, 0),
                  R  = c(0, 0, 1, 1, NA, NA),
                  n  = c(40, 5, 2, 30, 300, 20))
baysesp_data(agg, tests = "T1", reference = "R", verified = "V", counts = "n")
#> <baysesp_data> 1 test, 2 profiles, 397 subjects, 77 verified
#> never-verified profiles: none
#> complete verification: no
#> 
#>  T1 positive negative unverified
#>   0        2       40        300
#>   1       30        5         20
```
