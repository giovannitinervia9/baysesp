# Perfect reference standard

`perfect()` is the assumption that the reference standard has no errors:
its result \\R\\ on a verified subject is the disease status \\D\\. The
function has no arguments.

## Usage

``` r
perfect()
```

## Value

An object of class `perfect`.

## Details

With \\R\\ the result of the reference standard and \\D\\ the disease
status, the assumption is \\P(R = D) = 1\\: the sensitivity and the
specificity of the reference standard are both 1. The verified subjects
with a positive reference result are then diseased and those with a
negative result are healthy, so the counts \\n\_{t,1}\\ and \\n\_{t,0}\\
of verified positive and negative subjects with profile \\t\\ are counts
of diseased and healthy subjects.

When the reference standard can misclassify, treating it as perfect
biases the accuracy of the tests (Joseph et al., 1995; Umemneku Chikere
et al., 2019).

## References

Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of
disease prevalence and the parameters of diagnostic tests in the absence
of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272.
[doi:10.1093/oxfordjournals.aje.a117428](https://doi.org/10.1093/oxfordjournals.aje.a117428)

Umemneku Chikere, C. M., Wilson, K., Graziadio, S., Vale, L. and Allen,
A. J. (2019). Diagnostic test evaluation methodology: A systematic
review of methods employed to evaluate diagnostic tests in the absence
of gold standard – An update. *PLOS ONE*, 14(10), e0223832.
[doi:10.1371/journal.pone.0223832](https://doi.org/10.1371/journal.pone.0223832)

## See also

[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md),
[reference_standard](https://giovannitinervia9.github.io/baysesp/reference/reference_standard.md)

## Examples

``` r
perfect()
#> <perfect> reference standard without errors
```
