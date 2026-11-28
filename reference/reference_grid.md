# Grid of reference standards of known accuracy

Builds the reference standards for every pair of a sensitivity and a
specificity, for a sensitivity analysis over the accuracy of the
reference standard with `sensitivity_analysis(reference = )`.

## Usage

``` r
reference_grid(sensitivity, specificity)
```

## Arguments

- sensitivity, specificity:

  Numeric vectors of values in (0, 1\], the sensitivities and
  specificities of the reference standard. Every pair must have
  `sensitivity + specificity > 1`.

## Value

A list of reference standards, one for each pair, with the sensitivity
varying fastest: `imperfect(sensitivity = , specificity = )`, or
[`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.md)
for the pair (1, 1).

## See also

[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md),
[`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)

## Examples

``` r
reference_grid(sensitivity = c(0.9, 1), specificity = c(0.95, 1))
#> [[1]]
#> <imperfect> reference standard with known accuracy
#>   sensitivity: 0.9
#>   specificity: 0.95
#> 
#> [[2]]
#> <imperfect> reference standard with known accuracy
#>   sensitivity: 1
#>   specificity: 0.95
#> 
#> [[3]]
#> <imperfect> reference standard with known accuracy
#>   sensitivity: 0.9
#>   specificity: 1
#> 
#> [[4]]
#> <perfect> reference standard without errors
#> 
```
