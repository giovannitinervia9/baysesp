# Reference standards

`reference_standard` is the abstract parent class of the assumptions on
the accuracy of the reference standard, the test applied to the verified
subjects. It cannot be instantiated: the concrete assumptions are a
reference without errors and a reference with errors. Each has its own
page.

## Usage

``` r
reference_standard()
```

## See also

[`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.md),
[`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md)

## Examples

``` r
S7::S7_inherits(perfect(), reference_standard)
#> [1] TRUE
```
