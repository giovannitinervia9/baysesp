# Plot the conditional dependence between tests

For the pairwise measures, one matrix of tests per disease status, with
the posterior mean and credible interval in each cell; pairs fixed by
assumption of the model are grey and labelled "assumed". For the
parameters, the posterior mean with its credible interval.

## Usage

``` r
# S3 method for class 'test_dependence'
plot(x, ...)
```

## Arguments

- x:

  Result of
  [`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.md).

- ...:

  Not used.

## Value

A `ggplot` object.
