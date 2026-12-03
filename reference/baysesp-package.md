# Bayesian Diagnostic Accuracy under Partial Verification and Imperfect Reference

`{baysesp}` estimates the sensitivity, specificity and predictive values
of one or more binary diagnostic tests performed on the same subjects,
when the reference standard is applied only to a subset of them, when it
can itself misclassify, or both. Verification that depends on the test
results produces verification bias if it is ignored (Begg and Greenes,
1983), and a reference standard treated as perfect attributes its errors
to the tests (Joseph et al., 1995). The package takes a Bayesian
approach, which places priors on the parameters that are not identified
(Buzoianu and Kadane, 2008). The models are computed in Stan (Carpenter
et al., 2017).

## References

Begg, C. B. and Greenes, R. A. (1983). Assessment of diagnostic tests
when disease verification is subject to selection bias. *Biometrics*,
39(1), 207–215. [doi:10.2307/2530820](https://doi.org/10.2307/2530820)

Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias
in diagnostic test evaluation: A Bayesian approach. *Statistics in
Medicine*, 27(13), 2453–2473.
[doi:10.1002/sim.3099](https://doi.org/10.1002/sim.3099)

Carpenter, B., Gelman, A., Hoffman, M. D., Lee, D., Goodrich, B.,
Betancourt, M., Brubaker, M., Guo, J., Li, P. and Riddell, A. (2017).
Stan: A probabilistic programming language. *Journal of Statistical
Software*, 76(1), 1–32.
[doi:10.18637/jss.v076.i01](https://doi.org/10.18637/jss.v076.i01)

Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of
disease prevalence and the parameters of diagnostic tests in the absence
of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272.
[doi:10.1093/oxfordjournals.aje.a117428](https://doi.org/10.1093/oxfordjournals.aje.a117428)

## See also

Useful links:

- <https://github.com/giovannitinervia9/baysesp>

- <https://giovannitinervia9.github.io/baysesp/>

- Report bugs at <https://github.com/giovannitinervia9/baysesp/issues>

## Author

**Maintainer**: Giovanni Tinervia <giovannitinervia9@gmail.com>
([ORCID](https://orcid.org/0009-0000-3928-2998))
