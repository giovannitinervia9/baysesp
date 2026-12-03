# Changelog

## baysesp 0.1.0

First release.

- [`baysesp_data()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp_data.md)
  prepares individual or aggregated data on one or more binary tests,
  the result of the reference standard and, optionally, the verification
  status (a missing reference result means not verified);
  [`simulate_study()`](https://giovannitinervia9.github.io/baysesp/reference/simulate_study.md)
  simulates partially verified studies with known accuracy of the tests
  and of the reference standard.
- [`baysesp()`](https://giovannitinervia9.github.io/baysesp/reference/baysesp.md)
  fits the models in Stan, with the precompiled
  [rstan](https://mc-stan.org/rstan/) models by default or with
  [cmdstanr](https://mc-stan.org/cmdstanr/)
  ([`compile_models()`](https://giovannitinervia9.github.io/baysesp/reference/compile_models.md));
  [`update()`](https://rdrr.io/r/stats/update.html) refits with other
  settings.
- Three models:
  [`saturated()`](https://giovannitinervia9.github.io/baysesp/reference/saturated.md)
  makes no assumption on the dependence between tests and separates
  identified and non-identified parameters;
  [`loglinear()`](https://giovannitinervia9.github.io/baysesp/reference/loglinear.md)
  and
  [`random_effects()`](https://giovannitinervia9.github.io/baysesp/reference/random_effects.md)
  assume a structure for the conditional dependence between tests.
- Verification at random
  ([`mar()`](https://giovannitinervia9.github.io/baysesp/reference/mar.md))
  or depending on the disease
  ([`mnar()`](https://giovannitinervia9.github.io/baysesp/reference/mnar.md));
  complete verification is recognised from the data.
- Reference standard without errors
  ([`perfect()`](https://giovannitinervia9.github.io/baysesp/reference/perfect.md),
  the default) or with errors
  ([`imperfect()`](https://giovannitinervia9.github.io/baysesp/reference/imperfect.md)),
  in all three models: known sensitivity and specificity, or priors on
  them, the same in every profile, depending on each test
  (`dependence = "test"`) or varying across profiles with a hierarchical
  prior (`dependence = "profile"`).
  [`reference_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/reference_bounds.md)
  gives the values of the reference accuracy compatible with the data,
  [`reference_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/reference_accuracy.md)
  its values by profile, and `sensitivity_analysis(reference = )` with
  [`reference_grid()`](https://giovannitinervia9.github.io/baysesp/reference/reference_grid.md)
  and
  [`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md)
  show how the results change with it.
- Priors:
  [`prior_beta()`](https://giovannitinervia9.github.io/baysesp/reference/prior_beta.md),
  [`elicit_beta()`](https://giovannitinervia9.github.io/baysesp/reference/elicit_beta.md)
  (from a mean and a plausible upper or lower value),
  [`prior_normal()`](https://giovannitinervia9.github.io/baysesp/reference/prior_normal.md),
  [`prior_student()`](https://giovannitinervia9.github.io/baysesp/reference/prior_student.md)
  and
  [`prior_dirichlet()`](https://giovannitinervia9.github.io/baysesp/reference/prior_dirichlet.md);
  profiles that are never verified require an explicit prior.
- Accuracy of single tests and of combination rules
  ([`any_positive()`](https://giovannitinervia9.github.io/baysesp/reference/any_positive.md),
  [`all_positive()`](https://giovannitinervia9.github.io/baysesp/reference/all_positive.md),
  [`min_positive()`](https://giovannitinervia9.github.io/baysesp/reference/min_positive.md))
  with
  [`test_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/test_accuracy.md)
  and
  [`rule_accuracy()`](https://giovannitinervia9.github.io/baysesp/reference/rule_accuracy.md);
  comparisons between tests with
  [`compare_tests()`](https://giovannitinervia9.github.io/baysesp/reference/compare_tests.md)
  and
  [`accuracy_ratios()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_ratios.md).
- [`test_dependence()`](https://giovannitinervia9.github.io/baysesp/reference/test_dependence.md)
  reports the dependence between the tests given the disease status
  (correlation, covariance or odds ratio of each pair, the same for
  every model, with the reference standard as one more test when it is
  imperfect) or the dependence parameters of the model.
- Quantities that the data cannot identify:
  [`sensitivity_analysis()`](https://giovannitinervia9.github.io/baysesp/reference/sensitivity_analysis.md)
  over priors and odds ratios of verification,
  [`accuracy_bounds()`](https://giovannitinervia9.github.io/baysesp/reference/accuracy_bounds.md),
  and
  [`prior_posterior()`](https://giovannitinervia9.github.io/baysesp/reference/prior_posterior.md)
  to compare priors and posteriors.
- [`compare_models()`](https://giovannitinervia9.github.io/baysesp/reference/compare_models.md)
  compares fitted models by leave-one-out cross-validation and posterior
  predictive checks.
