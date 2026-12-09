# baysesp 0.1.0

First release.

* `baysesp_data()` prepares individual or aggregated data on one or more binary
  tests, the result of the reference standard and, optionally, the verification
  status (a missing reference result means not verified); `simulate_study()`
  simulates partially verified studies with known accuracy of the tests and of
  the reference standard.
* `baysesp()` fits the models in Stan, with the precompiled `{rstan}` models by
  default or with `{cmdstanr}` (`compile_models()`); `update()` refits with
  other settings. The sampler is tuned with the same arguments for both
  backends: `cores`, `adapt_delta`, `max_treedepth`, `init` (which also accepts
  another fit of the same data, whose posterior draws become the initial
  values of the new model) and `progress`.
* Three models: `saturated()` makes no assumption on the dependence between
  tests and separates identified and non-identified parameters;
  `loglinear()` and `random_effects()` assume a structure for the conditional
  dependence between tests.
* Verification at random (`mar()`) or depending on the disease (`mnar()`);
  complete verification is recognised from the data.
* Reference standard without errors (`perfect()`, the default) or with errors
  (`imperfect()`), in all three models: known sensitivity and specificity, or
  priors on them, the same in every profile, depending on each test
  (`dependence = "test"`) or varying across profiles with a hierarchical prior
  (`dependence = "profile"`). `reference_bounds()` gives the values of the
  reference accuracy compatible with the data, `reference_accuracy()` its
  values by profile, and `sensitivity_analysis(reference = )` with
  `reference_grid()` and `accuracy_bounds()` show how the results change with
  it.
* Priors: `prior_beta()`, `elicit_beta()` (from a mean and a plausible upper
  or lower value), `prior_normal()`, `prior_student()` and `prior_dirichlet()`;
  profiles that are never verified require an explicit prior.
* Accuracy of single tests and of combination rules (`any_positive()`,
  `all_positive()`, `min_positive()`) with `test_accuracy()` and
  `rule_accuracy()`; comparisons between tests with `compare_tests()` and
  `accuracy_ratios()`.
* `test_dependence()` reports the dependence between the tests given the
  disease status (correlation, covariance or odds ratio of each pair, the same
  for every model, with the reference standard as one more test when it is
  imperfect) or the dependence parameters of the model.
* Quantities that the data cannot identify: `sensitivity_analysis()` over
  priors and odds ratios of verification, `accuracy_bounds()`, and
  `prior_posterior()` to compare priors and posteriors.
* `compare_models()` compares fitted models by leave-one-out cross-validation
  and posterior predictive checks.
