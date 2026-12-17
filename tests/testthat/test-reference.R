test_that("perfect() is the default reference of every model", {
  expect_true(S7::S7_inherits(perfect(), reference_standard))
  expect_error(reference_standard(), "abstract")
  for (m in list(saturated(), loglinear(), random_effects())) {
    expect_true(S7::S7_inherits(m@reference, perfect))
    expect_output(print(m), "reference: +perfect")
  }
  expect_output(print(perfect()), "without errors")
})

test_that("imperfect() accepts fixed values or priors", {
  r <- imperfect(sensitivity_prior = 0.9, specificity_prior = 0.98)
  expect_identical(r@dependence, "none")
  expect_output(print(r), "known accuracy")
  expect_output(print(saturated(reference = r)),
                "imperfect, sensitivity = 0.9, specificity = 0.98")

  r <- imperfect(sensitivity_prior = prior_beta(0.9, 100),
                 specificity_prior = prior_beta(0.98, 200),
                 dependence = "test", dependence_prior = prior_normal(0, 0.5))
  expect_output(print(r), "dependence_prior: +Normal")
  r <- imperfect(sensitivity_prior = prior_beta(0.9, 100),
                 specificity_prior = prior_beta(0.98, 200),
                 dependence = "profile", heterogeneity_prior = prior_normal(0, 0.5))
  expect_output(print(loglinear(reference = r)), "dependence = \"profile\"")
})

test_that("imperfect() rejects incomplete or inconsistent specifications", {
  b <- prior_beta(0.9, 100)
  expect_error(imperfect(), "no default")
  expect_error(imperfect(sensitivity_prior = 0.9), "no default")
  expect_error(imperfect(sensitivity_prior = b), "no default")
  expect_error(imperfect(sensitivity_prior = 1.1, specificity_prior = 0.9), "in (0, 1]", fixed = TRUE)
  expect_silent(imperfect(sensitivity_prior = 0.9, specificity_prior = 1))
  expect_error(imperfect(sensitivity_prior = c(0.9, 0.8), specificity_prior = 0.9), "single number")
  expect_error(imperfect(sensitivity_prior = 0.4, specificity_prior = 0.6), "greater than 1")
  # levels B and C: values on the logit scale, so in (0, 1)
  expect_error(imperfect(sensitivity_prior = 1, specificity_prior = b, dependence = "test",
                         dependence_prior = 0), "in (0, 1)", fixed = TRUE)
  expect_error(imperfect(sensitivity_prior = 0.4, specificity_prior = 0.6, dependence = "test",
                         dependence_prior = 0), "greater than 1")
  expect_error(imperfect(sensitivity_prior = prior_normal(2, 1), specificity_prior = b),
               "sensitivity_prior.*probability")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "full"),
               "should be one of")
  # dependence_prior and heterogeneity_prior: no default (D15), only at their level
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "test"),
               "needs `dependence_prior`.*prior_normal\\(0, 0.5\\)")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile"),
               "needs `heterogeneity_prior`")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b,
                         dependence_prior = prior_normal(0, 0.5)),
               "only with `dependence = \"test\"`")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "test",
                         dependence_prior = b),
               "dependence_prior")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "test",
                         dependence_prior = NA_real_), "single finite number")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile",
                         heterogeneity_prior = -1), ">= 0")
  # correlation_prior: only at level C, a number in (-1, 1) or a prior on a correlation
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, correlation_prior = 0),
               "only with `dependence = \"profile\"`")
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile",
                         heterogeneity_prior = 0.5, correlation_prior = 1), "(-1, 1)", fixed = TRUE)
  expect_error(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile",
                         heterogeneity_prior = 0.5, correlation_prior = prior_normal(0, 1)),
               "correlation_prior")
  expect_error(saturated(reference = "perfect"), "reference")
})

test_that("imperfect() accepts a number or a prior for each parameter", {
  b <- prior_beta(0.9, 100)
  r <- imperfect(sensitivity_prior = b, specificity_prior = 0.98)
  expect_false(known_accuracy(r))
  expect_output(print(r), "specificity_prior: +fixed at 0.98")
  r <- imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95, dependence = "test",
                 dependence_prior = 0.3)
  expect_false(known_accuracy(r))
  r <- imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile",
                 heterogeneity_prior = 0.4)
  expect_identical(r@correlation_prior, 0)
  expect_output(print(r), "correlation_prior: +fixed at 0")
  r <- imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95, dependence = "profile",
                 heterogeneity_prior = 0)
  expect_true(known_accuracy(r))
  expect_identical(reference_level(r), "none")
  r <- imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile",
                 heterogeneity_prior = prior_normal(0, 0.5),
                 correlation_prior = prior_correlation(-0.3, 10))
  expect_output(print(r), "correlation_prior: +Beta on")
})

test_that("prior_correlation() is a Beta on (r + 1)/2", {
  p <- prior_correlation(mean = -0.2, precision = 10)
  expect_equal(c(p@shape1, p@shape2), c(4, 6))
  expect_identical(p@support, "correlation")
  expect_identical(prior_code(p), list(family = 3L, params = c(4, 6, 0)))
  expect_error(prior_correlation(mean = 1), "(-1, 1)", fixed = TRUE)
  expect_error(prior_correlation(precision = 0), "positive")
  expect_output(print(prior_correlation()), "on a correlation")
})

test_that("reference_data() codes the reference standard for Stan", {
  d <- baysesp_data(data.frame(T1 = c(0, 1), R = c(0, 1)), "T1", "R") |> suppressMessages()
  expect_identical(model_data(saturated(), d)[c("reference", "sens_value", "spec_value")],
                   list(reference = 0L, sens_value = 1, spec_value = 1))
  m <- saturated(reference = imperfect(sensitivity_prior = 0.9, specificity_prior = 0.98))
  expect_identical(model_data(m, d)[c("reference", "sens_value", "spec_value")],
                   list(reference = 1L, sens_value = 0.9, spec_value = 0.98))
  # mixed values and priors; family 0 for a fixed dependence or correlation
  m <- saturated(reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
                                       specificity_prior = 0.98))
  expect_identical(model_data(m, d)[c("reference", "sens_fixed", "spec_fixed", "spec_value")],
                   list(reference = 2L, sens_fixed = 0L, spec_fixed = 1L, spec_value = 0.98))
  m <- saturated(reference = imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95,
                                       dependence = "test", dependence_prior = 0.2))
  s <- model_data(m, d)
  expect_identical(s[c("reference", "dependence_family")], list(reference = 3L, dependence_family = 0L))
  expect_identical(s$dependence_params, c(0.2, 0, 0))
  m <- saturated(reference = imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95,
                                       dependence = "profile", heterogeneity_prior = 0.3,
                                       correlation_prior = prior_correlation(-0.5, 4)))
  s <- model_data(m, d)
  expect_identical(s[c("reference", "heterogeneity_family", "correlation_family")],
                   list(reference = 4L, heterogeneity_family = 0L, correlation_family = 3L))
  # heterogeneity 0 is level A
  m <- saturated(reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
                                       specificity_prior = prior_beta(0.95, 50),
                                       dependence = "profile", heterogeneity_prior = 0))
  expect_identical(model_data(m, d)$reference, 2L)
})
