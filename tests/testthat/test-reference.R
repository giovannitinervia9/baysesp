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
  r <- imperfect(sensitivity = 0.9, specificity = 0.98)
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
  expect_error(imperfect(sensitivity = 0.9), "no default")
  expect_error(imperfect(sensitivity_prior = b), "no default")
  expect_error(imperfect(sensitivity = 0.9, specificity = 0.9, sensitivity_prior = b),
               "not both")
  expect_error(imperfect(sensitivity = 1.1, specificity = 0.9), "in (0, 1]", fixed = TRUE)
  expect_silent(imperfect(sensitivity = 0.9, specificity = 1))
  expect_error(imperfect(sensitivity = c(0.9, 0.8), specificity = 0.9), "single number")
  expect_error(imperfect(sensitivity = 0.4, specificity = 0.6), "greater than 1")
  expect_error(imperfect(sensitivity = 0.9, specificity = 0.9, dependence = "test"),
               "dependence = \"none\"")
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
  expect_error(saturated(reference = "perfect"), "reference")
})

test_that("reference_data() codes the reference standard for Stan", {
  d <- baysesp_data(data.frame(T1 = c(0, 1), R = c(0, 1)), "T1", "R") |> suppressMessages()
  expect_identical(model_data(saturated(), d)[c("reference", "sens_value", "spec_value")],
                   list(reference = 0L, sens_value = 1, spec_value = 1))
  m <- saturated(reference = imperfect(sensitivity = 0.9, specificity = 0.98))
  expect_identical(model_data(m, d)[c("reference", "sens_value", "spec_value")],
                   list(reference = 1L, sens_value = 0.9, spec_value = 0.98))
})
