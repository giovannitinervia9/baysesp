# Fit of example_fit() with another model and extra constant draws.
with_model <- function(model, extra = list()) {
  fit <- example_fit()
  if (length(extra)) {
    extra <- do.call(posterior::draws_array, lapply(extra, rep, 4))
    fit@draws <- posterior::bind_draws(fit@draws, extra)
  }
  fit@model <- model
  fit
}

test_that("pair_measure() gives the three measures", {
  # Se_A = 0.9, Se_B = 0.8, P(both positive) = 0.76
  expect_equal(pair_measure(0.9, 0.8, 0.76, "covariance"), 0.04)
  expect_equal(pair_measure(0.9, 0.8, 0.76, "correlation"), 0.04 / sqrt(0.09 * 0.16))
  expect_equal(pair_measure(0.9, 0.8, 0.76, "odds_ratio"), 0.76 * 0.06 / (0.14 * 0.04))
  # independence
  expect_equal(pair_measure(0.9, 0.8, 0.72, "covariance"), 0)
  expect_equal(pair_measure(0.9, 0.8, 0.72, "odds_ratio"), 1)
  expect_identical(pair_measure(0.9, 0.8, 0.76, "odds_ratio", zero = TRUE), 1)
})

test_that("test_dependence() computes the pairs from theta", {
  fit <- example_fit()
  # diseased, A and B: P(A+) = 0.80, P(B+) = 0.72, P(A+, B+) = 0.60
  cov <- test_dependence(fit, measure = "covariance")
  expect_s3_class(cov, "test_dependence")
  expect_identical(nrow(cov), 6L)
  expect_identical(cov$pair[1:3], c("A:B", "A:C", "B:C"))
  expect_identical(unique(cov$class), c("diseased", "healthy"))
  expect_equal(cov$mean[cov$class == "diseased" & cov$pair == "A:B"], 0.60 - 0.80 * 0.72)
  or <- test_dependence(fit, measure = "odds_ratio")
  expect_equal(or$mean[1], 0.60 * 0.08 / (0.20 * 0.12))
  cor <- test_dependence(fit)
  expect_equal(cor$mean[1], 0.024 / sqrt(0.8 * 0.2 * 0.72 * 0.28))
  expect_true(all(cor$identified))
  expect_false(any(test_dependence(example_fit(verified = c(FALSE, rep(TRUE, 7))))$identified))
  expect_output(print(cor), "Conditional dependence between tests \\(correlation\\)")
  expect_s3_class(plot(cor), "ggplot")
})

test_that("pairs that are zero by assumption are kept, with a note", {
  ci <- test_dependence(with_model(loglinear(interaction_order = 1)))
  expect_identical(nrow(ci), 6L)
  expect_true(all(ci$mean == 0 & ci$lower == 0 & ci$upper == 0))
  expect_output(print(ci), "Note: Zero by assumption.*independence")
  expect_identical(test_dependence(with_model(loglinear(interaction_order = 1)),
                                   measure = "odds_ratio")$mean, rep(1, 6))

  known <- test_dependence(with_model(saturated(reference = imperfect(sensitivity_prior = 0.9,
                                                                       specificity_prior = 0.95))))
  ref <- known[grepl("^reference:", known$pair), ]
  expect_identical(ref$pair[1:3], c("reference:A", "reference:B", "reference:C"))
  expect_true(all(ref$mean == 0))
  expect_false(any(known$identified))
  expect_match(attr(known, "note"), "reference:A, reference:B, reference:C")
})

test_that("measure = 'parameters' gives the parameters of each model", {
  expect_error(test_dependence(example_fit(), measure = "parameters"), "no dependence parameters")
  expect_error(test_dependence(with_model(loglinear(interaction_order = 1)), measure = "parameters"),
               "no dependence parameters")

  # random effects: loadings 1 and 1 give a latent correlation of 0.5
  b <- stats::setNames(as.list(c(0.5, 1, 0.5, 1, 0, 0)),
                       paste0("b[", rep(1:2, 3), ",", rep(1:3, each = 2), "]"))
  re <- test_dependence(with_model(random_effects(), b), measure = "parameters")
  expect_equal(re$mean[re$class == "diseased" & re$parameter == "latent_correlation[A:B]"], 0.5)
  expect_equal(re$mean[re$class == "diseased" & re$parameter == "loading[C]"], 0)
  expect_identical(re$class[1], "diseased")
  expect_s3_class(plot(re), "ggplot")

  # log-linear of order 2: the interactions (columns 4 to 6 of the design matrix)
  eta <- c(stats::setNames(as.list(c(0, 0, 0, 2, 0.5, 0.1)), paste0("eta1[", 1:6, "]")),
           stats::setNames(as.list(c(0, 0, 0, 1, 0, 0)), paste0("eta0[", 1:6, "]")))
  ll <- test_dependence(with_model(loglinear(interaction_order = 2), eta), measure = "parameters")
  expect_identical(ll$parameter, rep(paste0("interaction[", c("A:B", "A:C", "B:C"), "]"), 2))
  expect_output(print(ll), "interaction[j:k]: log odds ratio", fixed = TRUE)
  expect_equal(ll$mean, c(2, 0.5, 0.1, 1, 0, 0))
  expect_error(test_dependence(with_model(loglinear(interaction_order = 2)), measure = "parameters"),
               "fit it again")
})
