test_that("baysesp() checks the sampler settings", {
  d <- example_fit()@data
  expect_error(baysesp(d, cores = 0), "`cores`")
  expect_error(baysesp(d, cores = 1.5), "`cores`")
  expect_error(baysesp(d, adapt_delta = 1), "`adapt_delta`")
  expect_error(baysesp(d, adapt_delta = c(0.9, 0.95)), "`adapt_delta`")
  expect_error(baysesp(d, max_treedepth = 0), "`max_treedepth`")
  expect_error(baysesp(d, progress = NA), "`progress`")
})

test_that("init = fit translates the common quantities into each model", {
  fit <- example_fit()                      # constant draws, K = 3, prevalence 0.1
  d <- fit@data
  # log-linear of the largest order: theta_d = softmax(X eta_d) is recovered exactly
  m3 <- loglinear(interaction_order = 3)
  s3 <- model_data(m3, d)
  start <- init_from_fit(fit, m3, d, s3, "loglinear", chains = 2, seed = 1)
  expect_length(start, 2L)
  softmax <- function(x) exp(x) / sum(exp(x))
  expect_equal(softmax(s3$X %*% start[[1]]$eta1)[, 1], example_theta1, tolerance = 1e-8)
  expect_equal(softmax(s3$X %*% start[[1]]$eta0)[, 1], example_theta0, tolerance = 1e-8)
  expect_equal(stats::plogis(start[[1]]$logit_prevalence), 0.1)
  # lower order: a projection, with one parameter per column of X
  s1 <- model_data(loglinear(interaction_order = 1), d)
  expect_length(init_from_fit(fit, loglinear(interaction_order = 1), d, s1, "loglinear",
                              chains = 1, seed = 1)[[1]]$eta1, 3L)
  # random effects: the marginal probits are exact
  re <- random_effects()
  sre <- model_data(re, d)
  r <- init_from_fit(fit, re, d, sre, "random_effects", chains = 1, seed = 1)[[1]]
  expect_equal(stats::pnorm(r$m[2, ]), as.vector(example_theta1 %*% d@profiles))
  expect_identical(dim(r$b_head), c(2L, 3L))
  # saturated: omega and the proportion of diseased in each profile
  ss <- model_data(saturated(), d)
  s <- init_from_fit(fit, saturated(), d, ss, "saturated", chains = 1, seed = 1)[[1]]
  omega <- 0.1 * example_theta1 + 0.9 * example_theta0
  expect_equal(s$omega, omega, tolerance = 1e-5)
  expect_equal(as.vector(stats::plogis(s$logit_phi1)), 0.1 * example_theta1 / omega)
  # MNAR: beta starts at 0, the intercepts of verification from the observed proportions
  v <- verification_start("loglinear", list(n_beta = 1L, mnar = 1L, n1 = c(3L, 0L),
                                            n0 = c(1L, 0L), u = c(4L, 5L)))
  expect_identical(v$beta, as.array(0))
  expect_equal(as.vector(v$alpha), stats::qlogis(4.5 / 9))
  # data must be the same
  other <- example_fit(verified = c(FALSE, rep(TRUE, 7)))
  expect_error(init_from_fit(other, m3, d, s3, "loglinear", chains = 1, seed = 1),
               "same data")
})

test_that("init = fit does not change the random state of R", {
  fit <- example_fit()
  set.seed(5)
  before <- stats::runif(1)
  set.seed(5)
  s <- model_data(saturated(), fit@data)
  init_from_fit(fit, saturated(), fit@data, s, "saturated", chains = 4, seed = 99)
  expect_identical(stats::runif(1), before)
})

test_that("the sampler settings reach the fit (Stan)", {
  skip_on_cran()
  set.seed(1)
  st <- simulate_study(n = 500, prevalence = 0.3, sensitivity = c(A = 0.9, B = 0.8),
                       specificity = c(A = 0.85, B = 0.9), verification_prob = c(0.3, 1, 1, 1))
  d <- suppressMessages(baysesp_data(st, c("A", "B"), "reference"))
  # short runs: only the settings are checked, not the convergence
  fit <- suppressWarnings(baysesp(d, chains = 2, iter_warmup = 200, iter_sampling = 200,
                                  seed = 1, adapt_delta = 0.9, max_treedepth = 8, cores = 1))
  expect_identical(fit@settings$adapt_delta, 0.9)
  expect_identical(fit@settings$max_treedepth, 8)
  expect_equal(fit@stan_fit@stan_args[[1]]$control$adapt_delta, 0.9)
  expect_equal(fit@stan_fit@stan_args[[1]]$control$max_treedepth, 8)
  # progress prints the iterations
  out <- utils::capture.output(suppressMessages(suppressWarnings(baysesp(
    d, chains = 1, iter_warmup = 100, iter_sampling = 100, seed = 1, progress = TRUE,
    cores = 1))))
  expect_true(any(grepl("Iteration", out)))
  # init = fit, with a different model
  ll <- suppressWarnings(update(fit, model = loglinear(interaction_order = 1), init = fit))
  expect_true(S7::S7_inherits(ll, baysesp_fit))
  expect_null(ll@settings$init)
})
