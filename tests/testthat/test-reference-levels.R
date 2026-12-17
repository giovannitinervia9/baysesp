# Levels B and C of the imperfect reference in the saturated model
# (specification, sections 7.6, 12.2 and 13.4). Need Stan.

# Data with K = 2, every profile verified.
levels_data <- function() {
  agg <- data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1), R = c(0, 1, 0, 1), n = 10)
  baysesp_data(agg, c("T1", "T2"), "R", counts = "n") |> suppressMessages()
}
profiles2 <- cbind(c(0, 1, 0, 1), c(0, 0, 1, 1))

# Prior-only fit and the means of s1 and s0 by profile.
prior_only_means <- function(reference) {
  d <- levels_data()
  m <- saturated(positive_prior = prior_beta(0.5, 2), reference = reference)
  sdata <- model_data(m, d)
  sdata$prior_only <- 1L
  fit <- fit_stan(m, d, sdata, "rstan", chains = 4, iter_warmup = 1000,
                  iter_sampling = 2000, seed = 11)
  draws <- posterior::as_draws_matrix(posterior::subset_draws(fit@draws, "reference_positive"))
  list(s0 = unname(colMeans(draws[, paste0("reference_positive[1,", 1:4, "]")])),
       s1 = unname(colMeans(draws[, paste0("reference_positive[2,", 1:4, "]")])),
       fit = fit)
}

# Means of s1 and s0 by profile from draws of the priors as given: the prior
# on phi1 adds no factor to the prior of the reference.
prior_means <- function(s1, s0) list(s0 = colMeans(s0), s1 = colMeans(s1))

test_that("level B, prior only: the priors given with mu1 > mu0, gamma1 >= gamma0", {
  skip_on_cran()
  out <- prior_only_means(imperfect(sensitivity_prior = prior_beta(0.9, 20),
                                    specificity_prior = prior_beta(0.95, 40),
                                    dependence = "test",
                                    dependence_prior = prior_normal(0, 0.5)))
  set.seed(1)
  n <- 4e5
  mu1 <- stats::qlogis(stats::rbeta(n, 18, 2))
  mu0 <- stats::qlogis(1 - stats::rbeta(n, 38, 2))
  g0 <- matrix(stats::rnorm(2 * n, 0, 0.5), n)
  g1 <- matrix(stats::rnorm(2 * n, 0, 0.5), n)
  ok <- mu1 > mu0 & g1[, 1] >= g0[, 1] & g1[, 2] >= g0[, 2]
  s1 <- stats::plogis(mu1 + g1 %*% t(profiles2))[ok, ]
  s0 <- stats::plogis(mu0 + g0 %*% t(profiles2))[ok, ]
  e <- prior_means(s1, s0)
  expect_lt(max(abs(out$s1 - e$s1)), 0.01)
  expect_lt(max(abs(out$s0 - e$s0)), 0.005)
  expect_identical(rstan::get_num_divergent(out$fit@stan_fit), 0L)
})

test_that("level C, prior only: hierarchical prior with the truncation Sp_t > 1 - Se_t", {
  skip_on_cran()
  out <- prior_only_means(imperfect(sensitivity_prior = prior_beta(0.9, 20),
                                    specificity_prior = prior_beta(0.95, 40),
                                    dependence = "profile",
                                    heterogeneity_prior = prior_normal(0, 0.5)))
  set.seed(2)
  n <- 4e5
  m1 <- stats::qlogis(stats::rbeta(n, 18, 2))
  m0 <- stats::qlogis(stats::rbeta(n, 38, 2))
  tau1 <- abs(stats::rnorm(n, 0, 0.5))
  tau0 <- abs(stats::rnorm(n, 0, 0.5))
  logit_se <- m1 + tau1 * matrix(stats::rnorm(4 * n), n)
  # logit Sp ~ N(m0, tau0^2) truncated to (-logit Se, Inf), by inversion
  lo <- stats::pnorm((-logit_se - m0) / tau0)
  logit_sp <- m0 + tau0 * stats::qnorm(lo + (1 - lo) * matrix(stats::runif(4 * n), n))
  e <- prior_means(stats::plogis(logit_se), 1 - stats::plogis(logit_sp))
  expect_lt(max(abs(out$s1 - e$s1)), 0.01)
  expect_lt(max(abs(out$s0 - e$s0)), 0.005)
  expect_true(all(out$s1 > out$s0))
})

test_that("levels B and C fit simulated data and report the accuracy by profile", {
  skip_on_cran()
  set.seed(3)
  s <- simulate_study(n = 3000, prevalence = 0.25, sensitivity = c(T1 = 0.85, T2 = 0.75),
                      specificity = c(0.9, 0.95), verification_prob = c(0.3, 0.9, 0.9, 1),
                      reference_sensitivity = c(0.8, 0.9, 0.9, 0.95),
                      reference_specificity = 0.97)
  d <- baysesp_data(s, c("T1", "T2"), "reference") |> suppressMessages()
  for (dep in c("test", "profile")) {
    r <- imperfect(sensitivity_prior = prior_beta(0.9, 50),
                   specificity_prior = prior_beta(0.97, 150), dependence = dep,
                   dependence_prior = if (dep == "test") prior_normal(0, 0.5),
                   heterogeneity_prior = if (dep == "profile") prior_normal(0, 0.5))
    fit <- baysesp(d, saturated(reference = r), seed = 4, chains = 2, iter_warmup = 500,
                   iter_sampling = 500) |> suppressWarnings()
    ra <- reference_accuracy(fit)
    expect_identical(ra$quantity[1:2], c("Se[reference](0,0)", "Sp[reference](0,0)"))
    expect_identical(nrow(ra), 8L)
    expect_false(any(ra$identified))
    expect_true(all(c("Se[reference]", "Sp[reference]") %in% test_accuracy(fit)$quantity))
    v <- posterior::variables(fit@draws)
    expect_true(if (dep == "test") "reference_dependence[2,2]" %in% v else
      "reference_heterogeneity[2]" %in% v)
    expect_error(reference_bounds(fit), "reference = perfect()", fixed = TRUE)
    expect_error(accuracy_bounds(fit), "reference = perfect()", fixed = TRUE)
    expect_error(accuracy_ratios(fit, reference_specificity = 0.95), "reference = perfect()",
                 fixed = TRUE)
    expect_lt(rstan::get_num_divergent(fit@stan_fit), 10L)
    # (R4) in every profile and draw, and the marginal accuracy of the reference
    # is the average of s_{d,t} over the profiles (review P29)
    m <- unclass(posterior::as_draws_matrix(fit@draws))
    s1 <- m[, paste0("reference_positive[2,", 1:4, "]")]
    s0 <- m[, paste0("reference_positive[1,", 1:4, "]")]
    expect_true(all(s1 > s0))
    expect_equal(unname(m[, "reference_sensitivity"]),
                 unname(rowSums(m[, paste0("theta_diseased[", 1:4, "]")] * s1)), tolerance = 1e-6)
    expect_equal(unname(m[, "reference_specificity"]),
                 unname(1 - rowSums(m[, paste0("theta_healthy[", 1:4, "]")] * s0)), tolerance = 1e-6)
    rhat <- posterior::summarise_draws(posterior::subset_draws(
      fit@draws, c("prevalence", "reference_sensitivity", "reference_specificity")),
      rhat = posterior::rhat)$rhat
    expect_lt(max(rhat), 1.05)
    # the true sensitivity of T1 is within the 95% credible interval
    acc <- test_accuracy(fit)
    row <- acc[acc$quantity == "Se[T1]", ]
    expect_true(row$lower <= 0.85 && 0.85 <= row$upper)
  }
  # level A: reference_accuracy() points to test_accuracy()
  fit_a <- baysesp(d, saturated(reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
                                                      specificity_prior = prior_beta(0.97, 150))),
                   seed = 4, chains = 1, iter_warmup = 200, iter_sampling = 200) |>
    suppressWarnings()
  expect_error(reference_accuracy(fit_a), "see test_accuracy")
})

# Fixed values in place of priors, at every level, and the correlation r of
# level C.

test_that("level A, prior only: a fixed specificity with a prior on the sensitivity", {
  skip_on_cran()
  d <- levels_data()
  m <- saturated(positive_prior = prior_beta(0.5, 2),
                 reference = imperfect(sensitivity_prior = prior_beta(0.5, 4),
                                       specificity_prior = 0.6))
  sdata <- model_data(m, d)
  sdata$prior_only <- 1L
  fit <- fit_stan(m, d, sdata, "rstan", chains = 4, iter_warmup = 1000,
                  iter_sampling = 2000, seed = 11)
  draws <- posterior::as_draws_matrix(fit@draws)
  expect_true(all(abs(draws[, "reference_specificity"] - 0.6) < 1e-12))
  # Se ~ Beta(2, 2) truncated to Se > 1 - Sp = 0.4
  set.seed(5)
  se <- stats::rbeta(4e5, 2, 2)
  expect_lt(abs(mean(draws[, "reference_sensitivity"]) - mean(se[se > 0.4])), 0.01)
  expect_true(all(draws[, "reference_sensitivity"] > 0.4))
})

test_that("level B, prior only: fixed sensitivity and dependence, prior on the specificity", {
  skip_on_cran()
  out <- prior_only_means(imperfect(sensitivity_prior = 0.9,
                                    specificity_prior = prior_beta(0.6, 10),
                                    dependence = "test", dependence_prior = 0.3))
  m <- posterior::as_draws_matrix(out$fit@draws)
  s1 <- stats::plogis(stats::qlogis(0.9) + 0.3 * rowSums(profiles2))
  for (j in 1:4) expect_true(all(abs(m[, paste0("reference_positive[2,", j, "]")] - s1[j]) < 1e-12))
  expect_true(all(abs(m[, "reference_dependence[1,2]"] - 0.3) < 1e-12))
  # mu0 = logit(1 - Sp), Sp ~ Beta(6, 4) truncated to mu0 < mu1, i.e. Sp > 0.1
  set.seed(6)
  sp <- stats::rbeta(4e5, 6, 4)
  sp <- sp[sp > 0.1]
  s0 <- stats::plogis(outer(stats::qlogis(1 - sp), 0.3 * rowSums(profiles2), "+"))
  expect_lt(max(abs(out$s0 - colMeans(s0))), 0.01)
  # a fixed value on the wrong side of the constraint is an error
  expect_error(imperfect(sensitivity_prior = 0.3, specificity_prior = 0.6, dependence = "test",
                         dependence_prior = 0), "greater than 1")
})

test_that("level B with every parameter fixed: known accuracy by profile", {
  skip_on_cran()
  out <- prior_only_means(imperfect(sensitivity_prior = 0.85, specificity_prior = 0.9,
                                    dependence = "test", dependence_prior = 0.5))
  expect_equal(out$s1, stats::plogis(stats::qlogis(0.85) + 0.5 * rowSums(profiles2)))
  expect_equal(out$s0, stats::plogis(stats::qlogis(0.1) + 0.5 * rowSums(profiles2)))
})

# logit Se_t ~ N(m1, tau1^2); given it, logit Sp_t from the conditional normal
# of the bivariate normal with correlation r, truncated to Sp_t > 1 - Se_t
level_c_draws <- function(n, m1, m0, tau1, tau0, r) {
  z <- matrix(stats::rnorm(4 * n), n)
  logit_se <- m1 + tau1 * z
  mc <- m0 + r * tau0 * z
  sc <- tau0 * sqrt(1 - r^2)
  lo <- stats::pnorm((-logit_se - mc) / sc)
  logit_sp <- mc + sc * stats::qnorm(lo + (1 - lo) * matrix(stats::runif(4 * n), n))
  list(s1 = stats::plogis(logit_se), s0 = 1 - stats::plogis(logit_sp))
}

test_that("level C, prior only: fixed locations, heterogeneity and correlation", {
  skip_on_cran()
  out <- prior_only_means(imperfect(sensitivity_prior = 0.7, specificity_prior = 0.6,
                                    dependence = "profile", heterogeneity_prior = 1,
                                    correlation_prior = -0.6))
  m <- posterior::as_draws_matrix(out$fit@draws)
  expect_true(all(abs(m[, "reference_correlation[1]"] + 0.6) < 1e-12))
  expect_true(all(abs(m[, "reference_heterogeneity[1]"] - 1) < 1e-12))
  set.seed(7)
  e <- level_c_draws(4e5, stats::qlogis(0.7), stats::qlogis(0.6), 1, 1, -0.6)
  expect_lt(max(abs(out$s1 - colMeans(e$s1))), 0.01)
  expect_lt(max(abs(out$s0 - colMeans(e$s0))), 0.01)
  expect_true(all(m[, paste0("reference_positive[2,", 1:4, "]")] >
                    m[, paste0("reference_positive[1,", 1:4, "]")]))
})

test_that("level C, prior only: the prior on r is returned as given", {
  skip_on_cran()
  out <- prior_only_means(imperfect(sensitivity_prior = prior_beta(0.9, 20),
                                    specificity_prior = prior_beta(0.95, 40),
                                    dependence = "profile",
                                    heterogeneity_prior = prior_normal(0, 0.5),
                                    correlation_prior = prior_correlation(-0.3, 10)))
  r <- posterior::as_draws_matrix(out$fit@draws)[, "reference_correlation[1]"]
  # (r + 1)/2 ~ Beta(3.5, 6.5): mean 0.35, sd about 0.144
  expect_lt(abs(mean((r + 1) / 2) - 0.35), 0.02)
  expect_lt(abs(stats::sd((r + 1) / 2) - sqrt(0.35 * 0.65 / 11)), 0.02)
  # test_dependence() shows r in one row for both classes, with its legend
  par <- test_dependence(out$fit, measure = "parameters")
  expect_identical(par$class[par$parameter == "reference_correlation"], "both")
  expect_output(print(par), "reference_correlation: correlation across profiles")
  expect_identical(rstan::get_num_divergent(out$fit@stan_fit), 0L)
})

test_that("level C: r fixed at 0 is the limit of r fixed near 0", {
  skip_on_cran()
  d <- levels_data()
  lp <- function(r, upars) {
    m <- saturated(reference = imperfect(sensitivity_prior = prior_beta(0.9, 20),
                                         specificity_prior = prior_beta(0.95, 40),
                                         dependence = "profile",
                                         heterogeneity_prior = prior_normal(0, 0.5),
                                         correlation_prior = r))
    fit <- fit_stan(m, d, model_data(m, d), "rstan", chains = 1, iter_warmup = 20,
                    iter_sampling = 5, seed = 1) |> suppressWarnings()
    if (is.null(upars)) return(rstan::get_num_upars(fit@stan_fit))
    lapply(upars, function(u) rstan::log_prob(fit@stan_fit, u, gradient = TRUE))
  }
  set.seed(8)
  upars <- replicate(5, stats::rnorm(lp(0, NULL), 0, 0.5), simplify = FALSE)
  a <- lp(0, upars)
  b <- lp(1e-9, upars)
  for (i in seq_along(upars)) {
    expect_equal(as.numeric(a[[i]]), as.numeric(b[[i]]), tolerance = 1e-7)
    expect_equal(attr(a[[i]], "gradient"), attr(b[[i]], "gradient"), tolerance = 1e-6)
  }
})

test_that("fixed values work in the structured models", {
  skip_on_cran()
  set.seed(9)
  s <- simulate_study(n = 1500, prevalence = 0.3, sensitivity = c(T1 = 0.85, T2 = 0.75),
                      specificity = c(0.9, 0.95), verification_prob = c(0.3, 0.9, 0.9, 1),
                      reference_sensitivity = 0.9, reference_specificity = 0.97)
  d <- baysesp_data(s, c("T1", "T2"), "reference") |> suppressMessages()
  refs <- list(
    imperfect(sensitivity_prior = prior_beta(0.9, 50), specificity_prior = 0.97),
    imperfect(sensitivity_prior = 0.9, specificity_prior = prior_beta(0.97, 100),
              dependence = "test", dependence_prior = 0),
    imperfect(sensitivity_prior = prior_beta(0.9, 50), specificity_prior = 0.97,
              dependence = "profile", heterogeneity_prior = 0.3,
              correlation_prior = prior_correlation(-0.3, 10)))
  for (r in refs) for (model in list(loglinear(reference = r), random_effects(reference = r))) {
    fit <- baysesp(d, model, seed = 2, chains = 2, iter_warmup = 300, iter_sampling = 300) |>
      suppressWarnings()
    acc <- test_accuracy(fit)
    row <- acc[acc$quantity == "Se[T1]", ]
    expect_true(row$lower <= 0.85 && 0.85 <= row$upper)
    expect_lt(rstan::get_num_divergent(fit@stan_fit), 10L)
  }
})
