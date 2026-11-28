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

# Importance sampling: draws of (s1, s0) from the priors as given, weighted by
# prod_t (s1_t - s0_t), the factor that parametrization (a) adds with a uniform
# prior on rho (specification, Proposition 9.9, profile by profile).
weighted_means <- function(s1, s0) {
  w <- apply(s1 - s0, 1, prod)
  w[!is.finite(w) | apply(s1 <= s0, 1, any)] <- 0
  list(s0 = colSums(w * s0) / sum(w), s1 = colSums(w * s1) / sum(w))
}

test_that("level B, prior only: the prior of parametrization (a) with mu1 > mu0, gamma1 >= gamma0", {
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
  e <- weighted_means(s1, s0)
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
  e <- weighted_means(stats::plogis(logit_se), 1 - stats::plogis(logit_sp))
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
