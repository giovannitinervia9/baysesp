# Checks of inst/stan/include/reference.stan and of the saturated model with a
# reference standard of known accuracy. Need Stan, so they do not run on CRAN.

# The prior is on phi1 with any reference standard (validation, design section
# 11.5): with fixed values and no data, phi1 follows positive_prior and rho
# = s0 + (s1 - s0) phi1 lies in (s0, s1).
test_that("saturated(): positive_prior is the prior of phi1 also with an imperfect reference", {
  skip_on_cran()
  d <- baysesp_data(data.frame(T1 = c(0, 1, 0, 1), R = c(1, 1, 0, 0), n = c(5L, 25L, 25L, 5L)),
                    "T1", "R", counts = "n") |> suppressMessages()
  m <- saturated(positive_prior = prior_beta(0.3, 4),
                 reference = imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95))
  sdata <- model_data(m, d)
  sdata$prior_only <- 1L
  fit <- fit_stan(m, d, sdata, "rstan", chains = 2, iter_warmup = 1000, iter_sampling = 4000,
                  seed = 3)
  x <- unclass(posterior::as_draws_matrix(fit@draws))
  # Beta(1.2, 2.8): mean 0.3, sd 0.205; Monte Carlo error about 0.005
  expect_equal(mean(x[, "phi1[1]"]), 0.3, tolerance = 0.03)
  expect_equal(stats::sd(x[, "phi1[1]"]), 0.205, tolerance = 0.03)
  expect_true(all(x[, "rho[1]"] > 0.05 & x[, "rho[1]"] < 0.9))
  expect_equal(x[, "rho[1]"], 0.05 + 0.85 * x[, "phi1[1]"], tolerance = 1e-8)
})

test_that("the saturated model inverts rho with a known reference (Example 9.2)", {
  skip_on_cran()
  # very large counts with the omega and rho of the example; 10% unverified, MAR
  omega <- c(0.70, 0.12, 0.10, 0.08)
  rho <- c(0.05, 0.40, 0.30, 0.85)
  n <- round(2e5 * omega)
  verified <- round(0.9 * n)
  agg <- data.frame(T1 = rep(c(0, 1, 0, 1), 3), T2 = rep(c(0, 0, 1, 1), 3),
                    R = rep(c(1, 0, NA), each = 4),
                    n = c(round(rho * verified), verified - round(rho * verified),
                          n - verified))
  d <- baysesp_data(agg, c("T1", "T2"), "R", counts = "n") |> suppressMessages()
  m <- saturated(reference = imperfect(sensitivity_prior = 0.90, specificity_prior = 0.98))
  fit <- baysesp(d, m, seed = 1, chains = 2, iter_warmup = 500, iter_sampling = 500)

  draws <- posterior::as_draws_matrix(fit@draws)
  phi1 <- colMeans(draws[, paste0("phi1[", 1:4, "]")])
  expect_equal(unname(phi1), (rho - 0.02) / 0.88, tolerance = 0.01)   # 0.034, 0.432, 0.318, 0.943
  # rho is saved and is s0 + (s1 - s0) phi1 in every draw
  expect_equal(unname(draws[, paste0("rho[", 1:4, "]")]),
               unname(0.02 + 0.88 * draws[, paste0("phi1[", 1:4, "]")]))
  expect_equal(mean(draws[, "prevalence"]), sum(omega * (rho - 0.02) / 0.88),
               tolerance = 0.01)
})

test_that("complete verification fixes v = 1 and rejects mnar()", {
  set.seed(7)
  s <- simulate_study(n = 2000, prevalence = 0.3, sensitivity = c(T1 = 0.85, T2 = 0.7),
                      specificity = c(0.9, 0.95), verification_prob = 1)
  d <- baysesp_data(s, c("T1", "T2"), "reference") |> suppressMessages()
  expect_true(d@complete_verification)
  expect_identical(model_data(saturated(), d)$complete, 1L)
  expect_error(model_data(saturated(verification = mnar()), d), "use `verification = mar", fixed = TRUE)
  expect_error(model_data(loglinear(verification = mnar()), d), "use `verification = mar", fixed = TRUE)
  partial <- baysesp_data(transform(s, reference = replace(reference, 1, NA)),
                          c("T1", "T2"), "reference") |> suppressMessages()
  expect_identical(model_data(saturated(), partial)$complete, 0L)

  skip_on_cran()
  # model 0 (perfect reference) and model 2 (known imperfect reference)
  for (r in list(perfect(), imperfect(sensitivity_prior = 0.95, specificity_prior = 0.99))) {
    expect_message(fit <- baysesp(d, saturated(reference = r), seed = 1, chains = 2,
                                  iter_warmup = 500, iter_sampling = 500),
                   "Every subject is verified")
    # omega (3 free values) and logit_phi1 (4): no verification parameters
    expect_identical(rstan::get_num_upars(fit@stan_fit), 7L)
    v <- posterior::as_draws_matrix(posterior::subset_draws(fit@draws, "v"))
    expect_true(all(v == 1))
  }
  # with a perfect reference the sensitivity is the observed proportion
  acc <- test_accuracy(fit = baysesp(d, saturated(), seed = 1, chains = 2, iter_warmup = 500,
                                     iter_sampling = 500) |> suppressMessages())
  sick <- s$disease == 1
  expect_equal(acc$mean[acc$quantity == "Se[T1]"], mean(s$T1[sick]), tolerance = 0.02)
  # structured models need no change: under MAR they have no verification parameters
  expect_message(baysesp(d, loglinear(), seed = 1, chains = 1, iter_warmup = 200,
                         iter_sampling = 200), "Every subject is verified")
})

test_that("level A, prior only: the prior of Se_R and Sp_R is the one given", {
  skip_on_cran()
  # parametrization (b), specification Proposition 9.9: the prior is on phi1,
  # so sampling from the prior gives p(Se) p(Sp) restricted to Se + Sp > 1, and
  # phi1 uniform and independent
  agg <- data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1), R = c(0, 1, 0, 1), n = 10)
  d <- baysesp_data(agg, c("T1", "T2"), "R", counts = "n") |> suppressMessages()
  m <- saturated(positive_prior = prior_beta(0.5, 2),
                 reference = imperfect(sensitivity_prior = prior_beta(0.8, 10),
                                       specificity_prior = prior_beta(0.9, 10)))
  sdata <- model_data(m, d)
  expect_identical(sdata$reference, 2L)
  sdata$prior_only <- 1L
  fit <- fit_stan(m, d, sdata, "rstan", chains = 4, iter_warmup = 1000,
                  iter_sampling = 2000, seed = 3)
  draws <- posterior::as_draws_matrix(fit@draws)

  g <- seq(0.0025, 0.9975, by = 0.005)
  grid <- expand.grid(se = g, sp = g)
  w <- stats::dbeta(grid$se, 8, 2) * stats::dbeta(grid$sp, 9, 1) * (grid$se + grid$sp > 1)
  # about 0.80 and 0.90 (0.861 and 0.932 with the prior on rho)
  expect_lt(abs(mean(draws[, "reference_sensitivity"]) - sum(w * grid$se) / sum(w)), 0.01)
  expect_lt(abs(mean(draws[, "reference_specificity"]) - sum(w * grid$sp) / sum(w)), 0.01)
  phi1 <- draws[, paste0("phi1[", 1:4, "]")]
  expect_lt(max(abs(colMeans(phi1) - 0.5)), 0.02)
  expect_lt(abs(cor(phi1[, 1], draws[, "reference_sensitivity"])), 0.05)
  expect_true(all(draws[, "reference_sensitivity"] + draws[, "reference_specificity"] > 1))
})

test_that("level A, large N: the posterior of Se_R and Sp_R follows Proposition 9.8(ii)", {
  skip_on_cran()
  # data of Example 9.2: identified set Se_R >= 0.85, Sp_R >= 0.95
  omega <- c(0.70, 0.12, 0.10, 0.08)
  rho <- c(0.05, 0.40, 0.30, 0.85)
  n <- round(2e5 * omega)
  agg <- data.frame(T1 = rep(c(0, 1, 0, 1), 2), T2 = rep(c(0, 0, 1, 1), 2),
                    R = rep(c(1, 0), each = 4),
                    n = c(round(rho * n), n - round(rho * n)))
  d <- baysesp_data(agg, c("T1", "T2"), "R", counts = "n") |> suppressMessages()
  m <- saturated(reference = imperfect(sensitivity_prior = prior_beta(0.85, 20),
                                       specificity_prior = prior_beta(0.97, 100)))
  # borderline tail ESS of lp__ with this seed: not what is tested here
  fit <- baysesp(d, m, seed = 2, chains = 4, iter_warmup = 1000, iter_sampling = 1000) |>
    suppressMessages() |> suppressWarnings()
  draws <- posterior::as_draws_matrix(fit@draws)
  se <- draws[, "reference_sensitivity"]
  sp <- draws[, "reference_specificity"]
  # with rho at its true value: the priors, restricted to the identified set
  # Se_R >= 0.85, Sp_R >= 0.95, times prod_t p(phi1_t) / (Se_R + Sp_R - 1)^J with
  # the Jeffreys prior on phi1_t = (rho_t - 1 + Sp_R) / (Se_R + Sp_R - 1)
  grid <- expand.grid(se = seq(0.85005, 0.99995, by = 1e-4), sp = seq(0.95005, 0.99995, by = 1e-4))
  a <- grid$se + grid$sp - 1
  phi <- outer(1 - grid$sp, rho, function(c0, r) r - c0) / a
  w <- stats::dbeta(grid$se, 17, 3) * stats::dbeta(grid$sp, 97, 3) *
    apply(stats::dbeta(phi, 0.5, 0.5), 1, prod) / a^4
  expect_lt(abs(mean(se) - sum(w * grid$se) / sum(w)), 0.01)
  expect_lt(abs(mean(sp) - sum(w * grid$sp) / sum(w)), 0.005)
  expect_lt(mean(se < 0.84), 0.01)
  # rho is identified: its posterior stays at the data
  expect_lt(max(abs(colMeans(draws[, paste0("rho[", 1:4, "]")]) - rho)), 0.005)

  # Example 9.4: identified set Se_R >= 0.85, Sp_R >= 0.95, from the fit with a
  # perfect reference; a fit with an imperfect reference is not accepted (its rho
  # is restricted by the reference accuracy)
  expect_error(reference_bounds(fit), "needs a model fitted with `reference = perfect()`",
               fixed = TRUE)
  fit0 <- baysesp(d, seed = 2, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages()
  b <- reference_bounds(fit0)
  expect_identical(b$quantity, c("min Se[reference]", "min Sp[reference]"))
  expect_equal(b$median, c(0.85, 0.95), tolerance = 0.005)
  expect_true(all(b$identified))
  # the reference accuracy is reported and nothing is identified (D7, D8)
  acc <- test_accuracy(fit)
  expect_identical(tail(acc$quantity, 2), c("Se[reference]", "Sp[reference]"))
  expect_equal(tail(acc$mean, 2), c(mean(se), mean(sp)))
  expect_false(any(acc$identified))
  expect_false(any(compare_tests(fit, "T1", "T2")$identified))
  s <- summary(fit)
  expect_identical(s$reference, "imperfect, priors, dependence = \"none\"")
  expect_true(all(c("imperfect(sensitivity_prior)", "imperfect(specificity_prior)") %in%
                    s$priors$argument))
  expect_null(s$note)
  # prior_posterior(): the prior rows of the reference are the priors given
  # (the prior on phi1 adds no factor to them)
  pp <- prior_posterior(fit, chains = 2, iter_warmup = 500, iter_sampling = 1000, seed = 1) |>
    suppressWarnings()   # short prior fit: only the prior rows of the reference are checked
  prior_se <- pp[pp$quantity == "Se[reference]" & pp$distribution == "prior", ]
  expect_equal(prior_se$mean, 0.85, tolerance = 0.02)
  expect_equal(prior_se$lower, stats::qbeta(0.025, 17, 3), tolerance = 0.05)
})

test_that("known reference accuracy: Example 9.6 at a vertex of the identified set", {
  skip_on_cran()
  omega <- c(0.70, 0.12, 0.10, 0.08)
  rho <- c(0.05, 0.40, 0.30, 0.85)
  n <- round(2e5 * omega)
  agg <- data.frame(T1 = rep(c(0, 1, 0, 1), 2), T2 = rep(c(0, 0, 1, 1), 2),
                    R = rep(c(1, 0), each = 4),
                    n = c(round(rho * n), n - round(rho * n)))
  d <- baysesp_data(agg, c("T1", "T2"), "R", counts = "n") |> suppressMessages()
  # Se_R = 0.85 (smallest compatible) and Sp_R = 0.95 (smallest compatible)
  m <- saturated(reference = imperfect(sensitivity_prior = 0.85, specificity_prior = 0.95))
  fit <- baysesp(d, m, seed = 4, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages()
  acc <- test_accuracy(fit)
  value <- function(q) acc$mean[acc$quantity == q]
  expect_equal(value("Se[T1]"), 0.809, tolerance = 0.01)    # largest over the set
  expect_equal(value("Sp[T1]"), 0.919, tolerance = 0.01)    # largest over the set
  expect_equal(value("Se[T2]"), 0.679, tolerance = 0.01)
  expect_equal(value("prevalence"), (0.181 - 0.05) / 0.80, tolerance = 0.01)
  expect_false(any(acc$identified))
  expect_false("Se[reference]" %in% acc$quantity)   # fixed values: no rows
  expect_output(print(fit), "sensitivity fixed at 0.85 and specificity fixed at 0.95")
  expect_output(print(summary(fit)), "Reference: +imperfect, sensitivity = 0.85")
  expect_match(summary(fit)$note, "depend on these values")
  # ratios (specification, Proposition 10.4), from the fit with a perfect
  # reference: rTPR depends only on Sp_R, rFPR only on Se_R
  expect_error(accuracy_ratios(fit), "needs a model fitted with `reference = perfect()`",
               fixed = TRUE)
  fit0 <- baysesp(d, seed = 4, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages()
  se <- 0.86
  c0 <- 1 - 0.96
  r <- accuracy_ratios(fit0, reference_sensitivity = se, reference_specificity = 0.96)
  expect_equal(r$median,
               c((0.12 * (0.40 - c0) + 0.08 * (0.85 - c0)) / (0.10 * (0.30 - c0) + 0.08 * (0.85 - c0)),
                 (0.12 * (se - 0.40) + 0.08 * (se - 0.85)) / (0.10 * (se - 0.30) + 0.08 * (se - 0.85))),
               tolerance = 0.01)
  r_tpr <- accuracy_ratios(fit0, reference_specificity = 0.96)
  expect_identical(r_tpr$quantity, "TPR[T1] / TPR[T2]")
  # equal up to the draws discarded as incompatible with the given sensitivity
  expect_equal(r_tpr$median, r$median[1], tolerance = 1e-3)
  # only the sensitivity: the ratios of the false positive rates (review P7)
  r_fpr <- accuracy_ratios(fit0, reference_sensitivity = se)
  expect_identical(r_fpr$quantity, "FPR[T1] / FPR[T2]")
  expect_equal(r_fpr$median, r$median[2], tolerance = 1e-3)
  expect_error(accuracy_ratios(fit0, odds_ratio = 2, reference_specificity = 0.96), "both")
  expect_error(accuracy_ratios(fit0, reference_sensitivity = 0.5, reference_specificity = 0.5),
               "greater than 1")
})

test_that("accuracy_ratios() from a fit with a perfect reference, for a given specificity", {
  skip_on_cran()
  omega <- c(0.70, 0.12, 0.10, 0.08)
  rho <- c(0.05, 0.40, 0.30, 0.85)
  n <- round(2e5 * omega)
  agg <- data.frame(T1 = rep(c(0, 1, 0, 1), 2), T2 = rep(c(0, 0, 1, 1), 2),
                    R = rep(c(1, 0), each = 4),
                    n = c(round(rho * n), n - round(rho * n)))
  d <- baysesp_data(agg, c("T1", "T2"), "R", counts = "n") |> suppressMessages()
  fit <- baysesp(d, seed = 5, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages()
  # Sp_R = 1: the ratios of a perfect reference
  expect_equal(accuracy_ratios(fit, reference_specificity = 1)$median,
               accuracy_ratios(fit)$median[1])
  r <- accuracy_ratios(fit, reference_specificity = 0.96)
  expect_equal(r$median, (0.12 * 0.36 + 0.08 * 0.81) / (0.10 * 0.26 + 0.08 * 0.81),
               tolerance = 0.01)
  # Sp_R = 0.95 is at the edge of the identified set: about half the draws drop out
  expect_warning(accuracy_ratios(fit, reference_specificity = 0.95), "not compatible")
})

test_that("sensitivity_analysis(reference =) from a perfect fit matches the direct fit", {
  skip_on_cran()
  set.seed(8)
  s <- simulate_study(n = 4000, prevalence = 0.25, sensitivity = c(T1 = 0.85, T2 = 0.75),
                      specificity = c(0.9, 0.95), verification_prob = c(0.3, 0.9, 0.9, 1),
                      reference_sensitivity = 0.92, reference_specificity = 0.97)
  d <- baysesp_data(s, c("T1", "T2"), "reference") |> suppressMessages()
  priors <- imperfect(sensitivity_prior = prior_beta(0.92, 50),
                      specificity_prior = prior_beta(0.97, 150))
  fixed <- imperfect(sensitivity_prior = 0.92, specificity_prior = 0.97)
  args <- list(data = d, seed = 9, chains = 4, iter_warmup = 1000, iter_sampling = 1000)
  fit1 <- do.call(baysesp, args)
  set.seed(10)
  sa <- sensitivity_analysis(fit1, reference = list(priors, fixed))
  for (i in 1:2) {
    r <- list(priors, fixed)[[i]]
    direct <- do.call(baysesp, c(args, list(model = saturated(reference = r)))) |>
      suppressWarnings()
    acc <- test_accuracy(direct)
    acc <- acc[!startsWith(acc$quantity, "Se[reference]") &
                 !startsWith(acc$quantity, "Sp[reference]"), ]
    by_scenario <- sa[sa$reference == unique(sa$reference)[i], ]
    expect_lt(max(abs(by_scenario$mean - acc$mean)), 0.01)
    expect_lt(max(abs(by_scenario$lower - acc$lower)), 0.02)
  }
})
