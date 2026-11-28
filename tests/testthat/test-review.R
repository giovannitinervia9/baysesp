# Regression tests for the problems found by the adversarial review of the
# imperfect reference (revisione_avversariale/2026-11-28_reference in the
# project repository). Each test names the problem it covers.

test_that("P1, P2: initial values have array dimensions and satisfy (R4)", {
  r <- imperfect(sensitivity_prior = prior_beta(0.2, 5), specificity_prior = prior_beta(0.2, 5),
                 dependence = "test", dependence_prior = prior_normal(0, 0.5))
  init <- reference_init(r, K = 1, J = 2)
  expect_identical(dim(init$gamma0), 1L)
  expect_gt(init$mu1, init$mu0)                       # mu1 > mu0 although Se + Sp = 0.4
  a <- reference_init(imperfect(sensitivity_prior = prior_beta(0.5, 2),
                                specificity_prior = prior_beta(0.5, 2)), K = 2, J = 4)
  expect_gt(a$se_ref + a$sp_ref, 1)
  c_level <- reference_init(imperfect(sensitivity_prior = prior_beta(0.2, 5),
                                      specificity_prior = prior_beta(0.2, 5),
                                      dependence = "profile",
                                      heterogeneity_prior = prior_normal(0, 0.5)), K = 2, J = 4)
  expect_gt(c_level$m1 + c_level$m0, 0)
  expect_identical(dim(c_level$z), 4L)
})

test_that("P4, P5: truncated marginal likelihoods stay finite", {
  # mass of Beta(2, 900) far below the interval [0.05, 0.9]
  direct <- log(stats::pbeta(0.9, 2, 900) - stats::pbeta(0.05, 2, 900))
  expect_identical(direct, -Inf)
  expect_true(is.finite(log_beta_interval(0.05, 0.9, 2, 900)))
  expect_equal(log_beta_interval(0.2, 0.6, 3, 4),
               log(stats::pbeta(0.6, 3, 4) - stats::pbeta(0.2, 3, 4)))
  # logit prior with the unconstrained mode far outside the range
  expect_true(is.finite(log_marginal(prior_normal(0, 1.5), 0, 3500, c(0.2, 0.85))))
  expect_true(is.finite(log_marginal(prior_beta(0.5, 1), 1, 800, c(0.05, 0.9))))
})

test_that("P8: with complete verification there are no unverified cells and v = 1", {
  d <- baysesp_data(data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1), R = c(0, 1, 0, 1)),
                    c("T1", "T2"), "R") |> suppressMessages()
  expect_false("unverified" %in% model_cells(d)$cell)
  expect_true(all(verified_draws(prior_beta(0.5, 2), d, 5, d@never_verified) == 1))
})

# A saturated fit with constant draws, K = 2 (as in test-reference-bounds.R).
constant_fit2 <- function(omega, v, rho, n = 4) {
  named <- function(x, name) stats::setNames(as.list(x), paste0(name, "[", seq_along(x), "]"))
  verified <- v > 0
  vars <- c(list(prevalence = 0.5), named(omega, "omega"), named(v, "v"),
            named(ifelse(verified, rho, 0), "phi1"),
            if (any(!verified)) named(rep(0.5, sum(!verified)), "q"))
  draws <- do.call(posterior::draws_array, lapply(vars, rep, n))
  # one unverified subject in profile (0,0): verification is partial
  x <- data.frame(T1 = c(0, 1, 0, 1, 0), T2 = c(0, 0, 1, 1, 0),
                  R = c(ifelse(verified, 1, NA), NA))
  d <- baysesp_data(x, c("T1", "T2"), "R") |> suppressMessages()
  baysesp_fit(model = saturated(unverified_prevalence_prior = prior_beta(0.5, 2)),
              data = d, draws = draws, backend = "rstan", stan_fit = NULL)
}

test_that("P13: bounds with a single verified profile, under MNAR", {
  fit <- constant_fit2(c(0.4, 0.2, 0.2, 0.2), c(0, 0, 0, 0.3), c(0, 0, 0, 0.7))
  b <- accuracy_bounds(fit, rules = all_positive(), odds_ratio = c(1, 2),
                       reference_sensitivity = c(0.7, 1), reference_specificity = c(0.3, 1))
  expect_true(all(b$lower_bound >= 0 & b$upper_bound <= 1, na.rm = TRUE))
})

test_that("P15: rules must declare profiles 0/1 and both outcomes", {
  d <- baysesp_data(data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1), R = c(0, 1, 0, 1)),
                    c("T1", "T2"), "R") |> suppressMessages()
  expect_error(rule_matrix(list(test_rule("sum", rowSums)), d), "positive \\(TRUE")
  expect_error(rule_matrix(list(test_rule("none", function(p) rep(FALSE, nrow(p)))), d),
               "every profile negative")
  expect_error(test_rule(c("a", "b"), function(p) p[, 1] == 1), "@name")
})

test_that("P20, P44: empty lists of priors", {
  expect_error(saturated(unverified_prevalence_prior = list()), NA)
  expect_error(loglinear(sensitivity_prior = list()), "sensitivity_prior")
  expect_identical(q_priors(list(prior_beta(), prior_beta()), 0L, "q"), list())
})

test_that("P21, P46, P48: arguments of baysesp_data()", {
  x <- data.frame(T1 = c(0, 1, 0), V = c(1, 1, 0), R = c(0, 1, -1), n = c(1, 2, 3))
  expect_error(baysesp_data(x, "T1", c("R", "V")), "single column name")
  expect_error(baysesp_data(x, "T1", "R", verified = 1), "single column name")
  # the reference of an unverified subject is ignored, whatever its value
  d <- baysesp_data(x, "T1", "R", "V")
  expect_identical(d@n_unverified, c(1L, 0L))
  expect_error(baysesp_data(transform(x, R = c(0, 1, NA), n = c(Inf, 1, 1)), "T1", "R", "V",
                            counts = "n"), "whole numbers")
})

test_that("P34: the warning on equal likelihoods considers the reference", {
  d <- baysesp_data(data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1), R = c(0, 1, 0, 1)),
                    c("T1", "T2"), "R") |> suppressMessages()
  fit <- function(m) baysesp_fit(model = m, data = d, draws = NULL, backend = "rstan",
                                 stan_fit = NULL)
  expect_warning(same_likelihood_warning(
    list(fit(saturated(frequency_prior = prior_dirichlet(1))),
         fit(saturated(frequency_prior = prior_dirichlet(c(1, 1, 1, 1))))), c("a", "b")),
    "same probability")
  expect_no_warning(same_likelihood_warning(
    list(fit(saturated()),
         fit(saturated(reference = imperfect(sensitivity = 0.75, specificity = 0.85)))),
    c("a", "b")))
})

test_that("P35, P36, P37: inputs of sensitivity_analysis() and reference_grid()", {
  fit <- constant_fit2(c(0.4, 0.2, 0.2, 0.2), c(0, 0.9, 0.9, 1), c(0, 0.4, 0.3, 0.85))
  expect_error(sensitivity_analysis(fit, odds_ratios = numeric(0)), "positive finite")
  expect_error(sensitivity_analysis(fit, unverified_priors = list()), "list of priors")
  expect_error(reference_grid(numeric(0), 0.9), "at least one value")
  # every draw incompatible: an error, without the warning before it
  expect_error(expect_no_warning(sensitivity_analysis(
    fit, reference = imperfect(sensitivity = 0.6, specificity = 0.95))), "No posterior draw")
})

test_that("P41, P42, P45, P47: validators", {
  r <- imperfect(sensitivity = 0.9, specificity = 0.95)
  expect_error(r@dependence <- character(0), "must be \"none\"")
  expect_error(loglinear(interaction_order = 1e10), "positive whole number")
  m <- loglinear()
  expect_error(m@interaction_order <- 0L, "interaction_order")
  expect_error(simulate_study(10, 0.5, 0.8, 0.8, 1, reference_sensitivity = 0.1,
                              reference_specificity = 0.9), "greater than 1")
  expect_error(simulate_study(10, 0.5, c(A = 0.9, A = 0.8), c(0.9, 0.9), 1), "distinct")
})

test_that("P10: the beta prior on the logit scale stays finite far in the tails", {
  skip_on_cran()
  skip_if_not(baysesp:::cmdstan_available(), "cmdstanr and CmdStan are not available")
  model_file <- tempfile(fileext = ".stan")
  writeLines(c("functions {", "#include priors.stan", "}",
               "data { vector[4] x; }",
               "generated quantities {",
               "  vector[4] lp;",
               "  for (i in 1:4) lp[i] = prior_lpdf(x[i] | 3, [0.5, 0.5, 0]');",
               "}"), model_file)
  model <- cmdstanr::cmdstan_model(model_file, quiet = TRUE,
    include_paths = system.file("stan", "include", package = "baysesp"))
  x <- c(-800, -2, 1, 40)
  fit <- model$sample(data = list(x = x), fixed_param = TRUE, chains = 1,
                      iter_sampling = 1, refresh = 0, show_messages = FALSE)
  lp <- as.numeric(fit$draws("lp"))
  expect_true(all(is.finite(lp)))
  # where inv_logit does not saturate, the beta density with its Jacobian
  p <- stats::plogis(x[2:3])
  expect_equal(lp[2:3], stats::dbeta(p, 0.5, 0.5, log = TRUE) + log(p) + log(1 - p),
               tolerance = 1e-8)
})

test_that("P18: the prior of the reference accuracy is truncated to Se + Sp > 1", {
  # uniform priors: the marginal of Se_R under Se_R + Sp_R > 1 is Beta(2, 1)
  expect_equal(truncated_summary(prior_beta(0.5, 2), prior_beta(0.5, 2), 0.95),
               c(2 / 3, sqrt(0.5), sqrt(0.025), sqrt(0.975)), tolerance = 1e-6)
})

# log_prob and its gradient of saturated.stan at given constrained values.
log_prob_at <- function(reference, values) {
  d <- baysesp_data(data.frame(t1 = c(0, 1, 0, 1), V = 1, R = c(1, 1, 0, 0),
                               n = c(5L, 25L, 25L, 5L)),
                    tests = "t1", reference = "R", verified = "V", counts = "n")
  sdata <- model_data(saturated(reference = reference), d) |> suppressMessages()
  sf <- suppressMessages(suppressWarnings(rstan::sampling(stanmodels$saturated,
                                                          data = sdata, chains = 0)))
  pars <- utils::modifyList(rstan::constrain_pars(sf, rep(0, rstan::get_num_upars(sf))),
                            c(list(omega = c(0.5, 0.5), logit_phi1 = c(0, 0)), values))
  u <- rstan::unconstrain_pars(sf, pars)
  list(lp = rstan::log_prob(sf, u, adjust_transform = TRUE),
       grad = rstan::grad_log_prob(sf, u, adjust_transform = TRUE))
}

test_that("P11: level C stays finite when the truncation point is far in the tail", {
  skip_on_cran()
  r <- imperfect(sensitivity_prior = prior_beta(0.85, 10), specificity_prior = prior_beta(0.85, 10),
                 dependence = "profile", heterogeneity_prior = prior_normal(0, 0.5))
  # l = (-logit Se_1 - m0) / tau0 = 10 and 40
  for (z1 in c(-4, -10)) {
    out <- log_prob_at(r, list(m1 = as.array(1), m0 = as.array(1), tau1 = as.array(1),
                               tau0 = as.array(0.2), z = c(z1, 0), u_sp = c(0.5, 0.5)))
    expect_true(is.finite(out$lp))
    expect_true(all(is.finite(out$grad)))
  }
})

test_that("P12: level B stays finite when s1 and s0 both round to 1", {
  skip_on_cran()
  r <- imperfect(sensitivity_prior = prior_beta(0.9, 20), specificity_prior = prior_beta(0.9, 20),
                 dependence = "test", dependence_prior = prior_normal(0, 1))
  # logits 20 and 21 (profile 0), 37 and 39 (profile 1): inv_logit rounds to 1
  out <- log_prob_at(r, list(mu0 = as.array(20), mu1 = as.array(21), gamma0 = as.array(17),
                             gamma1 = as.array(18)))
  expect_true(is.finite(out$lp))
  expect_true(all(is.finite(out$grad)))
})

test_that("accuracy_bounds() accepts c(0, 1) for every compatible value", {
  expect_identical(reference_range(c(0, 1), "x", c(1, 1)), c(0, 1))
  expect_error(reference_range(0, "x", c(1, 1)), "(0, 1]", fixed = TRUE)
  expect_error(reference_range(c(0.9, 0.8), "x", c(1, 1)), "interval")
})

test_that("P32: accuracy_ratios() under MNAR with a given reference accuracy", {
  fit <- constant_fit2(c(0.4, 0.2, 0.2, 0.2), c(0.5, 0.6, 0.5, 0.9), c(0.05, 0.4, 0.3, 0.85))
  r <- accuracy_ratios(fit, odds_ratio = 2, reference_sensitivity = 0.95,
                       reference_specificity = 0.97)
  # by hand: phi1 from rho, then psi under MNAR with beta = log 2
  rho <- c(0.05, 0.4, 0.3, 0.85)
  v <- c(0.5, 0.6, 0.5, 0.9)
  omega <- c(0.4, 0.2, 0.2, 0.2)
  phi1 <- (rho - 0.03) / (0.95 + 0.97 - 1)
  psi <- v * phi1 + (1 - v) * stats::plogis(stats::qlogis(phi1) - log(2))
  tpr <- c(sum(omega[c(2, 4)] * psi[c(2, 4)]), sum(omega[c(3, 4)] * psi[c(3, 4)]))
  fpr <- c(sum(omega[c(2, 4)] * (1 - psi[c(2, 4)])), sum(omega[c(3, 4)] * (1 - psi[c(3, 4)])))
  expect_equal(r$median, c(tpr[1] / tpr[2], fpr[1] / fpr[2]), tolerance = 1e-8)
})

test_that("P32: the reference fields of the Stan data", {
  d <- baysesp_data(data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1), R = c(0, 1, 0, 1)),
                    c("T1", "T2"), "R") |> suppressMessages()
  fields <- c("reference", "sens_value", "spec_value", "sens_params", "spec_params", "K",
              "profiles", "dependence_family", "dependence_params", "heterogeneity_family",
              "heterogeneity_params")
  b <- prior_beta(0.9, 50)
  cases <- list(
    list(perfect(), 0L), list(imperfect(sensitivity = 0.9, specificity = 1), 1L),
    list(imperfect(sensitivity_prior = b, specificity_prior = b), 2L),
    list(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "test",
                   dependence_prior = prior_student(3, 0, 1)), 3L),
    list(imperfect(sensitivity_prior = b, specificity_prior = b, dependence = "profile",
                   heterogeneity_prior = prior_normal(0, 0.5)), 4L))
  for (m in list(saturated, loglinear, random_effects)) {
    for (x in cases) {
      sdata <- model_data(m(reference = x[[1]]), d)
      expect_true(all(fields %in% names(sdata)))
      expect_identical(sdata$reference, x[[2]])
      expect_identical(dim(sdata$profiles), c(4L, 2L))
    }
  }
  sdata <- model_data(saturated(reference = cases[[4]][[1]]), d)
  expect_identical(sdata$dependence_family, 2L)
  expect_equal(sdata$sens_params, c(45, 5, 0))
})

test_that("P32: more than 90% of the draws discarded gives a warning", {
  fit <- constant_fit2(c(0.4, 0.2, 0.2, 0.2), c(0.5, 0.9, 0.9, 1), c(0.05, 0.4, 0.3, 0.85),
                       n = 4000)
  set.seed(1)
  # Se_R ~ Beta(mean 0.75, precision 40): rarely above max rho = 0.85
  expect_warning(sa <- sensitivity_analysis(fit, reference = imperfect(
    sensitivity_prior = prior_beta(0.75, 40), specificity_prior = prior_beta(0.98, 100))),
    "not compatible")
  expect_gt(min(sa$discarded), 0.9)
})

test_that("P50: the reference of an unverified subject is missing", {
  set.seed(9)
  d <- simulate_study(n = 2000, prevalence = 0.3, sensitivity = 0.8, specificity = 0.9,
                      verification_prob = 0.5, reference_sensitivity = 0.9,
                      reference_specificity = 0.95)
  expect_true(any(d$verified == 0L))
  expect_identical(is.na(d$reference), d$verified == 0L)
  expect_identical(is.na(d$disease), d$verified == 0L)
})
