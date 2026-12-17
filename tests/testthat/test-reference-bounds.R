# Bounds and sensitivity analysis with an imperfect reference standard
# (specification, Propositions 10.1 and 10.5), on fits with constant draws.

# A saturated fit with K = 2 and constant draws of omega, v and rho; profiles
# with v = 0 are never verified. With `reference` an imperfect reference, rho is
# saved as in a fit of saturated.stan.
constant_fit <- function(omega, v, rho, reference = perfect(), n = 4) {
  named <- function(x, name) {
    if (length(x) == 0L) return(list())
    stats::setNames(as.list(x), paste0(name, "[", seq_along(x), "]"))
  }
  verified <- v > 0
  vars <- c(list(prevalence = 0.5), named(omega, "omega"), named(v, "v"),
            named(ifelse(verified, rho, 0), "phi1"), named(rep(0.5, sum(!verified)), "q"),
            if (!S7::S7_inherits(reference, perfect)) named(ifelse(verified, rho, 0), "rho"))
  draws <- do.call(posterior::draws_array, lapply(vars, rep, n))
  # one unverified subject in profile (0,0): verification is partial
  x <- data.frame(T1 = c(0, 1, 0, 1, 0), T2 = c(0, 0, 1, 1, 0),
                  R = c(ifelse(verified, 1, NA), NA))
  d <- baysesp_data(x, c("T1", "T2"), "R") |> suppressMessages()
  baysesp_fit(model = saturated(reference = reference,
                                unverified_prevalence_prior = prior_beta(0.5, 2)),
              data = d, draws = draws, backend = "rstan", stan_fit = NULL)
}

# the screen-positive design of the specification, profile (0,0) never verified
screen <- list(omega = c(0.70, 0.12, 0.10, 0.08), v = c(0, 1, 1, 1),
               rho = c(0, 0.40, 0.30, 0.85))

test_that("the quantities at the corners match the table of the specification (MAR)", {
  x <- list(omega = matrix(screen$omega, 1), v = matrix(screen$v, 1),
            rho = matrix(screen$rho, 1), never = screen$v == 0,
            rmat = cbind(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1)))
  se1 <- function(se, sp, q) unname(bounds_quantities(x, se, sp, 0, q)[, "Se[T1]"])
  expect_equal(se1(0.90, 1.00, 0.00), 0.795, tolerance = 1e-3)
  expect_equal(se1(0.90, 1.00, 0.01), 0.762, tolerance = 1e-3)
  expect_equal(se1(1.00, 1.00, 0.01), 0.758, tolerance = 1e-3)
  expect_equal(se1(0.90, 0.90, 0.00), 0.828, tolerance = 1e-3)
  expect_equal(se1(0.90, 0.90, 0.01), 0.790, tolerance = 1e-3)
  expect_equal(se1(1.00, 0.90, 0.01), 0.785, tolerance = 1e-3)
})

test_that("under MAR the bounds are at the corners: same as a fine grid", {
  fit <- constant_fit(screen$omega, screen$v, screen$rho)
  b <- accuracy_bounds(fit, reference_sensitivity = c(0.9, 1),
                       reference_specificity = c(0.9, 1))
  x <- list(omega = matrix(screen$omega, 1), v = matrix(screen$v, 1),
            rho = matrix(screen$rho, 1), never = screen$v == 0,
            rmat = cbind(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1)))
  g <- expand.grid(se = seq(0.9, 1, length.out = 21), sp = seq(0.9, 1, length.out = 21),
                   q = seq(0, 1, length.out = 21))
  values <- t(vapply(seq_len(nrow(g)), function(i)
    bounds_quantities(x, g$se[i], g$sp[i], 0, g$q[i])[1, ], numeric(5)))
  expect_equal(b$lower_bound, unname(apply(values, 2, min)), tolerance = 1e-8)
  expect_equal(b$upper_bound, unname(apply(values, 2, max)), tolerance = 1e-8)
  # with a perfect reference and no interval, the bounds of model 1
  fit1 <- constant_fit(screen$omega, screen$v, screen$rho)
  expect_equal(accuracy_bounds(fit1, reference_sensitivity = 1, reference_specificity = 1),
               accuracy_bounds(fit1))
})

test_that("under MNAR an interior extreme is found (specification, MNAR example)", {
  fit <- constant_fit(c(0.49, 0.19, 0.21, 0.11), c(0.9, 0.2, 0.2, 0.7),
                      c(0.03, 0.17, 0.83, 0.84))
  b <- accuracy_bounds(fit, odds_ratio = exp(c(-3, 3)))
  se1 <- b[b$quantity == "Se[T1]", ]
  expect_equal(se1$lower_bound, 0.3930347, tolerance = 1e-5)   # interior, beta about 0.4
  expect_equal(se1$upper_bound, 0.4953144, tolerance = 1e-5)   # beta = 3
  # three free dimensions: the search reaches the fine-grid extremes
  b3 <- accuracy_bounds(fit, odds_ratio = exp(c(-1, 1)), reference_sensitivity = c(0.9, 1),
                        reference_specificity = c(0.9, 1))
  x <- list(omega = matrix(c(0.49, 0.19, 0.21, 0.11), 1), v = matrix(c(0.9, 0.2, 0.2, 0.7), 1),
            rho = matrix(c(0.03, 0.17, 0.83, 0.84), 1), never = rep(FALSE, 4),
            rmat = cbind(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1)))
  # identified: Sp_R >= 1 - min rho = 0.97
  g <- expand.grid(se = seq(0.9, 1, length.out = 26), sp = seq(0.97, 1, length.out = 26),
                   b = seq(-1, 1, length.out = 51))
  values <- t(vapply(seq_len(nrow(g)), function(i)
    bounds_quantities(x, g$se[i], g$sp[i], g$b[i], 0)[1, ], numeric(5)))
  expect_lte(max(b3$lower_bound - apply(values, 2, min)), 1e-6)
  expect_gte(min(b3$upper_bound - apply(values, 2, max)), -1e-6)
  expect_lt(max(abs(b3$lower_bound - apply(values, 2, min))), 2e-3)
  expect_lt(max(abs(b3$upper_bound - apply(values, 2, max))), 2e-3)   # review P30
})

test_that("incompatible intervals are reported", {
  fit <- constant_fit(screen$omega, screen$v, screen$rho)
  # a fit with an imperfect reference is not accepted (review P3)
  fit_imperfect <- constant_fit(screen$omega, screen$v, screen$rho,
                                imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95))
  expect_error(accuracy_bounds(fit_imperfect), "reference = perfect()", fixed = TRUE)
  expect_error(sensitivity_analysis(fit_imperfect, reference = perfect()),
               "reference = perfect()", fixed = TRUE)
  # Se_R must be at least max rho = 0.85
  expect_error(accuracy_bounds(fit, reference_sensitivity = c(0.7, 0.8)), "No posterior draw")
  expect_error(accuracy_bounds(fit, reference_sensitivity = c(0.9, 0.8)), "interval")
})

test_that("sensitivity_analysis() with a perfect reference does not weight the draws", {
  # draws that differ: (rho - 1 + 1) / 1 would leave rounding noise in the weights
  fit <- constant_fit(screen$omega, screen$v, screen$rho, n = 200)
  set.seed(1)
  phi <- posterior::as_draws_array(fit@draws)
  for (j in 2:4) phi[, , paste0("phi1[", j, "]")] <- stats::runif(200, 1e-6, 1e-3)
  fit@draws <- phi
  sa <- expect_no_warning(sensitivity_analysis(fit, reference = perfect()))
  expect_true(all(is.na(sa$pareto_k)))
  expect_equal(sa$discarded, rep(0, nrow(sa)))
})

test_that("sensitivity_analysis(reference =) applies the chain without a new fit", {
  fit <- constant_fit(c(0.70, 0.12, 0.10, 0.08), rep(1, 4), c(0.05, 0.40, 0.30, 0.85))
  grid <- reference_grid(sensitivity = c(0.85, 1), specificity = c(0.95, 1))
  expect_true(S7::S7_inherits(grid[[4]], perfect))
  sa <- sensitivity_analysis(fit, reference = grid)
  se1 <- sa[sa$quantity == "Se[T1]", ]
  # Example 9.6: Se[T1] depends only on Sp_R: 0.641 with Sp_R = 1, 0.809 with 0.95
  expect_equal(se1$mean, c(0.809, 0.809, 0.641, 0.641), tolerance = 1e-3)
  expect_identical(se1$reference, c("Se = 0.85, Sp = 0.95", "Se = 1, Sp = 0.95",
                                    "Se = 0.85, Sp = 1", "perfect"))
  expect_equal(se1$discarded, rep(0, 4))
  # a pair outside the identified set: every draw left out
  expect_error(sensitivity_analysis(fit, reference = imperfect(sensitivity_prior = 0.8,
                                                               specificity_prior = 0.95)) |>
                 suppressWarnings(),
               "No posterior draw")
  expect_error(sensitivity_analysis(fit, reference = "perfect"), "reference standard")
})

test_that("bounds under MNAR with a never-verified profile, and unusable rules (review P30)", {
  fit <- constant_fit(screen$omega, c(0, 0.6, 0.5, 0.9), screen$rho)
  b <- accuracy_bounds(fit, rules = list("T1", any_positive()), odds_ratio = exp(c(-1, 1)),
                       reference_specificity = c(0.9, 1))
  # any_positive() declares the never-verified profile (0,0) negative: usable;
  # a rule positive on (0,0) is not, and its bounds are NA
  expect_true(all(is.finite(b$lower_bound)))
  b_all <- accuracy_bounds(fit, rules = test_rule("all", function(p) rep(c(TRUE, FALSE), 2)),
                           odds_ratio = 2)
  expect_true(all(is.na(b_all$lower_bound[-1])))
  # independent check on a grid: q in {0, 1} (the extremes are monotone in q),
  # Sp_R in [0.9, 1], beta in [-1, 1]
  x <- list(omega = matrix(screen$omega, 1), v = matrix(c(0, 0.6, 0.5, 0.9), 1),
            rho = matrix(screen$rho, 1), never = c(TRUE, FALSE, FALSE, FALSE),
            rmat = cbind(T1 = c(0, 1, 0, 1), `any positive` = c(0, 1, 1, 1)))
  g <- expand.grid(sp = seq(0.9, 1, length.out = 41), b = seq(-1, 1, length.out = 41), q = 0:1)
  values <- t(vapply(seq_len(nrow(g)), function(i) {
    phi1 <- pmin(pmax((x$rho - 1 + g$sp[i]) / g$sp[i], 0), 1)
    e <- exp(-g$b[i])
    psi <- x$v * phi1 + (1 - x$v) * phi1 * e / (1 - phi1 + phi1 * e)
    psi[x$never] <- g$q[i]
    w <- x$omega * psi
    c(prevalence = sum(w), (w %*% x$rmat) / sum(w))
  }, numeric(3)))
  expect_lt(max(abs(b$lower_bound[c(1, 2, 4)] - apply(values, 2, min))), 2e-3)
  expect_lt(max(abs(b$upper_bound[c(1, 2, 4)] - apply(values, 2, max))), 2e-3)
})
