# Checks of inst/stan/include/reference.stan and of the saturated model with a
# reference standard of known accuracy. Need Stan, so they do not run on CRAN.

# Evaluates rho_prior_lpdf() at the points x for one prior.
rho_prior_stan <- function(x, s0, s1, prior) {
  code <- prior_code(prior)
  model_file <- tempfile(fileext = ".stan")
  writeLines(c(
    "functions {",
    "#include priors.stan",
    "#include reference.stan",
    "}",
    "data { int n; vector[n] x; real s0; real s1; int family; vector[3] params; }",
    "generated quantities {",
    "  vector[n] lp;",
    "  for (i in 1:n) lp[i] = rho_prior_lpdf(x[i] | s0, s1, family, params);",
    "}"
  ), model_file)
  model <- cmdstanr::cmdstan_model(
    model_file,
    include_paths = system.file("stan", "include", package = "baysesp"),
    quiet = TRUE
  )
  fit <- model$sample(
    data = list(n = length(x), x = x, s0 = s0, s1 = s1, family = code$family,
                params = code$params),
    fixed_param = TRUE, chains = 1, iter_sampling = 1, refresh = 0,
    show_messages = FALSE
  )
  as.numeric(fit$draws("lp", format = "draws_matrix"))
}

test_that("rho_prior_lpdf is the prior on rho written as a density of logit(phi1)", {
  skip_on_cran()
  skip_if_not(baysesp:::cmdstan_available(), "cmdstanr and CmdStan are not available")
  s0 <- 0.02
  s1 <- 0.90
  x <- c(-6, -2, 0, 1.5, 5)
  phi <- stats::plogis(x)
  rho <- s0 + (s1 - s0) * phi
  # change of variables x -> rho: d rho / dx = (s1 - s0) phi (1 - phi)
  log_jacobian <- log(s1 - s0) + log(phi) + log(1 - phi)

  p <- prior_beta(mean = 0.3, precision = 4)
  expect_equal(rho_prior_stan(x, s0, s1, p),
               stats::dbeta(rho, p@shape1, p@shape2, log = TRUE) + log_jacobian,
               tolerance = 1e-6)
  # a prior on the real line acts on logit(rho)
  expect_equal(rho_prior_stan(x, s0, s1, prior_normal(-1, 2)),
               stats::dnorm(stats::qlogis(rho), -1, 2, log = TRUE) -
                 log(rho) - log(1 - rho) + log_jacobian,
               tolerance = 1e-6)
  # total mass: the prior probability that rho lies in (s0, s1)
  lp <- function(x) exp(stats::dbeta(s0 + (s1 - s0) * stats::plogis(x), p@shape1, p@shape2,
                                     log = TRUE) +
                          log(s1 - s0) + stats::plogis(x, log.p = TRUE) +
                          stats::plogis(-x, log.p = TRUE))
  expect_equal(stats::integrate(lp, -Inf, Inf)$value,
               stats::pbeta(s1, p@shape1, p@shape2) - stats::pbeta(s0, p@shape1, p@shape2),
               tolerance = 1e-6)
  # finite when s0 = 0 and s1 = 1, where rho = phi1
  expect_equal(rho_prior_stan(x, 0, 1, p),
               stats::dbeta(phi, p@shape1, p@shape2, log = TRUE) + log(phi) + log(1 - phi),
               tolerance = 1e-6)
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
  m <- saturated(reference = imperfect(sensitivity = 0.90, specificity = 0.98))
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

test_that("baysesp() still stops for the cases not yet available", {
  d <- baysesp_data(data.frame(T1 = c(0, 1), R = c(0, 1)), "T1", "R") |> suppressMessages()
  b <- prior_beta(0.9, 100)
  expect_error(baysesp(d, saturated(reference = imperfect(sensitivity_prior = b,
                                                          specificity_prior = b))),
               "with priors is not available yet")
  expect_error(baysesp(d, loglinear(reference = imperfect(sensitivity = 0.9,
                                                          specificity = 0.9))),
               "only for saturated")
})
