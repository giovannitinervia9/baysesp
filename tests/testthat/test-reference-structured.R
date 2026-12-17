# The reference layer in the structured models (specification, section 7.7).

test_that("cells_ref_lp() is the log-likelihood of the cells with an imperfect reference", {
  skip_on_cran()
  skip_if_not(baysesp:::cmdstan_available(), "cmdstanr and CmdStan are not available")
  model_file <- tempfile(fileext = ".stan")
  writeLines(c(
    "functions {", "#include likelihood.stan", "}",
    "data { int J; real lp; vector[J] t0; vector[J] t1; array[J] int n1; array[J] int n0;",
    "  array[J] int u; int mnar; real b; vector[J] alpha; vector[J] s0; vector[J] s1;",
    "  int n_beta; vector[n_beta] beta_v; }",
    "transformed data { array[J] int pos = verified_positions(n1, n0); }",
    "parameters { real dummy; }",
    "model {",
    "  dummy ~ std_normal();",
    "  target += cells_ref_lp(lp, log(t0), log(t1), n1, n0, u, pos, mnar, n_beta, b,",
    "                         alpha[1:max(pos)], beta_v, log(s0), log1m(s0),",
    "                         log(s1), log1m(s1));",
    "}"
  ), model_file)
  model <- cmdstanr::cmdstan_model(model_file, quiet = TRUE,
    include_paths = system.file("stan", "include", package = "baysesp"))
  set.seed(1)
  J <- 4
  t0 <- prop.table(runif(J)); t1 <- prop.table(runif(J))
  dat <- list(J = J, lp = qlogis(0.3), t0 = t0, t1 = t1, n1 = c(3, 0, 5, 7),
              n0 = c(10, 0, 2, 1), u = c(20, 4, 3, 0), alpha = c(-1, 0.5, 1, 0),
              s0 = c(0.05, 0.1, 0.02, 0.2), s1 = c(0.8, 0.9, 0.95, 0.99), b = 0.7)
  ll_stan <- function(mnar, beta_v = numeric(0)) {
    # lp__ = log-likelihood - dummy^2 / 2 (std_normal() without its constant)
    fit <- model$sample(data = c(dat, mnar = mnar, n_beta = length(beta_v),
                                 list(beta_v = as.array(beta_v))),
                        chains = 1, iter_warmup = 10,
                        iter_sampling = 5, refresh = 0, show_messages = FALSE)
    d <- posterior::as_draws_matrix(fit$draws(c("lp__", "dummy")))
    mean(as.numeric(d[, "lp__"] + d[, "dummy"]^2 / 2))   # lp__ has 6 significant digits
  }
  ll_r <- function(mnar, beta_v = numeric(0)) {
    pi <- c(0.7, 0.3)                    # P(D = 0), P(D = 1)
    verified <- dat$n1 + dat$n0 > 0
    a <- cumsum(verified)
    total <- 0
    for (j in seq_len(J)) {
      joint <- pi * c(t0[j], t1[j])      # P(D = d, T = t)
      if (!verified[j]) { total <- total + dat$u[j] * log(sum(joint)); next }
      b <- if (length(beta_v) == 0) dat$b else if (length(beta_v) == 1) beta_v else beta_v[a[j]]
      lambda <- if (mnar) plogis(dat$alpha[a[j]] + c(0, b)) else c(1, 1)
      s <- c(dat$s0[j], dat$s1[j])
      total <- total + dat$n1[j] * log(sum(joint * s * lambda)) +
        dat$n0[j] * log(sum(joint * (1 - s) * lambda)) +
        dat$u[j] * log(sum(joint * (if (mnar) 1 - lambda else c(1, 1))))
    }
    total
  }
  expect_equal(ll_stan(0L), ll_r(FALSE), tolerance = 1e-6)
  expect_equal(ll_stan(1L), ll_r(TRUE), tolerance = 1e-6)
  # one beta, and one per profile with verified subjects (review P31)
  expect_equal(ll_stan(1L, 0.4), ll_r(TRUE, 0.4), tolerance = 1e-6)
  expect_equal(ll_stan(1L, c(0.7, -0.3, 1.2)), ll_r(TRUE, c(0.7, -0.3, 1.2)), tolerance = 1e-6)
})

# Two conditionally independent tests and a conditionally independent
# reference: with every subject verified, the reference is a third test of a
# latent class model, which identifies all the accuracies (specification,
# Proposition 7.7).
three_tests <- function(n, verification_prob = 1) {
  set.seed(5)
  simulate_study(n = n, prevalence = 0.3, sensitivity = c(T1 = 0.85, T2 = 0.75),
                 specificity = c(0.9, 0.95), verification_prob = verification_prob,
                 reference_sensitivity = 0.9, reference_specificity = 0.95)
}

test_that("loglinear(): the reference at level A is a third test of a latent class model", {
  skip_on_cran()
  d <- baysesp_data(three_tests(20000), c("T1", "T2"), "reference") |> suppressMessages()
  m <- loglinear(reference = imperfect(sensitivity_prior = prior_beta(0.8, 5),
                                       specificity_prior = prior_beta(0.8, 5)))
  fit <- baysesp(d, m, seed = 1, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages()
  acc <- test_accuracy(fit)
  value <- function(q) acc$mean[acc$quantity == q]
  expect_equal(value("Se[reference]"), 0.90, tolerance = 0.03)
  expect_equal(value("Sp[reference]"), 0.95, tolerance = 0.03)
  expect_equal(value("Se[T1]"), 0.85, tolerance = 0.03)
  expect_equal(value("Sp[T2]"), 0.95, tolerance = 0.03)
  expect_equal(value("prevalence"), 0.30, tolerance = 0.05)
  expect_false(any(acc$identified))
  expect_lt(rstan::get_num_divergent(fit@stan_fit), 10L)

  # the same with the accuracy of the reference fixed at the true values
  fixed <- baysesp(d, loglinear(reference = imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95)),
                   seed = 2, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages()
  acc_fixed <- test_accuracy(fixed)
  expect_equal(acc_fixed$mean[acc_fixed$quantity == "Se[T1]"], 0.85, tolerance = 0.03)
  expect_false("Se[reference]" %in% acc_fixed$quantity)
})

test_that("loglinear() with levels B and C and partial verification", {
  skip_on_cran()
  d <- baysesp_data(three_tests(4000, c(0.3, 0.9, 0.9, 1)), c("T1", "T2"), "reference") |>
    suppressMessages()
  for (dep in c("test", "profile")) {
    r <- imperfect(sensitivity_prior = prior_beta(0.9, 50),
                   specificity_prior = prior_beta(0.95, 100), dependence = dep,
                   dependence_prior = if (dep == "test") prior_normal(0, 0.5),
                   heterogeneity_prior = if (dep == "profile") prior_normal(0, 0.5))
    fit <- baysesp(d, loglinear(reference = r), seed = 3, chains = 2, iter_warmup = 500,
                   iter_sampling = 500) |> suppressWarnings()
    expect_identical(nrow(reference_accuracy(fit)), 8L)
    expect_lt(rstan::get_num_divergent(fit@stan_fit), 10L)
  }
})

test_that("random_effects(): the reference at level A, and levels B and C", {
  skip_on_cran()
  d <- baysesp_data(three_tests(10000), c("T1", "T2"), "reference") |> suppressMessages()
  m <- random_effects(reference = imperfect(sensitivity_prior = prior_beta(0.8, 5),
                                            specificity_prior = prior_beta(0.8, 5)))
  fit <- baysesp(d, m, seed = 1, chains = 2, iter_warmup = 500, iter_sampling = 500) |>
    suppressMessages() |> suppressWarnings()
  acc <- test_accuracy(fit)
  value <- function(q) acc$mean[acc$quantity == q]
  # the true values lie within the 95% credible intervals
  inside <- function(q, truth) {
    row <- acc[acc$quantity == q, ]
    row$lower <= truth && truth <= row$upper
  }
  expect_true(inside("Se[reference]", 0.90))
  expect_true(inside("Sp[reference]", 0.95))
  # the data have no dependence between the tests, but the loadings are
  # positive: some dependence remains, which lowers the sensitivities a little
  expect_equal(value("Se[T1]"), 0.85, tolerance = 0.05)
  expect_equal(value("prevalence"), 0.30, tolerance = 0.05)
  expect_lt(max(posterior::rhat(posterior::extract_variable_matrix(fit@draws, "prevalence"))),
            1.05)

  d <- baysesp_data(three_tests(3000, c(0.3, 0.9, 0.9, 1)), c("T1", "T2"), "reference") |>
    suppressMessages()
  for (dep in c("test", "profile")) {
    r <- imperfect(sensitivity_prior = prior_beta(0.9, 50),
                   specificity_prior = prior_beta(0.95, 100), dependence = dep,
                   dependence_prior = if (dep == "test") prior_normal(0, 0.5),
                   heterogeneity_prior = if (dep == "profile") prior_normal(0, 0.5))
    fit <- baysesp(d, random_effects(reference = r), seed = 3, chains = 2,
                   iter_warmup = 500, iter_sampling = 500) |> suppressWarnings()
    expect_identical(nrow(reference_accuracy(fit)), 8L)
    expect_lt(rstan::get_num_divergent(fit@stan_fit), 10L)
  }
})

test_that("compare_models() with an imperfect reference: exact LOO matches PSIS", {
  skip_on_cran()
  d <- baysesp_data(three_tests(3000, c(0.3, 0.9, 0.9, 1)), c("T1", "T2"), "reference") |>
    suppressMessages()
  args <- list(data = d, seed = 6, chains = 4, iter_warmup = 500, iter_sampling = 1000)
  fixed <- do.call(baysesp, c(args, list(model = saturated(
    reference = imperfect(sensitivity_prior = 0.9, specificity_prior = 0.95)))))
  cells <- model_cells(d)
  observed <- cells$count > 0L
  exact <- exact_loo(fixed, cells[observed, ], prior_beta(0.5, 2))
  set.seed(1)
  probs <- cell_probs(fixed, cells, prior_beta(0.5, 2))
  psis <- psis_loo(log(probs[, observed]), 4)
  expect_lt(max(abs(exact - psis$elpd)), 0.05)
  # the cells are named after the reference result
  expect_identical(unique(cells$cell), c("positive", "negative", "unverified"))

  priors <- do.call(baysesp, c(args, list(model = saturated(
    reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
                          specificity_prior = prior_beta(0.95, 100)))))) |>
    suppressWarnings()
  structured <- do.call(baysesp, c(args, list(model = loglinear(
    reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
                          specificity_prior = prior_beta(0.95, 100)))))) |>
    suppressWarnings()
  # different reference standards: no warning of equal likelihoods (review P34)
  cmp <- compare_models(fixed, priors, structured, refit = FALSE)
  expect_identical(cmp$table$loo_method[cmp$table$model == "fixed"], "exact")
  expect_identical(cmp$table$loo_method[cmp$table$model == "priors"], "psis")
  # same identified parameters: the two saturated models predict alike
  expect_lt(abs(diff(cmp$table$elpd_loo[cmp$table$model %in% c("fixed", "priors")])), 1)
})

test_that("exact LOO with a logit prior and a fixed reference with Se_R = 1 (review P32)", {
  skip_on_cran()
  d <- baysesp_data(three_tests(3000, c(0.3, 0.9, 0.9, 1)), c("T1", "T2"), "reference") |>
    suppressMessages()
  fit <- baysesp(d, saturated(positive_prior = prior_normal(0, 1.5),
                              reference = imperfect(sensitivity_prior = 1, specificity_prior = 0.95)),
                 seed = 7, chains = 4, iter_warmup = 500, iter_sampling = 1000) |>
    suppressMessages()
  cells <- model_cells(d)
  observed <- cells$count > 0L
  exact <- exact_loo(fit, cells[observed, ], prior_beta(0.5, 2))
  set.seed(2)
  psis <- psis_loo(log(cell_probs(fit, cells, prior_beta(0.5, 2))[, observed]), 4)
  expect_lt(max(abs(exact - psis$elpd)), 0.05)
  expect_s3_class(plot(fit), "ggplot")
})
