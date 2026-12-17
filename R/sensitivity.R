#' @include accuracy.R stan_data.R
NULL

# Sensitivity analysis for the saturated model ----------------------------------
#
# In the saturated model the parameters that the data cannot estimate, q (the
# proportion of diseased in never-verified profiles) and beta (MNAR), do not
# enter the likelihood and are independent a priori of the identified ones
# (omega, v, phi1). Their posterior is their prior, independent of the
# posterior of the identified parameters. So the analysis under different
# assumptions needs no new fit: keep the draws of omega, v and phi1, replace
# those of q and beta, and recompute (specification, sections 7.2 and 10.2):
#   psi_t = v_t phi1_t + (1 - v_t) expit(logit(phi1_t) - beta)  (verified profiles)
#   psi_t = q_t                                                 (never verified)
#   prevalence = sum(omega * psi), theta_1 = omega * psi / prevalence, ...

#' Sensitivity analysis for the parameters that are not identified
#'
#' Shows how the accuracy of the tests changes with the parameters of the
#' saturated model that are not identified: the odds ratio of verification
#' between diseased and healthy subjects (set with `verification = mnar()` in
#' the model), the prior on the proportion of diseased in the never-verified
#' profiles (Buzoianu and Kadane, 2008) and the accuracy of the reference
#' standard. For the saturated model no new fit is needed: these parameters do
#' not enter the likelihood (Gustafson, 2015), so the draws of the identified
#' parameters are reused and only the values of the parameters that are not
#' identified are changed.
#'
#' For the structured models ([loglinear()], [random_effects()]) the odds ratio enters the
#' likelihood, so the model is fitted again for each value, with the odds ratio
#' fixed; the never-verified profiles have no separate prior to change.
#'
#' The odds ratio is fixed at each value of `odds_ratios`: with a grid of
#' values this is a tipping-point analysis, which shows at which odds ratio a
#' conclusion changes (Kosinski and Barnhart, 2003b). With `odds_ratios = NULL` the odds ratio of the fitted
#' model is kept (1 with `verification = mar()`, the prior `odds_ratio_prior` with `verification = mnar()`). The new
#' priors in `unverified_priors` are sampled with the random number generator
#' of R: set the seed for reproducible results.
#'
#' @template accuracy
#' @template summary
#' @details **Recomputation for the saturated model**. The saturated model estimates, for each profile \eqn{t}, its
#'   frequency \eqn{\omega_t}, the fraction of verified subjects \eqn{v_t} and
#'   the proportion of diseased among them \eqn{\phi^{(1)}_t}. With odds ratio
#'   of verification \eqn{OR = \exp(\beta)}, the proportion of diseased among
#'   the unverified is \eqn{\phi^{(0)}_t = \mathrm{expit}(\mathrm{logit}(\phi^{(1)}_t) - \beta)}:
#'   with \eqn{OR > 1} the unverified are less often diseased than the verified
#'   (Kosinski and Barnhart, 2003a).
#'   The proportion of diseased in the profile is then
#'   \deqn{\psi_t = v_t\, \phi^{(1)}_t + (1 - v_t)\, \phi^{(0)}_t,}
#'   or \eqn{\psi_t = q_t}, drawn from the prior, for a never-verified profile.
#'   From these, \eqn{\pi = \sum_t \omega_t \psi_t},
#'   \eqn{\theta_{1,t} = \omega_t \psi_t / \pi} and
#'   \eqn{\theta_{0,t} = \omega_t (1 - \psi_t) / (1 - \pi)}, and the accuracy
#'   measures below.
#' @param fit A model fitted with [baysesp()].
#' @param odds_ratios Values of the odds ratio of verification between diseased
#'   and healthy subjects with the same profile, \eqn{\exp(\beta)}: a numeric
#'   vector of one or more positive finite numbers, each giving one scenario; 1
#'   means that verification does not depend on the disease (missing at
#'   random). `NULL` (the default) keeps the assumption of the fitted model.
#' @param unverified_priors Alternative priors on the proportion of diseased in
#'   the never-verified profiles: a single prior on a probability, or a
#'   non-empty list whose elements are each a prior, or a list with one prior
#'   per never-verified profile, each giving one scenario. Allowed only when
#'   some profile is never verified. `NULL` (the default) keeps the prior of
#'   the fitted model.
#' @param reference Alternative reference standards: one reference standard,
#'   such as `perfect()`,
#'   `imperfect(sensitivity_prior = 0.9, specificity_prior = 0.98)` (fixed
#'   values) or `imperfect(sensitivity_prior = , specificity_prior = )` with
#'   priors and `dependence = "none"`, or a list of them, such as the result of
#'   [reference_grid()]. `NULL` (the default) keeps the reference standard of
#'   the fitted model. Available for the saturated model fitted with
#'   `reference = perfect()` only.
#' @param rules Rules, see [rule_accuracy()]. By default the individual tests,
#'   as in [test_accuracy()].
#' @inheritParams test_accuracy
#' @param ... For the structured models, arguments passed to [baysesp()] for
#'   the new fits, such as `chains` and `seed`.
#' @details **Reference standard.** With `reference`, the accuracy of the
#'   reference standard changes too, again without a new fit. Among the
#'   verified subjects of profile \eqn{t}, the data estimate the proportion of
#'   positive reference results, \eqn{\rho_t}; with a reference standard of
#'   sensitivity \eqn{Se_{Ref}} and specificity \eqn{Sp_{Ref}}, the same in
#'   every profile, the proportion of diseased among them is
#'   \deqn{\phi^{(1)}_t = \frac{\rho_t - (1 - Sp_{Ref})}{Se_{Ref} + Sp_{Ref} - 1}.}
#'   The model must be fitted with `reference = perfect()`, so that
#'   \eqn{\rho_t} is the proportion of diseased of the fit; a model fitted with
#'   `reference = imperfect()` restricts \eqn{\rho_t} to the values compatible
#'   with its reference standard, and is not accepted. Each posterior draw of \eqn{\rho} is
#'   paired with the fixed values of the reference standard, or with values
#'   drawn from its priors, and the pairs that give some \eqn{\phi^{(1)}_t}
#'   outside 0 and 1 are left out: they are not compatible with the data. The
#'   fit has `positive_prior` on \eqn{\rho_t}, a model with this reference
#'   standard on \eqn{\phi^{(1)}_t}: the pairs left are weighted by the ratio
#'   of the two priors, Pareto smoothed (Vehtari et al., 2024), and resampled.
#'   The result is a sample of the posterior that a fit with
#'   `reference = imperfect()` would give, with the same `positive_prior`
#'   (Gustafson, 2015). When more than 90% of the draws are left out, the
#'   priors contradict the data; when the Pareto \eqn{k} of the weights is
#'   above 0.7, the weights are unreliable. In both cases a warning suggests
#'   fitting the model with this reference standard instead. The priors are sampled with the random number generator
#'   of R: set the seed for reproducible results.
#' @return A data frame with the columns `odds_ratio` (`NA` when it follows the
#'   prior of a model with `verification = mnar()`) and `unverified_prior`, which describe the
#'   assumptions; with `reference`, the columns `reference` (a description of the
#'   reference standard), `discarded` (the proportion of posterior draws left
#'   out as not compatible with it) and `pareto_k` (of the weights; `NA` for a
#'   perfect reference standard, which needs none); then the columns of [test_accuracy()] or
#'   [rule_accuracy()], without `identified`.
#' @references
#' Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias in diagnostic test evaluation: A Bayesian approach. *Statistics in Medicine*, 27(13), 2453–2473. \doi{10.1002/sim.3099}
#'
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#'
#' Kosinski, A. S. and Barnhart, H. X. (2003a). Accounting for nonignorable verification bias in assessment of diagnostic tests. *Biometrics*, 59(1), 163–171. \doi{10.1111/1541-0420.00019}
#'
#' Kosinski, A. S. and Barnhart, H. X. (2003b). A global sensitivity analysis of performance of a medical diagnostic test when verification bias is present. *Statistics in Medicine*, 22(17), 2711–2721. \doi{10.1002/sim.1517}
#'
#' Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent errors in the assessment of diagnostic test performance. *Statistics in Medicine*, 16(19), 2157–2175. \doi{10.1002/(SICI)1097-0258(19971015)16:19<2157::AID-SIM653>3.0.CO;2-X}
#'
#' Vacek, P. M. (1985). The effect of conditional dependence on the evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968. \doi{10.2307/2530967}
#'
#' Vehtari, A., Simpson, D., Gelman, A., Yao, Y. and Gabry, J. (2024). Pareto smoothed importance sampling. *Journal of Machine Learning Research*, 25(72), 1–58.
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 2000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1), odds_ratio = 2)
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, seed = 1)
#' sensitivity_analysis(fit, odds_ratios = c(1, 1.5, 2, 3))
#' }
#' @export
sensitivity_analysis <- function(fit, odds_ratios = NULL, unverified_priors = NULL,
                                 reference = NULL, rules = NULL, level = 0.95, ...) {
  if (!S7::S7_inherits(fit, baysesp_fit)) {
    stop("`fit` must be a model fitted with baysesp().", call. = FALSE)
  }
  check_level(level)
  if (!is.null(odds_ratios) && (!length(odds_ratios) || !is.numeric(odds_ratios) ||
                                anyNA(odds_ratios) ||
                                any(odds_ratios <= 0) || any(!is.finite(odds_ratios)))) {
    stop("`odds_ratios` must contain positive finite numbers.", call. = FALSE)
  }
  if (!S7::S7_inherits(fit@model, saturated)) {
    if (!is.null(reference)) {
      stop("`reference` is available only for saturated() so far.", call. = FALSE)
    }
    return(refit_sensitivity(fit, odds_ratios, unverified_priors, rules, level, ...))
  }
  check_saturated_fit(fit, "sensitivity_analysis()")
  t <- transparent_draws(fit)
  S <- nrow(t$omega)
  never <- fit@data@never_verified
  J0 <- sum(never)

  if (is.null(odds_ratios)) {
    betas <- list(t$beta)
    or_labels <- if (S7::S7_inherits(fit@model@verification, mar)) 1 else NA_real_
  } else {
    betas <- lapply(log(odds_ratios), function(b) matrix(b, S, ncol(t$omega)))
    or_labels <- odds_ratios
  }

  if (is.null(unverified_priors)) {
    qs <- list(t$q)
    q_labels <- if (J0 == 0L) NA_character_ else
      prior_labels(as_prior_list(fit@model@unverified_prevalence_prior, ""))
  } else {
    if (J0 == 0L) {
      stop("`unverified_priors` is given, but every profile has verified subjects.",
           call. = FALSE)
    }
    if (S7::S7_inherits(unverified_priors, prior_distribution)) {
      unverified_priors <- list(unverified_priors)
    }
    if (!is.list(unverified_priors) || !length(unverified_priors)) {
      stop("`unverified_priors` must be a list of priors.", call. = FALSE)
    }
    priors <- lapply(unverified_priors, function(p) {
      p <- as_prior_list(p, "unverified_priors")
      for (name in names(p)) check_prior(p[[name]], "probability", name)
      q_priors(unname(p), J0, "unverified_priors")
    })
    qs <- lapply(priors, function(p) vapply(p, prior_sample, numeric(S), n = S))
    q_labels <- vapply(priors, prior_labels, character(1))
  }

  refs <- reference_scenarios(fit, t, reference)
  grid <- expand.grid(q = seq_along(qs), beta = seq_along(betas), ref = seq_along(refs))
  out <- lapply(seq_len(nrow(grid)), function(i) {
    r <- refs[[grid$ref[i]]]
    rows <- r$rows
    s <- lapply(t, function(x) if (is.matrix(x)) x[rows, , drop = FALSE] else x)
    s$phi1 <- r$phi1
    scenario <- fit
    scenario@draws <- core_from_transparent(s, betas[[grid$beta[i]]][rows, , drop = FALSE],
                                            qs[[grid$q[i]]][rows, , drop = FALSE], never)
    # the accuracy of the reference of the fit, when it has priors, is kept
    reference_vars <- c("reference_sensitivity", "reference_specificity")
    if (is.null(reference) && all(reference_vars %in% posterior::variables(fit@draws))) {
      scenario@draws <- posterior::bind_draws(
        scenario@draws,
        posterior::as_draws_matrix(posterior::subset_draws(fit@draws, reference_vars)),
        along = "variable")
    }
    acc <- if (is.null(rules)) test_accuracy(scenario, level) else
      rule_accuracy(scenario, rules, level)
    acc$identified <- NULL
    out <- data.frame(odds_ratio = or_labels[grid$beta[i]],
                      unverified_prior = q_labels[grid$q[i]])
    if (!is.null(reference)) {
      out <- cbind(out, reference = r$label, discarded = r$discarded, pareto_k = r$pareto_k)
    }
    cbind(out, acc)
  })
  do.call(rbind, out)
}

# Reference standards of sensitivity_analysis(), without a new fit
# (specification, Proposition 10.1 and the analysis from the fit of model 1): the
# draws of rho (of phi1 for a fit with a perfect reference) are paired with the
# sensitivity and specificity of each reference standard, fixed or drawn from
# its priors; incompatible pairs (some phi1 outside [0, 1]) are left out, and
# phi1 = (rho - 1 + Sp) / (Se + Sp - 1). positive_prior is on rho = phi1 in the
# fit and on phi1 in the model with this reference standard, so the pairs left
# are weighted by prod_t p(phi1_t) / [p(rho_t) (Se + Sp - 1)] over the verified
# profiles (Pareto smoothed importance sampling) and resampled. `rows` are the
# draws of the fit to use, `phi1` their proportions of diseased. Without
# `reference`, the fitted model.
reference_scenarios <- function(fit, t, reference) {
  S <- nrow(t$omega)
  if (is.null(reference)) {
    return(list(list(rows = seq_len(S), phi1 = t$phi1, label = NA)))
  }
  if (S7::S7_inherits(reference, reference_standard)) reference <- list(reference)
  if (!is.list(reference) || length(reference) == 0L ||
      !all(vapply(reference, S7::S7_inherits, logical(1), reference_standard))) {
    stop("`reference` must be a reference standard, such as perfect() or imperfect(), ",
         "or a list of them, such as reference_grid().", call. = FALSE)
  }
  check_perfect_fit(fit, "sensitivity_analysis(reference = )")
  never <- fit@data@never_verified
  prior <- fit@model@positive_prior
  rho <- t$phi1
  hi <- apply(rho[, !never, drop = FALSE], 1, max)
  lo <- apply(rho[, !never, drop = FALSE], 1, min)
  lapply(reference, function(r) {
    if (S7::S7_inherits(r, perfect)) {
      se <- sp <- rep(1, S)
      label <- "perfect"
    } else if (known_accuracy(r)) {
      se <- rep(r@sensitivity_prior, S)
      sp <- rep(r@specificity_prior, S)
      label <- sprintf("Se = %s, Sp = %s", format_number(r@sensitivity_prior),
                       format_number(r@specificity_prior))
    } else if (reference_level(r) == "none") {
      draw <- function(x) if (is_fixed(x)) rep(x, S) else prior_sample(x, S)
      text <- function(x) if (is_fixed(x)) format_number(x) else prior_label(x)
      se <- draw(r@sensitivity_prior)
      sp <- draw(r@specificity_prior)
      label <- sprintf("Se: %s; Sp: %s", text(r@sensitivity_prior), text(r@specificity_prior))
    } else {
      stop("`imperfect(dependence = \"", r@dependence, "\")` needs a new fit, which ",
           "is not available yet.", call. = FALSE)
    }
    keep <- se >= hi & sp >= 1 - lo & se + sp > 1
    if (!any(keep)) {
      stop("No posterior draw is compatible with the reference standard ", label,
           "; see reference_bounds().", call. = FALSE)
    }
    if (mean(!keep) > 0.9) {
      warning(sprintf("%.0f%% of the draws are not compatible with the reference standard %s: ",
                      100 * mean(!keep), label),
              "fit the model with this reference standard instead.", call. = FALSE)
    }
    rows <- which(keep)
    width <- se[keep] + sp[keep] - 1
    k <- NA_real_
    v <- !never
    if (all(se[keep] == 1 & sp[keep] == 1)) {
      # perfect reference: phi1 = rho exactly and all weights are equal; computing
      # (rho - 1 + sp) / width would leave rounding noise that PSIS would weight
      phi1 <- rho[keep, , drop = FALSE]
      log_ratio <- rep(0, length(rows))
    } else {
      phi1 <- pmin(pmax((rho[keep, , drop = FALSE] - 1 + sp[keep]) / width, 0), 1)
      inner <- function(p) pmin(pmax(p, 1e-12), 1 - 1e-12)
      log_ratio <- rowSums(prior_log_density(prior, inner(phi1[, v, drop = FALSE])) -
                             prior_log_density(prior, inner(rho[rows, v, drop = FALSE]))) -
        sum(v) * log(width)
    }
    phi1[, never] <- 0
    # equal weights (a perfect reference, or identical draws): nothing to weight
    if (length(rows) > 1L && diff(range(log_ratio)) > 1e-12) {
      ps <- suppressWarnings(loo::psis(log_ratio, r_eff = 1))
      k <- unname(loo::pareto_k_values(ps))
      if (k > 0.7) {
        warning(sprintf("The weights of the draws for the reference standard %s are unreliable ",
                        label),
                sprintf("(Pareto k = %.2f): fit the model with this reference standard instead.", k),
                call. = FALSE)
      }
      pick <- sample.int(length(rows), length(rows), replace = TRUE,
                         prob = as.numeric(stats::weights(ps, log = FALSE)))
      rows <- rows[pick]
      phi1 <- phi1[pick, , drop = FALSE]
    }
    list(rows = rows, phi1 = phi1, label = label, discarded = mean(!keep), pareto_k = k)
  })
}

# Structured models: one new fit per odds ratio, with beta fixed in Stan.
refit_sensitivity <- function(fit, odds_ratios, unverified_priors, rules, level, ...) {
  if (!is.null(unverified_priors)) {
    stop("In the structured models the never-verified profiles have no separate ",
         "prior: `unverified_priors` applies only to saturated().", call. = FALSE)
  }
  if (is.null(odds_ratios)) {
    stop("Give the values of the odds ratio with `odds_ratios`.", call. = FALSE)
  }
  model <- fit@model
  if (!S7::S7_inherits(model@verification, mnar)) model@verification <- mnar()
  args <- utils::modifyList(list(chains = 4, iter_warmup = 1000, iter_sampling = 1000,
                                 seed = NULL), list(...))
  out <- lapply(odds_ratios, function(or) {
    sdata <- model_data(model, fit@data)
    sdata$n_beta <- 0L
    sdata$beta_value <- log(or)
    refit <- do.call(fit_stan, c(list(model, fit@data, sdata, fit@backend), args))
    acc <- if (is.null(rules)) test_accuracy(refit, level) else rule_accuracy(refit, rules, level)
    acc$identified <- NULL
    cbind(odds_ratio = or, unverified_prior = NA_character_, acc)
  })
  do.call(rbind, out)
}

check_saturated_fit <- function(fit, what) {
  if (!S7::S7_inherits(fit, baysesp_fit)) {
    stop("`fit` must be a model fitted with baysesp().", call. = FALSE)
  }
  if (!S7::S7_inherits(fit@model, saturated)) {
    stop(what, " is available only for the saturated model.", call. = FALSE)
  }
}

prior_labels <- function(priors) {
  paste(vapply(priors, prior_label, character(1)), collapse = "; ")
}

# Draws of the transparent parametrization as draws x profiles matrices; q is
# draws x never-verified profiles, beta draws x profiles (0 under MAR).
transparent_draws <- function(fit) {
  m <- unclass(posterior::as_draws_matrix(fit@draws))
  J <- nrow(fit@data@profiles)
  never <- fit@data@never_verified
  get <- function(name, n) {
    if (n == 0L) return(matrix(0, nrow(m), 0L))
    unname(m[, paste0(name, "[", seq_len(n), "]"), drop = FALSE])
  }
  beta <- matrix(0, nrow(m), J)
  n_beta <- sum(startsWith(colnames(m), "beta["))
  if (n_beta > 0L) beta[, !never] <- get("beta", n_beta)
  list(omega = get("omega", J), v = get("v", J), phi1 = get("phi1", J),
       q = get("q", sum(never)), beta = beta,
       rho = if ("rho[1]" %in% colnames(m)) get("rho", J))
}

# Proportion of diseased in each profile, psi, for given beta (draws x profiles);
# 0 in the never-verified profiles.
profile_prevalence <- function(t, beta, never) {
  psi <- t$v * t$phi1 + (1 - t$v) * stats::plogis(stats::qlogis(t$phi1) - beta)
  psi[, never] <- 0
  psi
}

# Draws of prevalence and profile distributions for given beta and q.
core_from_transparent <- function(t, beta, q, never) {
  psi <- profile_prevalence(t, beta, never)
  psi[, never] <- q
  w <- t$omega * psi
  prevalence <- rowSums(w)
  J <- ncol(w)
  x <- cbind(prevalence, (t$omega - w) / (1 - prevalence), w / prevalence)
  colnames(x) <- c("prevalence", paste0("theta_healthy[", seq_len(J), "]"),
                   paste0("theta_diseased[", seq_len(J), "]"))
  posterior::as_draws_matrix(x)
}

# Log density of a prior on a probability at p (a matrix keeps its shape); priors
# on the real line act on the logit.
prior_log_density <- function(prior, p) {
  logit_scale <- function(log_d) log_d - log(p) - log1p(-p)
  switch(prior@family,
    beta = stats::dbeta(p, prior@shape1, prior@shape2, log = TRUE),
    normal = logit_scale(stats::dnorm(stats::qlogis(p), prior@mean, prior@sd, log = TRUE)),
    student = logit_scale(stats::dt((stats::qlogis(p) - prior@location) / prior@scale,
                                    prior@df, log = TRUE) - log(prior@scale)),
    stop("No density for a ", prior@family, " prior.", call. = FALSE)
  )
}

# Draws from a prior on a probability; priors on the real line act on the logit.
prior_sample <- function(prior, n) {
  switch(prior@family,
    beta = stats::rbeta(n, prior@shape1, prior@shape2),
    normal = stats::plogis(stats::rnorm(n, prior@mean, prior@sd)),
    student = stats::plogis(prior@location + prior@scale * stats::rt(n, prior@df)),
    stop("Cannot sample from a ", prior@family, " prior.", call. = FALSE)
  )
}
