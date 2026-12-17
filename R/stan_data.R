#' @include models.R data.R loglinear.R random_effects.R
NULL

# From model and data to the Stan programs ---------------------------------------
#
# stan_data() dispatches on both the model and the verification mechanism,
# because the same assumption is translated differently in the two roads
# (specification, section 7.5). stan_program() gives the name of the program.

stan_data <- S7::new_generic("stan_data", c("model", "verification"),
                             function(model, verification, data) S7::S7_dispatch())

stan_program <- S7::new_generic("stan_program", "model")

# The reference standard adds its own elements to the data list, whatever the
# verification mechanism: reference_data() dispatches on the model and on the
# reference standard, and model_data() puts the two lists together.
reference_data <- S7::new_generic("reference_data", c("model", "reference"),
                                  function(model, reference, data) S7::S7_dispatch())

# With every subject verified the verification probabilities are 1 and have no
# parameters (`complete`, used by saturated.stan; the structured models have no
# verification parameters under MAR). Under MNAR the intercepts of verification
# would have no information, so the combination is an error.
model_data <- function(model, data) {
  complete <- data@complete_verification
  if (complete && S7::S7_inherits(model@verification, mnar)) {
    stop("Every subject is verified, so verification cannot depend on the disease: ",
         "use `verification = mar()`.", call. = FALSE)
  }
  utils::modifyList(stan_data(model, model@verification, data),
                    c(reference_data(model, model@reference, data),
                      list(complete = as.integer(complete))))
}

S7::method(reference_data, list(accuracy_model, perfect)) <- function(model, reference, data) {
  reference_fields(0L, data)
}

# Known accuracy (reference == 1); otherwise the level fitted, "none" (level A,
# 2), "test" (level B, 3) or "profile" (level C, 4). Each parameter is fixed
# (a number) or has a prior; a fixed dependence, heterogeneity or correlation
# has family 0 and its value in params[1].
S7::method(reference_data, list(accuracy_model, imperfect)) <- function(model, reference, data) {
  se <- reference@sensitivity_prior
  sp <- reference@specificity_prior
  code <- if (known_accuracy(reference)) 1L else
    c(none = 2L, test = 3L, profile = 4L)[[reference_level(reference)]]
  coded <- function(x) {
    if (is.null(x)) NULL else if (is_fixed(x)) list(family = 0L, params = c(x, 0, 0)) else
      prior_code(x)
  }
  reference_fields(code, data, sens_fixed = is_fixed(se), spec_fixed = is_fixed(sp),
                   sens_value = if (is_fixed(se)) se else 1,
                   spec_value = if (is_fixed(sp)) sp else 1,
                   sens_params = if (is_fixed(se)) c(1, 1, 0) else prior_code(se)$params,
                   spec_params = if (is_fixed(sp)) c(1, 1, 0) else prior_code(sp)$params,
                   dependence = coded(reference@dependence_prior),
                   heterogeneity = coded(reference@heterogeneity_prior),
                   correlation = coded(reference@correlation_prior))
}

# Every field of the reference in the Stan data, with placeholders for those
# the case does not use.
reference_fields <- function(code, data, sens_fixed = TRUE, spec_fixed = TRUE,
                             sens_value = 1, spec_value = 1,
                             sens_params = c(1, 1, 0), spec_params = c(1, 1, 0),
                             dependence = NULL, heterogeneity = NULL, correlation = NULL) {
  placeholder <- list(family = 1L, params = c(0, 1, 0))
  if (is.null(dependence)) dependence <- placeholder
  if (is.null(heterogeneity)) heterogeneity <- placeholder
  if (is.null(correlation)) correlation <- placeholder
  profiles <- data@profiles
  storage.mode(profiles) <- "double"
  list(reference = code, sens_fixed = as.integer(sens_fixed),
       spec_fixed = as.integer(spec_fixed), sens_value = sens_value,
       spec_value = spec_value, sens_params = sens_params, spec_params = spec_params,
       K = ncol(profiles), profiles = unname(profiles),
       dependence_family = dependence$family, dependence_params = dependence$params,
       heterogeneity_family = heterogeneity$family,
       heterogeneity_params = heterogeneity$params,
       correlation_family = correlation$family, correlation_params = correlation$params)
}

S7::method(stan_program, saturated) <- function(model) "saturated"

S7::method(stan_data, list(saturated, mar)) <- function(model, verification, data) {
  saturated_data(model, data)
}

# In the saturated model beta only links the proportion of diseased among the
# unverified to that among the verified (specification, Proposition 7.2).
S7::method(stan_data, list(saturated, mnar)) <- function(model, verification, data) {
  s <- saturated_data(model, data)
  beta <- prior_code(verification@odds_ratio_prior)
  s$n_beta <- if (verification@by_profile) s$J - s$J0 else 1L
  s$beta_family <- beta$family
  s$beta_params <- beta$params
  s
}

# Data list of saturated.stan, MAR; mnar() changes only the last three elements.
saturated_data <- function(model, data) {
  J <- length(data@n_positive)
  never <- data@never_verified
  J0 <- sum(never)

  concentration <- model@frequency_prior@concentration
  if (!length(concentration) %in% c(1L, J)) {
    stop("`frequency_prior` must have one concentration, or one per profile (", J, ").",
         call. = FALSE)
  }

  q <- as_prior_list(model@unverified_prevalence_prior, "unverified_prevalence_prior")
  if (J0 > 0L && length(q) == 0L) {
    stop("No subject is verified in the profiles ",
         paste(profile_labels(data)[never], collapse = " "), ". ",
         "The proportion of diseased in these profiles cannot be estimated from the ",
         "data: give it a prior with `saturated(unverified_prevalence_prior = )`, ",
         "for example with elicit_beta().", call. = FALSE)
  }
  q <- lapply(q_priors(q, J0, "unverified_prevalence_prior"), prior_code)
  verified <- prior_code(model@verified_prior)
  prevalence <- prior_code(model@positive_prior)

  list(
    prior_only = 0L,
    J = J,
    n1 = data@n_positive,
    n0 = data@n_negative,
    u = data@n_unverified,
    frequency_concentration = rep_len(concentration, J),
    verified_family = verified$family,
    verified_params = verified$params,
    prevalence_family = prevalence$family,
    prevalence_params = prevalence$params,
    J0 = J0,
    # as.array(): rstan needs arrays of length 1 to be arrays
    q_family = as.array(vapply(q, `[[`, integer(1), "family")),
    q_params = matrix(as.double(unlist(lapply(q, `[[`, "params"))), J0, 3, byrow = TRUE),
    n_beta = 0L,
    beta_family = 1L,
    beta_params = c(0, 1, 0)
  )
}

# One prior, or a list with one prior per never-verified profile, as a list of
# length J0.
q_priors <- function(q, J0, argument) {
  if (J0 == 0L) return(list())
  if (length(q) > 1L && length(q) != J0) {
    stop("`", argument, "` must be one prior, or a list with one prior ",
         "per never-verified profile (", J0, ").", call. = FALSE)
  }
  rep_len(q, J0)
}

S7::method(stan_program, loglinear) <- function(model) "loglinear"

S7::method(stan_data, list(loglinear, mar)) <- function(model, verification, data) {
  loglinear_data(model, data)
}

S7::method(stan_data, list(loglinear, mnar)) <- function(model, verification, data) {
  structured_mnar(loglinear_data(model, data), verification, data)
}

# In the structured models beta enters the verification probabilities, with
# one intercept per verified profile (specification, section 6.1). The data
# lists of loglinear.stan and random_effects.stan share these elements.
structured_mnar <- function(s, verification, data) {
  # A profile with subjects but none verified has no intercept: lambda = 0 for
  # both classes, so for it the model is not MNAR (validation: frequent with
  # intercepts far from 0)
  unverified <- data@never_verified & data@n_unverified > 0L
  if (any(unverified)) {
    warning("Under `mnar()`, profiles with subjects but no verified subject are ",
            "treated as never verified, with verification probability fixed at 0 ",
            "for diseased and healthy subjects: ",
            paste(profile_labels(data)[unverified], collapse = " "), ".", call. = FALSE)
  }
  alpha <- prior_code(verification@intercepts_prior)
  beta <- prior_code(verification@odds_ratio_prior)
  s$mnar <- 1L
  s$n_beta <- if (verification@by_profile) sum(!data@never_verified) else 1L
  s$alpha_family <- alpha$family
  s$alpha_params <- alpha$params
  s$beta_family <- beta$family
  s$beta_params <- beta$params
  s
}

structured_mar <- list(prior_only = 0L, mnar = 0L, n_beta = 0L, beta_value = 0,
                       alpha_family = 1L, alpha_params = c(0, 1, 0),
                       beta_family = 1L, beta_params = c(0, 1, 0))

# Data list of loglinear.stan, MAR.
loglinear_data <- function(model, data) {
  K <- length(data@tests)
  if (model@interaction_order > K) {
    stop("`interaction_order` (", model@interaction_order, ") cannot exceed the ",
         "number of tests (", K, ").", call. = FALSE)
  }
  X <- design_matrix(data@profiles, model@interaction_order)
  prevalence <- prior_code(model@prevalence_prior)
  interaction <- prior_code(model@interactions_prior)
  c(list(
    J = nrow(X), P = ncol(X), X = unname(X),
    order = as.array(attr(X, "order")),
    n1 = data@n_positive, n0 = data@n_negative, u = data@n_unverified,
    prevalence_family = prevalence$family, prevalence_params = prevalence$params,
    K = K, interaction_family = interaction$family, interaction_params = interaction$params
  ), accuracy_priors(model, K, stan_prior_families[["beta"]]), structured_mar)
}

# Stan codes of sensitivity_prior and specificity_prior, which are beta priors
# on Se_k and Sp_k: `family` is the beta family on the logit (loglinear.stan) or
# on the probit (random_effects.stan). Row 1 is the healthy class, whose
# parameter represents 1 - Sp_k, so the shapes are swapped; row 2 the diseased.
accuracy_priors <- function(model, K, family) {
  per_test <- function(argument) {
    p <- as_prior_list(S7::prop(model, argument), argument)
    if (length(p) != 1L && length(p) != K) {
      stop("`", argument, "` must be one prior, or a list with one prior per test (",
           K, ").", call. = FALSE)
    }
    rep_len(unname(p), K)
  }
  sp <- per_test("specificity_prior")
  se <- per_test("sensitivity_prior")
  params <- array(0, c(2L, K, 3L))
  for (k in seq_len(K)) {
    params[1L, k, 1:2] <- c(sp[[k]]@shape2, sp[[k]]@shape1)
    params[2L, k, 1:2] <- c(se[[k]]@shape1, se[[k]]@shape2)
  }
  list(accuracy_family = matrix(family, 2L, K), accuracy_params = params)
}

# Design matrix X_m (specification, section 5.2): one column per subset S of at
# most m tests, by size, with x_S(t) = prod over k in S of t_k. Columns are
# named "A", "A:B", ...; attribute "order" is the size of each subset.
design_matrix <- function(profiles, m) {
  K <- ncol(profiles)
  subsets <- unlist(lapply(seq_len(m), function(s) utils::combn(K, s, simplify = FALSE)),
                    recursive = FALSE)
  X <- vapply(subsets, function(S) as.numeric(apply(profiles[, S, drop = FALSE], 1, prod)),
              numeric(nrow(profiles)))
  X <- matrix(X, nrow = nrow(profiles))
  colnames(X) <- vapply(subsets, function(S) paste(colnames(profiles)[S], collapse = ":"),
                        character(1))
  attr(X, "order") <- lengths(subsets)
  X
}

S7::method(stan_program, random_effects) <- function(model) "random_effects"

S7::method(stan_data, list(random_effects, mar)) <- function(model, verification, data) {
  random_effects_data(model, data)
}

S7::method(stan_data, list(random_effects, mnar)) <- function(model, verification, data) {
  structured_mnar(random_effects_data(model, data), verification, data)
}

# Data list of random_effects.stan, MAR.
random_effects_data <- function(model, data) {
  K <- length(data@tests)
  if (K < 2L) {
    stop("The random effects model needs at least two tests.", call. = FALSE)
  }
  gh <- gauss_hermite(model@quad_nodes)
  prevalence <- prior_code(model@prevalence_prior)
  loadings <- prior_code(model@loadings_prior)
  c(list(
    J = nrow(data@profiles), K = K, profiles = unname(data@profiles * 1),
    positive_loadings = as.integer(model@positive_loadings),
    Q = length(gh$nodes), nodes = gh$nodes, log_weights = log(gh$weights),
    n1 = data@n_positive, n0 = data@n_negative, u = data@n_unverified,
    prevalence_family = prevalence$family, prevalence_params = prevalence$params,
    loadings_family = loadings$family, loadings_params = loadings$params
  ), accuracy_priors(model, K, stan_prior_families[["probit_beta"]]), structured_mar)
}

# Gauss-Hermite quadrature for the standard normal distribution (Golub-Welsch):
# the nodes are the eigenvalues of the Jacobi matrix of the probabilists'
# Hermite polynomials, the weights the squared first components of the
# eigenvectors. sum(weights * f(nodes)) approximates E f(Z), Z ~ N(0, 1).
gauss_hermite <- function(n) {
  jacobi <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  jacobi[cbind(1:(n - 1L), 2:n)] <- off
  jacobi[cbind(2:n, 1:(n - 1L))] <- off
  e <- eigen(jacobi, symmetric = TRUE)
  list(nodes = rev(e$values), weights = rev(e$vectors[1, ]^2))
}

# Profile probabilities theta_d of one class of the random effects model, as
# log_profiles() in random_effects.stan: for each profile t,
# sum over q of w_q prod over k of Phi(x_qk)^t_k Phi(-x_qk)^(1 - t_k), with
# x_qk = a_k + b_k z_q. `gh` is the result of gauss_hermite().
re_profiles <- function(profiles, a, b, gh) {
  x <- outer(gh$nodes, b) + rep(a, each = length(gh$nodes))      # Q x K
  log_terms <- profiles %*% t(stats::pnorm(x, log.p = TRUE)) +
    (1 - profiles) %*% t(stats::pnorm(-x, log.p = TRUE))         # J x Q
  drop(exp(log_terms) %*% gh$weights)
}

# Largest absolute difference between the profile probabilities computed with
# quad_nodes and with 2 * quad_nodes Gauss-Hermite nodes. `a` and `b` are
# arrays draws x 2 x K of intercepts and loadings (class 1 healthy, 2 diseased,
# as in random_effects.stan); `profiles` is the J x K matrix of 0/1 profiles.
quadrature_error <- function(a, b, profiles, quad_nodes) {
  gh <- gauss_hermite(quad_nodes)
  gh2 <- gauss_hermite(2L * quad_nodes)
  error <- 0
  for (s in seq_len(dim(a)[1])) {
    for (d in 1:2) {
      error <- max(error, abs(re_profiles(profiles, a[s, d, ], b[s, d, ], gh) -
                                re_profiles(profiles, a[s, d, ], b[s, d, ], gh2)))
    }
  }
  error
}

# Post-fit check of the quadrature of a random effects fit: on n_draws draws
# evenly spaced over all chains, compares quad_nodes and 2 * quad_nodes nodes
# and warns if the profile probabilities differ by more than `tolerance`.
# `draws` must contain the variables a[d,k] and b[d,k]. Returns the largest
# difference, invisibly.
quadrature_check <- function(draws, profiles, quad_nodes, n_draws = 200L,
                             tolerance = 1e-4) {
  m <- unclass(posterior::as_draws_matrix(posterior::subset_draws(draws, c("a", "b"))))
  K <- ncol(profiles)
  rows <- unique(round(seq(1, nrow(m), length.out = min(n_draws, nrow(m)))))
  coefficients <- function(name) {
    columns <- paste0(name, "[", rep(1:2, K), ",", rep(seq_len(K), each = 2L), "]")
    array(m[rows, columns, drop = FALSE], c(length(rows), 2L, K))
  }
  error <- quadrature_error(coefficients("a"), coefficients("b"), profiles, quad_nodes)
  if (error > tolerance) {
    warning(sprintf(paste0(
      "The Gauss-Hermite quadrature with %d nodes may be inaccurate for the ",
      "loadings of this fit: on %d posterior draws, the profile probabilities ",
      "differ by up to %s from those computed with %d nodes. Refit with ",
      "`random_effects(quad_nodes = %d)`."),
      quad_nodes, length(rows), format(signif(error, 2)), 2L * quad_nodes,
      2L * quad_nodes), call. = FALSE)
  }
  invisible(error)
}
