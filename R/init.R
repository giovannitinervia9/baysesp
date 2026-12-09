# Initial values from another fit ----------------------------------------------
#
# init = fit: every model gives the prevalence pi and the probabilities
# theta_{d,t} of the profiles (and, with an imperfect reference with priors,
# its marginal accuracy). One posterior draw per chain of these common
# quantities is translated into the parameters of the Stan program of the new
# model; parameters with no counterpart start as in the automatic
# initialisation (beta = 0, reference from its priors, small loadings).

# List of initial values, one per chain, for `model` on `data` from `source`.
init_from_fit <- function(source, model, data, sdata, program, chains, seed) {
  if (!same_data(source@data, data)) {
    stop("`init` must be a model fitted to the same data.", call. = FALSE)
  }
  d <- core_draws(source)
  n <- length(d$prevalence)
  rows <- seeded_sample(seed, n, chains)
  m <- unclass(posterior::as_draws_matrix(source@draws))
  lapply(rows, function(i) {
    start <- switch(program,
      saturated = saturated_start(d, i, data, sdata),
      loglinear = loglinear_start(d, i, sdata),
      random_effects = random_start(d, i, m, source, sdata))
    c(start, verification_start(program, sdata),
      if (isTRUE(sdata$reference >= 2L)) reference_start(m, i, source, model, sdata))
  })
}

# Same tests and the same counts.
same_data <- function(a, b) {
  identical(a@tests, b@tests) && identical(a@n_positive, b@n_positive) &&
    identical(a@n_negative, b@n_negative) && identical(a@n_unverified, b@n_unverified)
}

# One draw per chain, chosen with `seed` without changing the random state of R.
seeded_sample <- function(seed, n, chains) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  sample.int(n, chains, replace = n < chains)
}

clip <- function(p, eps = 1e-6) pmin(pmax(p, eps), 1 - eps)

# saturated.stan: omega, logit_v, logit_phi1, logit_q. With beta = 0 (MAR, or
# the start of MNAR) the proportion of diseased among the verified of a profile
# equals that of the whole profile, pi theta_{1,t} / omega_t.
saturated_start <- function(d, i, data, sdata) {
  pi1 <- d$prevalence[i]
  omega <- pi1 * d$theta_diseased[i, ] + (1 - pi1) * d$theta_healthy[i, ]
  psi <- clip(pi1 * d$theta_diseased[i, ] / omega)
  omega <- (omega + 1e-6) / sum(omega + 1e-6)   # inside the simplex
  never <- data@never_verified
  out <- list(omega = omega, logit_phi1 = as.array(stats::qlogis(psi[!never])),
              logit_q = as.array(stats::qlogis(psi[never])))
  if (!isTRUE(sdata$complete == 1L)) {
    verified <- (data@n_positive + data@n_negative)[!never]
    out$logit_v <- as.array(stats::qlogis((verified + 0.5) /
                                             (verified + data@n_unverified[!never] + 1)))
  }
  out
}

# loglinear.stan: theta_d = softmax(X eta_d), so eta_d is the projection of
# log theta_d on the columns of X (with an intercept for the normalising
# constant): exact at the largest order, the closest fit at lower orders.
loglinear_start <- function(d, i, sdata) {
  X1 <- cbind(1, sdata$X)
  eta <- function(theta) as.array(qr.solve(X1, log(pmax(theta, 1e-8)))[-1])
  list(logit_prevalence = stats::qlogis(clip(d$prevalence[i])),
       eta0 = eta(d$theta_healthy[i, ]), eta1 = eta(d$theta_diseased[i, ]))
}

# random_effects.stan: m_{d,k} = Phi^-1(P(T_k = 1 | D = d)), the marginal
# probits, exact; the loadings from the source if it is a random effects model
# with the same constraint, otherwise 0.3.
random_start <- function(d, i, m, source, sdata) {
  profiles <- sdata$profiles
  K <- ncol(profiles)
  marg <- function(theta) stats::qnorm(clip(as.vector(theta %*% profiles)))
  b <- matrix(0.3, 2, K)
  if (S7::S7_inherits(source@model, random_effects) &&
      all(paste0("b[", rep(1:2, K), ",", rep(seq_len(K), each = 2), "]") %in% colnames(m))) {
    for (dd in 1:2) b[dd, ] <- m[i, paste0("b[", dd, ",", seq_len(K), "]")]
  }
  positive <- isTRUE(sdata$positive_loadings == 1L)
  if (positive) b <- pmax(b, 0.05) else b[, 1] <- max(b[, 1], 0.05)
  list(logit_prevalence = stats::qlogis(clip(d$prevalence[i])),
       # arrays of two vectors: matrices with one row per class (healthy, diseased)
       m = rbind(marg(d$theta_healthy[i, ]), marg(d$theta_diseased[i, ])),
       b_head = if (positive) b else b[, 1, drop = FALSE],
       b_tail = if (positive) matrix(0, 2, 0) else b[, -1, drop = FALSE])
}

# MNAR: verification intercepts from the observed proportions, beta = 0.
verification_start <- function(program, sdata) {
  out <- list()
  if (isTRUE(sdata$n_beta > 0L)) out$beta <- as.array(rep(0, sdata$n_beta))
  if (program != "saturated" && isTRUE(sdata$mnar == 1L)) {
    verified <- sdata$n1 + sdata$n0
    keep <- verified > 0L
    out$alpha <- as.array(stats::qlogis((verified[keep] + 0.5) /
                                          (verified[keep] + sdata$u[keep] + 1)))
  }
  out
}

# Imperfect reference with priors: the marginal accuracy of the source (its
# draw, or its fixed values), otherwise the prior means (reference_init()).
reference_start <- function(m, i, source, model, sdata) {
  r <- source@model@reference
  se <- sp <- NULL
  if (all(c("reference_sensitivity", "reference_specificity") %in% colnames(m))) {
    se <- m[i, "reference_sensitivity"]
    sp <- m[i, "reference_specificity"]
  } else if (S7::S7_inherits(r, imperfect) && !is.null(r@sensitivity)) {
    se <- r@sensitivity
    sp <- r@specificity
  }
  reference_init(model@reference, sdata$K, sdata$J, se, sp)
}
