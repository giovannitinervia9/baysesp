#' @include models.R data.R generics.R
NULL

#' Bayesian estimation of the accuracy of diagnostic tests
#'
#' Fits a Bayesian model for the sensitivity and specificity of one or more
#' binary tests when not all subjects have been verified with the reference
#' standard (Baker, 1995; Buzoianu and Kadane, 2008; Martinez et al., 2006). The objects of the model classes passed to `model` contain the
#' specification of the priors, of the verification mechanism and of the
#' accuracy of the reference standard.
#'
#' @details
#' The posterior distribution of the parameters of `model`, given `data`, is
#' approximated with the No-U-Turn sampler of Stan, a form of Hamiltonian Monte
#' Carlo that adapts its step size and mass matrix during the warmup iterations (Carpenter et al., 2017).
#' The likelihood and the priors are coded in a Stan program specific to the
#' model class and to the verification mechanism. Each chain runs
#' `iter_warmup` warmup iterations, which are discarded, followed by
#' `iter_sampling` sampling iterations, which are kept as draws. The draws
#' therefore form `chains * iter_sampling` joint samples of the parameters of
#' the model, and every quantity reported by the package is computed from them.
#'
#' With `model = random_effects()`, the probabilities of the response profiles
#' are integrals over a latent normal variable, computed by Gauss-Hermite
#' quadrature with `quad_nodes` nodes, and the error of the quadrature grows
#' with the loadings. After sampling, `baysesp()` takes 200 draws evenly spaced
#' over all the chains and recomputes these probabilities with `quad_nodes` and
#' with twice as many nodes. If they differ by more than \eqn{10^{-4}} in some
#' draw, it gives a warning that reports the largest difference and suggests
#' refitting with twice the nodes, such as
#' `model = random_effects(quad_nodes = 64)`.
#'
#' @param data A `baysesp_data` object, created by [baysesp_data()], with the
#'   results of the tests and the verification and result of the reference
#'   standard of each subject. Any other object gives an error.
#' @param model An accuracy model: an object created by one of the model
#'   constructors [saturated()], [loglinear()] or [random_effects()]. It holds
#'   the priors on the model parameters, the verification mechanism
#'   (`verification = mar()` or `verification = mnar()`) and the reference
#'   standard (`reference = perfect()` or `reference = imperfect()`) given to
#'   the constructor. Default `saturated()`, with MAR verification and a
#'   reference standard without errors. Any other object gives an error.
#' @param backend Stan interface, a single value: `"rstan"` (default) or
#'   `"cmdstanr"`. With `"rstan"` (Stan Development Team, 2025), the Stan programs are the ones compiled when
#'   the package is installed, so nothing is compiled at run time. With
#'   `"cmdstanr"`, each program is compiled the first time it is used and the
#'   executable is kept in the user cache directory, so the first run is slower
#'   and later runs reuse the compiled program. If `cmdstanr` or CmdStan is not
#'   available, `"rstan"` is used and a message is printed. The `backend` element
#'   of the result reports the backend that was actually used. Any other value
#'   gives an error.
#' @param chains Positive integer, the number of Markov chains, which run
#'   independently. Default `4`.
#' @param iter_warmup Positive integer, the number of warmup iterations of each
#'   chain. The warmup iterations adapt the sampler and are then discarded.
#'   Default `1000`.
#' @param iter_sampling Positive integer, the number of sampling iterations of
#'   each chain, kept as draws. Default `1000`, which gives `chains * 1000`
#'   draws in total.
#' @param cores Positive whole number, the number of chains run in parallel.
#'   Default `getOption("mc.cores", 1L)`, so `options(mc.cores = 4)` set
#'   once runs four chains at the same time. Passed as `cores` to
#'   [rstan::sampling()] and as `parallel_chains` to `cmdstanr`.
#' @param adapt_delta `NULL` (default) or a single number in (0, 1), the target
#'   acceptance rate of the sampler: larger values give smaller steps, fewer
#'   divergent transitions and slower sampling. With `NULL` it is 0.95 for
#'   [saturated()] (see the `positive_prior` argument of [saturated()]), 0.99
#'   with `reference = imperfect(dependence = "test")` or
#'   `imperfect(dependence = "profile")` for every model, since the layer of the
#'   reference standard otherwise gives divergent transitions (the fit takes
#'   about 1.5 to 3 times longer), and the Stan default 0.8 otherwise.
#' @param max_treedepth Positive whole number, the largest depth of the trees of
#'   the No-U-Turn sampler. Default `10`, the Stan default; raise it when the
#'   sampler warns that the maximum tree depth was reached.
#' @param init Initial values of the chains:
#'   * `NULL` (default): Stan's random initial values, except that with
#'     [loglinear()] and [random_effects()], under `verification = mnar()` or
#'     with `reference = imperfect()`, the chains start from the posterior means
#'     of a short fit of the same model with `verification = mar()` and
#'     `reference = perfect()`, which keeps them away from a mode with the
#'     disease labels exchanged;
#'   * a model fitted with [baysesp()] to the same data, of any kind: each chain
#'     starts from a different posterior draw of the prevalence and of the
#'     probabilities of the profiles among the diseased and among the healthy
#'     (and of the accuracy of an imperfect reference standard), translated into
#'     the parameters of `model`; parameters with no counterpart start as with
#'     `NULL` (odds ratio of verification 1, reference standard at its prior
#'     means, small loadings). Useful to fit a difficult model, or to refit
#'     with other priors, starting from a model already fitted;
#'   * a list or a function, passed to the backend as its `init` argument.
#' @param progress `TRUE` or `FALSE` (default): whether to print the progress of
#'   the chains, about every 10% of the iterations. With `backend = "rstan"`
#'   and `cores` larger than 1 the chains run in separate processes, whose
#'   output does not reach the R console (in RStudio it is shown in the Viewer
#'   pane): use `cores = 1` or `backend = "cmdstanr"` to follow it in the
#'   console.
#' @param seed `NULL` (default) or a single whole number between `0` and
#'   `2147483647`. If `NULL`, a seed is drawn from the random number generator
#'   of R, so that calling `set.seed()` before `baysesp()` makes the run
#'   reproducible. A number is used directly as the seed of the sampler.
#' @param ... Further arguments passed to [rstan::sampling()] when `backend` is
#'   `"rstan"` (for example `thin` or `control`; an `adapt_delta` or
#'   `max_treedepth` given in `control` takes precedence), or to the `$sample()`
#'   method of `cmdstanr` when `backend` is `"cmdstanr"` (for example `thin`).
#'   Do not repeat the arguments of `baysesp()`, which it already passes to the
#'   backend.
#'
#' @return An object of class `baysesp_fit` with the following properties:
#'
#'   * `model`: the model object given in `model`.
#'   * `data`: the `baysesp_data` object given in `data`.
#'   * `draws`: a `posterior::draws_array` with the sampling iterations only,
#'     that is `iter_sampling` iterations, `chains` chains and the variables
#'     listed below.
#'   * `backend`: the backend used, `"rstan"` or `"cmdstanr"`.
#'   * `stan_fit`: the object returned by the backend: a `stanfit` object for
#'     `"rstan"`, a `CmdStanMCMC` object for `"cmdstanr"`.
#'   * `settings`: a list with `chains`, `iter_warmup`, `iter_sampling`,
#'     `cores`, `adapt_delta` (if given), `max_treedepth`, `init` (if given,
#'     unless it is another fit), `progress`, the seed actually used and the
#'     arguments given in `...`. `update()` reuses them to fit a different
#'     model to the same data.
#'
#' The profiles are the \eqn{J = 2^K} response profiles of the \eqn{K} tests,
#' indexed in binary order: profile \eqn{j} is the pattern of results with index
#' \eqn{j = 1 + \sum_k t_k 2^{k-1}}, where \eqn{t_k = 1} for a positive result on
#' test \eqn{k} and \eqn{t_k = 0} otherwise. Profile 1 has all tests negative,
#' and the first test changes fastest. The variables in `draws` are:
#'
#' * `prevalence`: the prevalence of the disease.
#' * `theta_healthy[j]` and `theta_diseased[j]`: the probability of profile
#'   \eqn{j} among the healthy and among the diseased. Within each draw, each of
#'   the two sets sums to 1 over \eqn{j}.
#' * `omega[j]`, `v[j]` and `phi1[j]`, only for the saturated model: the
#'   probability of profile \eqn{j}, the probability of verification given
#'   profile \eqn{j}, and the probability of disease among the verified subjects
#'   with profile \eqn{j}. `v[j]` and `phi1[j]` are 0 for profiles with no
#'   verified subjects.
#' * `q[b]`: the prevalence of disease among the subjects with the \eqn{b}-th
#'   profile that has no verified subjects. Present only if some profile has no
#'   verified subjects.
#' * `beta`: the log odds ratio of verification between diseased and healthy
#'   subjects with the same profile, present only with MNAR verification (Kosinski and Barnhart, 2003). Without
#'   `by_profile = TRUE` it is a single value. With `by_profile = TRUE` there is
#'   one value, named `beta[i]`, for each profile with verified subjects, in
#'   binary order.
#' * `alpha[i]`, only for [loglinear()] and [random_effects()] with MNAR
#'   verification: the log odds of verification of the healthy subjects with
#'   the \eqn{i}-th profile that has verified subjects, in binary order.
#'
#' With `reference = imperfect()`, where \eqn{s_{d,t} = P(R = 1 \mid D = d, T = t)}
#' is the probability of a positive result of the reference standard \eqn{R}:
#' * `rho[j]`, only for the saturated model: the proportion of positive
#'   reference results among the verified subjects with profile \eqn{j}, 0 for
#'   profiles with no verified subjects.
#' * `reference_sensitivity` and `reference_specificity`, unless the accuracy
#'   of the reference standard is known (both values fixed, the same in every
#'   profile): its sensitivity
#'   \eqn{\sum_j \theta_{1,j} s_{1,j}} and specificity
#'   \eqn{1 - \sum_j \theta_{0,j} s_{0,j}} over all subjects.
#' * `reference_positive[d, j]`, with `dependence = "test"` or `"profile"`
#'   (and `heterogeneity_prior` other than 0):
#'   \eqn{s_{0,j}} (row 1) and \eqn{s_{1,j}} (row 2) for each profile.
#' * `reference_intercepts[d]` and `reference_dependence[d, k]`, with
#'   `dependence = "test"`: the intercepts \eqn{\mu_0}, \eqn{\mu_1} and the log
#'   odds ratios \eqn{\gamma_{d,k}} between the reference standard and test
#'   \eqn{k}, row 1 for the healthy and row 2 for the diseased.
#' * `reference_location[d]`, `reference_heterogeneity[d]` and
#'   `reference_correlation`, with `dependence = "profile"`: \eqn{m_0},
#'   \eqn{m_1} (the logit of the typical specificity and sensitivity),
#'   \eqn{\tau_0}, \eqn{\tau_1} (their standard deviations across profiles) and
#'   \eqn{r} (their correlation).
#'
#' The parameters of the reference standard given as fixed numbers in
#' `imperfect()` are saved at their fixed value.
#' @references
#' Baker, S. G. (1995). Evaluating multiple diagnostic tests with partial verification. *Biometrics*, 51(1), 330–337. \doi{10.2307/2533339}
#'
#' Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias in diagnostic test evaluation: A Bayesian approach. *Statistics in Medicine*, 27(13), 2453–2473. \doi{10.1002/sim.3099}
#'
#' Carpenter, B., Gelman, A., Hoffman, M. D., Lee, D., Goodrich, B., Betancourt, M., Brubaker, M., Guo, J., Li, P. and Riddell, A. (2017). Stan: A probabilistic programming language. *Journal of Statistical Software*, 76(1), 1–32. \doi{10.18637/jss.v076.i01}
#'
#' Kosinski, A. S. and Barnhart, H. X. (2003). Accounting for nonignorable verification bias in assessment of diagnostic tests. *Biometrics*, 59(1), 163–171. \doi{10.1111/1541-0420.00019}
#'
#' Martinez, E. Z., Achcar, J. A. and Louzada-Neto, F. (2006). Estimators of sensitivity and specificity in the presence of verification bias: A Bayesian approach. *Computational Statistics & Data Analysis*, 51(2), 601–611. \doi{10.1016/j.csda.2005.12.021}
#'
#' Stan Development Team (2025). RStan: The R interface to Stan. R package. <https://CRAN.R-project.org/package=rstan>
#' @seealso [test_accuracy()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, seed = 1)
#' test_accuracy(fit)
#' }
#' @export
baysesp <- function(data, model = saturated(), backend = c("rstan", "cmdstanr"),
                    chains = 4, iter_warmup = 1000, iter_sampling = 1000,
                    cores = getOption("mc.cores", 1L), adapt_delta = NULL,
                    max_treedepth = 10, init = NULL, progress = FALSE,
                    seed = NULL, ...) {
  if (!S7::S7_inherits(data, baysesp_data)) {
    stop("`data` must be created with baysesp_data().", call. = FALSE)
  }
  if (!S7::S7_inherits(model, accuracy_model)) {
    stop("`model` must be a model, such as saturated().", call. = FALSE)
  }
  check_sampler(chains, cores, adapt_delta, max_treedepth, progress)
  backend <- resolve_backend(backend)
  sdata <- model_data(model, data)
  if (data@complete_verification) {
    message("Every subject is verified: the verification probabilities are 1.")
  }
  fit_stan(model, data, sdata, backend, chains, iter_warmup, iter_sampling, seed,
           cores = cores, adapt_delta = adapt_delta, max_treedepth = max_treedepth,
           init = init, progress = progress, ...)
}

# Checks the sampler settings of baysesp().
check_sampler <- function(chains, cores, adapt_delta, max_treedepth, progress) {
  whole <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) && x >= 1 && x == round(x)
  if (!whole(chains)) stop("`chains` must be a positive whole number.", call. = FALSE)
  if (!whole(cores)) stop("`cores` must be a positive whole number.", call. = FALSE)
  if (!is.null(adapt_delta) && !(is.numeric(adapt_delta) && length(adapt_delta) == 1L &&
                                   adapt_delta > 0 && adapt_delta < 1)) {
    stop("`adapt_delta` must be NULL or a single number in (0, 1).", call. = FALSE)
  }
  if (!whole(max_treedepth)) {
    stop("`max_treedepth` must be a positive whole number.", call. = FALSE)
  }
  if (!(is.logical(progress) && length(progress) == 1L && !is.na(progress))) {
    stop("`progress` must be TRUE or FALSE.", call. = FALSE)
  }
}

# Runs the Stan program of the model on a data list and returns a baysesp_fit.
fit_stan <- function(model, data, sdata, backend, chains, iter_warmup, iter_sampling,
                     seed, cores = 1L, adapt_delta = NULL, max_treedepth = 10,
                     init = NULL, progress = FALSE, ...) {
  program <- stan_program(model)
  variables <- c("prevalence", "theta_healthy", "theta_diseased",
                 if (S7::S7_inherits(model, saturated)) c("omega", "v", "phi1"),
                 if (S7::S7_inherits(model, saturated) && isTRUE(sdata$reference > 0L)) "rho",
                 # dependence parameters, for test_dependence(measure = "parameters")
                 if (S7::S7_inherits(model, loglinear) && model@interaction_order > 1L)
                   c("eta0", "eta1"),
                 if (S7::S7_inherits(model, random_effects)) "b",
                 if (isTRUE(sdata$reference >= 2L))
                   c("reference_sensitivity", "reference_specificity"),
                 if (isTRUE(sdata$reference >= 3L)) "reference_positive",
                 if (isTRUE(sdata$reference == 3L))
                   c("reference_intercepts", "reference_dependence"),
                 if (isTRUE(sdata$reference == 4L))
                   c("reference_location", "reference_heterogeneity", "reference_correlation"),
                 if (isTRUE(sdata$J0 > 0L)) "q", if (sdata$n_beta > 0L) "beta",
                 # intercepts of verification, needed by compare_models()
                 if (isTRUE(sdata$mnar == 1L) && any(sdata$n1 + sdata$n0 > 0L)) "alpha")
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  # settings reused by update() and compare_models(); an init taken from
  # another fit is not kept (the new fit would start again from it)
  settings <- c(list(chains = chains, iter_warmup = iter_warmup,
                     iter_sampling = iter_sampling, cores = cores,
                     adapt_delta = adapt_delta, max_treedepth = max_treedepth,
                     init = if (!S7::S7_inherits(init, baysesp_fit)) init,
                     progress = progress, seed = seed), list(...))
  settings <- settings[!vapply(settings, is.null, logical(1))]
  dots <- list(...)
  # Saturated model: with few verified subjects of one class in a profile, the
  # posterior of logit(phi1) has a long tail against a steep side, which gives
  # divergent transitions at the default adapt_delta = 0.8. Reference standard
  # with dependence = "test" or "profile" (levels B and C, any model): divergent
  # transitions in 13% to 90% of the fits at the defaults, in at most 2% at 0.99
  # (validation, design section 11.5)
  if (is.null(adapt_delta)) {
    adapt_delta <- if (isTRUE(sdata$reference >= 3L)) 0.99 else
      if (S7::S7_inherits(model, saturated)) 0.95 else 0.8
  }
  # progress: one line about every 10% of the iterations
  refresh <- if (progress) max(1L, (iter_warmup + iter_sampling) %/% 10L) else 0L
  if (S7::S7_inherits(init, baysesp_fit)) {
    init <- init_from_fit(init, model, data, sdata, stan_program(model), chains, seed)
  }
  # Structured models with an imperfect reference are latent class models: the
  # posterior also has a mode with the disease labels exchanged, which (R4)
  # excludes, and a chain started near it stays at the boundary Se_R + Sp_R = 1.
  # Under MNAR, also with a perfect reference, the unverified subjects can be
  # explained with the labels exchanged and a large negative beta: a mode with
  # negligible mass where chains get stuck (Baker, 1995, log-linear model of
  # order 1). The chains start from the mode of the same model with MAR
  # verification and a perfect reference, which has the right labels, with the
  # verification intercepts from the observed proportions, beta = 0 and the
  # reference from its priors. An `init` given by the user is kept.
  if (!S7::S7_inherits(model, saturated) &&
      (isTRUE(sdata$reference >= 1L) || isTRUE(sdata$mnar == 1L)) &&
      is.null(init) && !isTRUE(sdata$prior_only == 1L)) {
    init <- structured_init(model, data, sdata, program, seed)
  }
  if (!is.null(init)) dots$init <- init

  # random effects: the intercepts a[d,k] are read for the check of the
  # quadrature and not kept in the draws
  extracted <- c(variables, if (S7::S7_inherits(model, random_effects)) "a")
  if (backend == "rstan") {
    # an adapt_delta or max_treedepth in `control` takes precedence
    dots$control <- utils::modifyList(list(adapt_delta = adapt_delta,
                                           max_treedepth = max_treedepth),
                                      as.list(dots$control))
    stan_fit <- do.call(rstan::sampling, c(list(
      stanmodels[[program]], data = sdata, pars = extracted,
      chains = chains, iter = iter_warmup + iter_sampling, warmup = iter_warmup,
      seed = seed, cores = cores, refresh = refresh), dots))
    draws <- posterior::as_draws_array(rstan::extract(stan_fit, pars = extracted,
                                                      permuted = FALSE))
  } else {
    if (is.null(dots$parallel_chains)) dots$parallel_chains <- cores
    stan_fit <- do.call(cmdstan_program(program)$sample, c(list(
      data = sdata, chains = chains, iter_warmup = iter_warmup,
      iter_sampling = iter_sampling, seed = seed, refresh = refresh,
      show_messages = progress, adapt_delta = adapt_delta,
      max_treedepth = max_treedepth), dots))
    draws <- stan_fit$draws(extracted)
  }
  if (S7::S7_inherits(model, random_effects)) {
    if (!isTRUE(sdata$prior_only == 1L)) {
      quadrature_check(draws, sdata$profiles, sdata$Q)
    }
    draws <- posterior::subset_draws(draws, variables)
  }

  baysesp_fit(model = model, data = data, draws = draws, backend = backend,
              stan_fit = stan_fit, settings = settings)
}

#' @rdname baysesp
#' @usage NULL
#' @export
baysesp_fit <- S7::new_class(
  "baysesp_fit",
  properties = list(
    model = accuracy_model,
    data = baysesp_data,
    draws = S7::class_any,
    backend = S7::class_character,
    stan_fit = S7::class_any,
    settings = S7::class_list
  )
)

S7::method(print_generic, baysesp_fit) <- function(x, ...) {
  cat("<baysesp_fit> ", sub("^baysesp::", "", class(x@model)[1]), " model, ",
      toupper(sub("^baysesp::", "", class(x@model@verification)[1])),
      " verification, ", posterior::nchains(x@draws), " chains x ",
      posterior::niterations(x@draws), " draws (", x@backend, ")\n", sep = "")
  cat(convergence_line(x), "\n\n", sep = "")
  print(rbind(test_accuracy(x), odds_ratio_summary(x)), row.names = FALSE, digits = 3)
  if (S7::S7_inherits(x@model@verification, mar)) {
    cat("\nOdds ratio of verification fixed at 1 (MAR).\n")
  }
  cat(reference_note(x@model@reference))
  invisible(x)
}

# Note on a reference standard of known accuracy: the results depend on the
# values assumed for it.
reference_note <- function(reference) {
  if (!known_accuracy(reference)) return("")
  sprintf(paste0("Reference standard with sensitivity fixed at %s and specificity ",
                 "fixed at %s: the results depend on these values.\n"),
          format_number(reference@sensitivity_prior), format_number(reference@specificity_prior))
}

# One line with the worst R-hat and ESS over all saved variables and the number
# of divergent transitions; constant variables (R-hat NA) are skipped.
convergence_line <- function(fit) {
  d <- convergence(fit)
  sprintf("Convergence: max R-hat %s, min bulk ESS %s, min tail ESS %s, %s divergent transitions",
          formatC(d$max_rhat, digits = 3, format = "f"),
          formatC(d$min_ess_bulk, digits = 0, format = "f"),
          formatC(d$min_ess_tail, digits = 0, format = "f"), d$divergent)
}

# Worst convergence diagnostics as a one-row data frame (NA if not available).
convergence <- function(fit) {
  d <- posterior::summarise_draws(fit@draws, "rhat", "ess_bulk", "ess_tail")
  worst <- function(v, fun) {
    v <- v[is.finite(v)]
    if (length(v) == 0L) NA_real_ else fun(v)
  }
  data.frame(max_rhat = worst(d$rhat, max), min_ess_bulk = worst(d$ess_bulk, min),
             min_ess_tail = worst(d$ess_tail, min), divergent = divergent_transitions(fit))
}

#' Fit a different model to the same data
#'
#' Fits a new model to the data of a model already fitted with [baysesp()],
#' with the same backend and the same sampling settings (number of chains,
#' warmup and sampling iterations, seed, and the further arguments given to
#' `baysesp()`). Only the model changes: its class, its priors or its
#' verification mechanism. This is the usual way to fit the alternative models
#' given to [compare_models()].
#'
#' @param object A model fitted with [baysesp()].
#' @param model The new model: an object created by [saturated()],
#'   [loglinear()] or [random_effects()], with its priors, its verification
#'   mechanism (`verification = mar()` or `verification = mnar()`) and its
#'   reference standard (`reference = perfect()` or `reference = imperfect()`). Default
#'   `object@model`, the model of `object`, which fits the same model again.
#' @param ... Sampling settings that replace those of `object`, with the names
#'   of the arguments of [baysesp()]: `backend`, `chains`, `iter_warmup`,
#'   `iter_sampling`, `cores`, `adapt_delta`, `max_treedepth`, `init`,
#'   `progress`, `seed`, or further arguments for the backend. For example
#'   `update(fit, model = loglinear(2), init = fit)` starts the new chains from
#'   the draws of `fit`.
#'   Settings that are not given are those used for `object`; the seed, if
#'   `object` was fitted with `seed = NULL`, is the one drawn at that time.
#' @return A new `baysesp_fit` object, as returned by [baysesp()].
#' @seealso [baysesp()], [compare_models()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, seed = 1)
#' fit_ci <- update(fit, model = loglinear(interaction_order = 1))
#' fit_ci
#' }
#' @name update.baysesp_fit
#' @usage \method{update}{baysesp_fit}(object, model = object@model, ...)
NULL

# Named functions (here and for summary()), so that R CMD check finds the documented methods
#' @export
#' @noRd
update.baysesp_fit <- function(object, model = object@model, ...) {
  args <- utils::modifyList(c(list(backend = object@backend), object@settings), list(...))
  do.call(baysesp, c(list(data = object@data, model = model), args))
}
S7::method(update_generic, baysesp_fit) <- update.baysesp_fit

#' Summary of a fitted model
#'
#' Collects in one object what describes a model fitted with [baysesp()]: the
#' model and its verification mechanism, the priors, the profiles of test
#' results with no verified subject, the convergence diagnostics of the
#' sampler and the posterior summaries of the accuracy of the tests.
#'
#' @details The convergence diagnostics are computed over all the variables
#'   saved in the draws (variables that are constant, such as the verified
#'   fraction of a never-verified profile, are skipped): the largest
#'   split-\eqn{\hat{R}}, which should be below 1.01, the smallest bulk and tail
#'   effective sample sizes, which should be at least 100 per chain (Vehtari et
#'   al., 2021), and the number of divergent transitions after warmup, which
#'   should be 0: divergences mean that the sampler could not explore some
#'   region of the posterior, and the draws may be biased.
#'
#' @param object A model fitted with [baysesp()].
#' @param level Probability of the credible intervals in `accuracy`, a single
#'   number in (0, 1). Default `0.95`.
#' @param ... Not used.
#' @return A list of class `fit_summary`, with a `print()` method, with the
#'   elements:
#'   * `model`: a description of the model, such as
#'     `"log-linear model of order 1"`.
#'   * `verification`: `"MAR"` or `"MNAR"`, followed by
#'     `"(one odds ratio per profile)"` with `by_profile = TRUE`.
#'   * `reference`: the reference standard, `"perfect"` or a description of
#'     `imperfect()` with its fixed values or its dependence.
#'   * `priors`: a data frame with the name of each argument that holds a
#'     prior (`argument`) and the prior (`prior`). The prior on the
#'     proportion of diseased in the never-verified profiles has one row per
#'     never-verified profile, named after it, such as
#'     `"unverified_prevalence_prior (0,1)"`. The priors of the
#'     verification mechanism are included when they are used, with the name
#'     of the argument of `mnar()`: `"mnar(odds_ratio_prior)"` with
#'     `verification = mnar()`, and `"mnar(intercepts_prior)"` with
#'     `verification = mnar()` in the log-linear and random effects models.
#'     The priors of `imperfect()` are named in the same way, such as
#'     `"imperfect(sensitivity_prior)"`.
#'   * `never_verified`: the never-verified profiles, written as `"(0,1)"`,
#'     or a character vector of length 0.
#'   * `diagnostics`: a one-row data frame with `chains`, `draws` (per chain),
#'     `backend`, `max_rhat`, `min_ess_bulk`, `min_ess_tail` and `divergent`
#'     (number of divergent transitions; `NA` if not available).
#'   * `accuracy`: the result of [test_accuracy()], with the odds ratio of
#'     verification added under `verification = mnar()`.
#'   * `note`: with fixed values of the sensitivity and specificity of the
#'     reference standard, a sentence that reports them; otherwise `NULL`.
#'   * `level`: the value of `level`.
#' @references
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Bürkner, P.-C. (2021). Rank-normalization, folding, and localization: An improved \eqn{\hat{R}} for assessing convergence of MCMC (with discussion). *Bayesian Analysis*, 16(2), 667–718. \doi{10.1214/20-BA1221}
#' @seealso [baysesp()], [test_accuracy()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, seed = 1)
#' summary(fit)
#' }
#' @name summary.baysesp_fit
#' @usage \method{summary}{baysesp_fit}(object, level = 0.95, ...)
NULL

#' @export
#' @noRd
summary.baysesp_fit <- function(object, level = 0.95, ...) {
  check_level(level)
  model <- object@model
  verification <- model@verification
  props <- S7::props(model)
  never <- object@data@never_verified
  priors <- unlist(lapply(names(props)[endsWith(names(props), "_prior")], function(p) {
    if (p != "unverified_prevalence_prior" || !any(never)) return(as_prior_list(props[[p]], p))
    # one row per never-verified profile, named after it
    q <- q_priors(unname(as_prior_list(props[[p]], p)), sum(never), p)
    stats::setNames(q, paste0(p, " ", profile_labels(object@data)[never]))
  }))
  if (S7::S7_inherits(verification, mnar)) {
    # named as given to mnar(), so they are not confused with the model's priors
    priors <- c(priors, list("mnar(odds_ratio_prior)" = verification@odds_ratio_prior),
                if (!S7::S7_inherits(model, saturated))
                  list("mnar(intercepts_prior)" = verification@intercepts_prior))
  }
  reference <- model@reference
  if (S7::S7_inherits(reference, imperfect)) {
    rp <- S7::props(reference)
    rp <- rp[vapply(rp, S7::S7_inherits, logical(1), prior_distribution)]
    if (length(rp)) priors <- c(priors, stats::setNames(rp, paste0("imperfect(", names(rp), ")")))
  }
  structure(list(
    model = sub("^<[^>]+> ", "", utils::capture.output(print(model))[1]),
    verification = paste0(toupper(class_label(verification)),
                          if (isTRUE(S7::prop_exists(verification, "by_profile")) &&
                              verification@by_profile) " (one odds ratio per profile)"),
    reference = reference_label(reference),
    priors = data.frame(argument = names(priors),
                        prior = vapply(priors, prior_label, character(1)), row.names = NULL),
    never_verified = profile_labels(object@data)[object@data@never_verified],
    diagnostics = cbind(data.frame(chains = posterior::nchains(object@draws),
                                   draws = posterior::niterations(object@draws),
                                   backend = object@backend), convergence(object)),
    accuracy = rbind(test_accuracy(object, level), odds_ratio_summary(object, level)),
    note = if (nzchar(reference_note(reference))) reference_note(reference),
    level = level
  ), class = "fit_summary")
}
S7::method(summary_generic, baysesp_fit) <- summary.baysesp_fit

class_label <- function(x) sub("^baysesp::", "", class(x)[1])

#' @export
print.fit_summary <- function(x, ...) {
  d <- x$diagnostics
  cat("Model:          ", x$model, "\n",
      "Verification:   ", x$verification, "\n",
      "Reference:      ", x$reference, "\n",
      "Never verified: ", if (length(x$never_verified) == 0L) "none" else
        paste(x$never_verified, collapse = " "), "\n\nPriors:\n", sep = "")
  for (i in seq_len(nrow(x$priors))) {
    cat("  ", format(x$priors$argument, width = max(nchar(x$priors$argument)))[i],
        "  ", x$priors$prior[i], "\n", sep = "")
  }
  cat("\nSampling: ", d$chains, " chains x ", d$draws, " draws (", d$backend, ")\n",
      "  max R-hat ", formatC(d$max_rhat, digits = 3, format = "f"),
      ", min bulk ESS ", formatC(d$min_ess_bulk, digits = 0, format = "f"),
      ", min tail ESS ", formatC(d$min_ess_tail, digits = 0, format = "f"),
      ", divergent transitions ", d$divergent, "\n\n",
      "Accuracy (", 100 * x$level, "% credible intervals):\n", sep = "")
  print(x$accuracy, row.names = FALSE, digits = 3)
  if (!is.null(x$note)) cat("\n", x$note, sep = "")
  invisible(x)
}

divergent_transitions <- function(fit) {
  s <- fit@stan_fit
  if (inherits(s, "stanfit")) return(rstan::get_num_divergent(s))
  if (inherits(s, "CmdStanMCMC")) {
    return(sum(s$diagnostic_summary("divergences", quiet = TRUE)$num_divergent))
  }
  NA_integer_
}

# Posterior summary of the odds ratio of verification (exp(beta)), estimated
# only with MNAR verification and never identified by the data.
odds_ratio_summary <- function(fit, level = 0.95) {
  if (!any(grepl("^beta(\\[|$)", posterior::variables(fit@draws)))) return(NULL)
  b <- unclass(posterior::as_draws_matrix(posterior::subset_draws(fit@draws, "beta")))
  or <- exp(b)
  colnames(or) <- if (ncol(or) == 1L) "odds_ratio" else sub("^beta", "odds_ratio", colnames(b))
  summarise_draws(or, level, identified = FALSE)
}

# Prevalence and distributions of the profiles, the parameters shared by all
# models, as a vector and two draws x profiles matrices.
core_draws <- function(fit) {
  m <- unclass(posterior::as_draws_matrix(fit@draws))
  J <- nrow(fit@data@profiles)
  list(
    prevalence = unname(m[, "prevalence"]),
    theta_healthy = unname(m[, paste0("theta_healthy[", seq_len(J), "]"), drop = FALSE]),
    theta_diseased = unname(m[, paste0("theta_diseased[", seq_len(J), "]"), drop = FALSE])
  )
}

# Initial values for a structured model with an imperfect reference or MNAR
# verification, as a function of the chain: the posterior means of a short fit
# of the same model with MAR verification and a perfect reference, which has
# the right labels (rstan, also with cmdstanr, since rstan is always
# installed), with the unconstrained parameters moved by a small amount that
# differs between chains. Under MNAR the intercepts alpha are the logits of the
# observed verification proportions of the verified profiles (with 0.5 added to
# the counts, so that they stay finite) and beta is 0; the parameters of the
# reference come from reference_init(). rstan::optimizing() would be faster but
# fails on these programs (rstan 2.36).
structured_init <- function(model, data, sdata, program, seed) {
  pilot_data <- utils::modifyList(sdata, list(reference = 0L, mnar = 0L, n_beta = 0L))
  parameters <- switch(program,
    loglinear = c("logit_prevalence", "eta0", "eta1"),
    random_effects = c("logit_prevalence", "m", "b_head", "b_tail"))
  pilot <- suppressWarnings(rstan::sampling(
    stanmodels[[program]], data = pilot_data, pars = parameters, chains = 1,
    iter = 300, warmup = 250, seed = seed, refresh = 0))
  draws <- rstan::extract(pilot, pars = parameters)
  # posterior means with the dimensions of each variable: a vector of length 1
  # stays a 1-d array, which rstan and cmdstanr need for `vector[1]`
  start <- lapply(draws, function(x) {
    if (length(dim(x)) <= 1L) return(mean(x))
    if (length(dim(x)) == 2L) return(as.array(colMeans(x)))
    apply(x, seq_along(dim(x))[-1], mean)
  })
  start <- start[lengths(start) > 0L]
  if (isTRUE(sdata$mnar == 1L)) {
    verified <- sdata$n1 + sdata$n0
    keep <- verified > 0L
    start$alpha <- as.array(stats::qlogis((verified[keep] + 0.5) /
                                            (verified[keep] + sdata$u[keep] + 1)))
    if (sdata$n_beta > 0L) start$beta <- as.array(rep(0, sdata$n_beta))
  }
  unconstrained <- intersect(names(start), c("logit_prevalence", "eta0", "eta1", "m",
                                             "alpha", "beta"))
  reference <- if (isTRUE(sdata$reference >= 1L))
    reference_init(model@reference, sdata$K, nrow(data@profiles))
  function(chain_id = 1) {
    for (p in unconstrained) start[[p]] <- start[[p]] + 0.1 * (chain_id - 2.5)
    c(start, reference)
  }
}

# Initial values of the parameters of an imperfect reference with priors: the
# prior means of the sensitivity and specificity, moved if needed so that
# Se + Sp >= 1.1 (inside (R4): Sp > 1 - Se at level A, mu1 > mu0 at level B,
# m1 + m0 > 0 at level C), no dependence (level B), little heterogeneity and no
# correlation (level C). A fixed value is kept, and the other is moved inside
# (1 - fixed, 1); the parameters with a fixed value have no initial value.
reference_init <- function(reference, K, J, se = NULL, sp = NULL) {
  if (known_accuracy(reference)) return(list())
  fixed_se <- is_fixed(reference@sensitivity_prior)
  fixed_sp <- is_fixed(reference@specificity_prior)
  # `se` and `sp`, if given, replace the prior means (init = fit)
  if (fixed_se) se <- reference@sensitivity_prior else
    if (is.null(se)) se <- reference@sensitivity_prior@mean
  if (fixed_sp) sp <- reference@specificity_prior else
    if (is.null(sp)) sp <- reference@specificity_prior@mean
  inside <- function(x, lower) if (x > lower && x < 1) x else (1 + lower) / 2
  if (!fixed_se && !fixed_sp) {
    se <- min(max(se, 0.6), 0.99)
    sp <- min(max(sp, 1.1 - se), 0.99)
  } else if (fixed_se && !fixed_sp) {
    sp <- inside(sp, 1 - se)
  } else if (!fixed_se && fixed_sp) {
    se <- inside(se, 1 - sp)
  }
  # a fixed parameter has size 0 in Stan
  estimated <- function(x, keep) as.array(if (keep) x else numeric(0))
  heterogeneity <- !is_fixed(reference@heterogeneity_prior)
  switch(reference_level(reference),
    none = list(se_ref = estimated(se, !fixed_se), sp_ref = estimated(sp, !fixed_sp)),
    test = list(mu1 = estimated(stats::qlogis(se), !fixed_se),
                mu0 = estimated(stats::qlogis(1 - sp), !fixed_sp),
                gamma0 = estimated(rep(-0.1, K), !is_fixed(reference@dependence_prior)),
                gamma1 = estimated(rep(0.1, K), !is_fixed(reference@dependence_prior))),
    profile = list(m1 = estimated(stats::qlogis(se), !fixed_se),
                   m0 = estimated(stats::qlogis(sp), !fixed_sp),
                   tau1 = estimated(0.1, heterogeneity), tau0 = estimated(0.1, heterogeneity),
                   z = as.array(rep(0, J)), u_sp = as.array(rep(0.5, J)),
                   logit_r = estimated(0, !is_fixed(reference@correlation_prior)))
  )
}
