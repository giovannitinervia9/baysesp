#' @include accuracy.R
NULL

#' Conditional dependence between the tests
#'
#' Posterior summaries of the dependence between the tests given the disease
#' status, as estimated (or assumed) by the model. The accuracy functions, such
#' as [test_accuracy()], report the quantities of clinical interest; this
#' function shows the structure behind them: how strongly two tests tend to
#' agree, beyond what their sensitivities and specificities imply, among the
#' diseased and among the healthy.
#'
#' @details Every model gives the probability \eqn{\theta_{d,t}} of each
#'   response profile \eqn{t} among the subjects with disease status \eqn{d}.
#'   For two tests \eqn{j} and \eqn{k}, let \eqn{p_{j \mid d}} be the
#'   probability that test \eqn{j} is positive (the sensitivity for
#'   \eqn{d = 1}, one minus the specificity for \eqn{d = 0}) and
#'   \eqn{p_{jk \mid d}} the probability that both are positive. Then
#'   * `"covariance"`: \eqn{p_{jk \mid d} - p_{j \mid d} p_{k \mid d}}, the
#'     conditional covariance (Vacek, 1985), which is also the error made on
#'     the probability that both tests are positive when they are assumed
#'     independent;
#'   * `"correlation"`: the covariance divided by
#'     \eqn{\sqrt{p_{j \mid d}(1 - p_{j \mid d}) p_{k \mid d}(1 - p_{k \mid d})}};
#'     its largest possible value depends on the accuracies of the two tests;
#'   * `"odds_ratio"`: \eqn{p_{11} p_{00} / (p_{10} p_{01})}, from the two-by-two
#'     table of the two tests; 1 means independence, and it does not depend
#'     on the accuracies.
#'
#'   These measures are computed in the same way for every model, so the
#'   dependence estimated by [saturated()] can be compared with the dependence
#'   that [loglinear()] or [random_effects()] imply. With
#'   `reference = imperfect()` the reference standard is treated as one more
#'   test, with pairs `reference:A`, `reference:B` and so on, computed from
#'   the probability \eqn{s_{d,t}} of a positive reference result in each
#'   profile.
#'
#'   Some pairs are zero by assumption of the model: all the pairs of
#'   `loglinear(interaction_order = 1)`, which assumes conditional
#'   independence, and the reference pairs with `dependence = "none"` or with
#'   known accuracy. They are kept, so that the rows are the same for every
#'   model, and a note lists them.
#'
#'   `measure = "parameters"` returns instead the dependence parameters of the
#'   model, on their own scale:
#'   * [loglinear()] with `interaction_order` of 2 or more: the interactions,
#'     log odds ratios between two tests given the other tests (and, from
#'     order 3, the higher-order terms);
#'   * [random_effects()]: the loadings and the latent correlations
#'     \eqn{b_j b_k / \sqrt{(1 + b_j^2)(1 + b_k^2)}};
#'   * `reference = imperfect(dependence = "test")`: the log odds ratios
#'     \eqn{\gamma_{d,k}} between the reference standard and each test;
#'   * `reference = imperfect(dependence = "profile")`: the standard deviations
#'     \eqn{\tau_d} of the reference accuracy across profiles and the
#'     correlation \eqn{r} between the logit sensitivity and the logit
#'     specificity (the values for each profile are given by
#'     [reference_accuracy()]).
#'
#'   Parameters given as fixed numbers in `imperfect()` are not returned.
#'
#'   [saturated()] and `loglinear(interaction_order = 1)` have no dependence
#'   parameters, so with a perfect reference standard they give an error.
#' @param fit A fitted model, from [baysesp()].
#' @param measure `"correlation"` (default), `"covariance"`, `"odds_ratio"` or
#'   `"parameters"`, see Details.
#' @param level Probability of the credible intervals.
#' @return A data frame of class `test_dependence`. For the three measures it
#'   has the columns `class` (`"diseased"` or `"healthy"`), `pair`, `measure`,
#'   `mean`, `median`, `lower`, `upper` and `identified` (as in
#'   [test_accuracy()]); for `"parameters"` the columns `class`, `parameter`,
#'   `mean`, `median`, `lower` and `upper`, where `class` is `"both"` for
#'   `reference_correlation`, which links the two classes. `plot()` draws it.
#' @references
#' Vacek, P. M. (1985). The effect of conditional dependence on the evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968. \doi{10.2307/2530967}
#'
#' Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the conditional dependence between multiple diagnostic tests. *Biometrics*, 57(1), 158–167. \doi{10.1111/j.0006-341X.2001.00158.x}
#' @seealso [test_accuracy()], [reference_accuracy()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), reference = "reference", verified = "verified")
#' fit <- baysesp(d, seed = 1)
#' test_dependence(fit)
#' test_dependence(fit, measure = "odds_ratio")
#' }
#' @export
test_dependence <- function(fit, measure = c("correlation", "covariance",
                                             "odds_ratio", "parameters"),
                            level = 0.95) {
  if (!S7::S7_inherits(fit, baysesp_fit)) {
    stop("`fit` must be a model fitted with baysesp().", call. = FALSE)
  }
  measure <- match.arg(measure)
  check_level(level)
  out <- if (measure == "parameters") dependence_parameters(fit, level) else
    dependence_pairs(fit, measure, level)
  model <- sub("^<[^>]+> ", "", utils::capture.output(print(fit@model))[1])
  structure(out$table, class = c("test_dependence", "data.frame"),
            measure = measure, model = model, note = out$note, assumed = out$assumed)
}

# Pairwise measures from theta_{d,t} (and s_{d,t} for the reference standard).
dependence_pairs <- function(fit, measure, level) {
  d <- core_draws(fit)
  profiles <- fit@data@profiles
  tests <- fit@data@tests
  pairs <- utils::combn(length(tests), 2, simplify = FALSE)
  s <- reference_draws(fit)
  ref <- !is.null(s)
  independent <- S7::S7_inherits(fit@model, loglinear) && fit@model@interaction_order == 1L
  ref_assumed <- ref && !isTRUE(s$free)
  draws <- list()
  assumed <- character()
  for (cls in c("diseased", "healthy")) {
    theta <- if (cls == "diseased") d$theta_diseased else d$theta_healthy
    p <- theta %*% profiles
    for (jk in pairs) {
      both <- as.vector(theta %*% (profiles[, jk[1]] * profiles[, jk[2]]))
      label <- paste(tests[jk], collapse = ":")
      draws[[paste(cls, label)]] <- pair_measure(p[, jk[1]], p[, jk[2]], both,
                                                 measure, zero = independent)
      if (independent) assumed <- c(assumed, label)
    }
    if (ref) {
      sd <- if (cls == "diseased") s$s1 else s$s0
      p_ref <- rowSums(theta * sd)
      for (k in seq_along(tests)) {
        both <- as.vector((theta * sd) %*% profiles[, k])
        label <- paste0("reference:", tests[k])
        draws[[paste(cls, label)]] <- pair_measure(p_ref, p[, k], both, measure,
                                                   zero = ref_assumed)
        if (ref_assumed) assumed <- c(assumed, label)
      }
    }
  }
  draws <- do.call(cbind, draws)
  identified <- S7::S7_inherits(fit@model@verification, mar) &&
    S7::S7_inherits(fit@model@reference, perfect) && !any(fit@data@never_verified)
  tab <- summarise_draws(draws, level, identified)
  parts <- strsplit(tab$quantity, " ", fixed = TRUE)
  table <- data.frame(class = vapply(parts, `[`, "", 1), pair = vapply(parts, `[`, "", 2),
                      measure = measure, tab[c("mean", "median", "lower", "upper", "identified")])
  note <- if (length(assumed)) {
    why <- c(if (independent) "conditional independence of the tests",
             if (ref_assumed) "a reference standard whose accuracy is the same in every profile")
    paste0("Zero by assumption of the model (", paste(why, collapse = "; "), "): ",
           paste(unique(assumed), collapse = ", "), ".")
  }
  list(table = table, note = note, assumed = unique(assumed))
}

# One measure of dependence between two binary variables, from the probability
# that each is positive (pj, pk) and that both are (pjk). `zero` gives the value
# under independence, for pairs that are independent by assumption.
pair_measure <- function(pj, pk, pjk, measure, zero = FALSE) {
  if (zero) return(rep(if (measure == "odds_ratio") 1 else 0, length(pj)))
  cov <- pjk - pj * pk
  switch(measure,
         covariance = cov,
         correlation = cov / sqrt(pj * (1 - pj) * pk * (1 - pk)),
         odds_ratio = pjk * (1 - pj - pk + pjk) / ((pj - pjk) * (pk - pjk)))
}

# Draws of s_{d,t} = P(R = 1 | D = d, T = t), as matrices draws x profiles, or
# NULL for a perfect reference standard. `free` is TRUE when s depends on the
# profile (dependence = "test" or "profile").
reference_draws <- function(fit) {
  r <- fit@model@reference
  if (S7::S7_inherits(r, perfect)) return(NULL)
  J <- nrow(fit@data@profiles)
  m <- unclass(posterior::as_draws_matrix(fit@draws))
  n <- nrow(m)
  if (known_accuracy(r)) {
    return(list(s1 = matrix(r@sensitivity_prior, n, J),
                s0 = matrix(1 - r@specificity_prior, n, J), free = FALSE))
  }
  if (reference_level(r) == "none") {
    return(list(s1 = matrix(m[, "reference_sensitivity"], n, J),
                s0 = matrix(1 - m[, "reference_specificity"], n, J), free = FALSE))
  }
  list(s1 = unname(m[, paste0("reference_positive[2,", seq_len(J), "]"), drop = FALSE]),
       s0 = unname(m[, paste0("reference_positive[1,", seq_len(J), "]"), drop = FALSE]),
       free = TRUE)
}

# The dependence parameters of the model and of the reference standard.
dependence_parameters <- function(fit, level) {
  m <- unclass(posterior::as_draws_matrix(fit@draws))
  tests <- fit@data@tests
  K <- length(tests)
  model <- fit@model
  draws <- list()
  missing_draws <- function() {
    stop("This fit has no draws of the dependence parameters: fit it again with ",
         "the current version of baysesp (update(fit)).", call. = FALSE)
  }
  if (S7::S7_inherits(model, loglinear) && model@interaction_order > 1L) {
    X <- design_matrix(fit@data@profiles, model@interaction_order)
    keep <- which(attr(X, "order") > 1L)
    for (cls in c("diseased", "healthy")) {
      v <- paste0(if (cls == "diseased") "eta1[" else "eta0[", keep, "]")
      if (!all(v %in% colnames(m))) missing_draws()
      x <- m[, v, drop = FALSE]
      colnames(x) <- paste0(cls, " interaction[", colnames(X)[keep], "]")
      draws <- c(draws, list(x))
    }
  }
  if (S7::S7_inherits(model, random_effects)) {
    for (cls in c("diseased", "healthy")) {
      v <- paste0("b[", if (cls == "diseased") 2 else 1, ",", seq_len(K), "]")
      if (!all(v %in% colnames(m))) missing_draws()
      b <- m[, v, drop = FALSE]
      colnames(b) <- paste0(cls, " loading[", tests, "]")
      pairs <- utils::combn(K, 2)
      r <- vapply(seq_len(ncol(pairs)), function(i) {
        bj <- b[, pairs[1, i]]
        bk <- b[, pairs[2, i]]
        bj * bk / sqrt((1 + bj^2) * (1 + bk^2))
      }, numeric(nrow(b)))
      r <- matrix(r, nrow = nrow(b))
      colnames(r) <- paste0(cls, " latent_correlation[", tests[pairs[1, ]], ":",
                            tests[pairs[2, ]], "]")
      draws <- c(draws, list(b, r))
    }
  }
  reference <- model@reference
  # only the parameters with a prior: the fixed ones have no draws to show
  if (S7::S7_inherits(reference, imperfect)) {
    if (reference@dependence == "test" && !is_fixed(reference@dependence_prior)) {
      for (cls in c("diseased", "healthy")) {
        x <- m[, paste0("reference_dependence[", if (cls == "diseased") 2 else 1, ",",
                        seq_len(K), "]"), drop = FALSE]
        colnames(x) <- paste0(cls, " reference_dependence[", tests, "]")
        draws <- c(draws, list(x))
      }
    }
    if (reference_level(reference) == "profile" && !is_fixed(reference@heterogeneity_prior)) {
      x <- m[, c("reference_heterogeneity[2]", "reference_heterogeneity[1]"), drop = FALSE]
      colnames(x) <- c("diseased reference_heterogeneity", "healthy reference_heterogeneity")
      draws <- c(draws, list(x))
    }
    if (reference_level(reference) == "profile" && !is_fixed(reference@correlation_prior)) {
      if (!"reference_correlation[1]" %in% colnames(m)) missing_draws()
      x <- m[, "reference_correlation[1]", drop = FALSE]
      # it links the two classes
      colnames(x) <- "both reference_correlation"
      draws <- c(draws, list(x))
    }
  }
  if (length(draws) == 0L) {
    stop("This model has no dependence parameters: `model = saturated()` leaves the ",
         "joint distribution of the tests free, and `loglinear(interaction_order = 1)` ",
         "assumes conditional independence. Use `measure = \"correlation\"`, ",
         "\"covariance\" or \"odds_ratio\".", call. = FALSE)
  }
  tab <- summarise_draws(do.call(cbind, draws), level, identified = NA)
  parts <- regmatches(tab$quantity, regexpr(" ", tab$quantity), invert = TRUE)
  table <- data.frame(class = vapply(parts, `[`, "", 1),
                      parameter = vapply(parts, `[`, "", 2),
                      tab[c("mean", "median", "lower", "upper")])
  table <- table[order(table$class != "diseased"), ]
  rownames(table) <- NULL
  list(table = table, note = NULL)
}

#' @export
print.test_dependence <- function(x, ...) {
  measure <- attr(x, "measure")
  cat(if (measure == "parameters") "Dependence parameters" else
        paste0("Conditional dependence between tests (", measure, ")"),
      ": ", attr(x, "model"), "\n", sep = "")
  out <- as.data.frame(unclass(x)[names(x)], row.names = NULL)
  numbers <- vapply(out, is.double, logical(1))
  out[numbers] <- lapply(out[numbers], round, digits = 3)
  print(out, row.names = FALSE)
  if (!is.null(attr(x, "note"))) cat("Note:", attr(x, "note"), "\n")
  if (measure == "parameters") {
    present <- vapply(names(parameter_legend),
                      function(p) any(startsWith(x$parameter, p)), logical(1))
    present[["interaction3"]] <- any(grepl("^interaction\\[[^]]*:[^]]*:", x$parameter))
    cat("\n", paste0(parameter_legend[present], collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

# One line for each kind of dependence parameter, printed under the table.
parameter_legend <- c(
  "interaction[" = paste0(
    "interaction[j:k]: log odds ratio between tests j and k among the subjects\n",
    "  negative on the other tests (with order 2, whatever the other tests);\n",
    "  exp() gives the odds ratio."),
  "interaction3" = paste0(
    "interaction[j:k:l]: change in the log odds ratio between any two of the three\n",
    "  tests when the third is positive (and so on for higher orders)."),
  "loading[" = paste0(
    "loading[k]: weight of the latent variable shared by the tests on test k\n",
    "  (probit scale); 0 means that test k is independent of the others."),
  "latent_correlation[" = paste0(
    "latent_correlation[j:k]: correlation between the continuous latent variables\n",
    "  of tests j and k, before they are reduced to 0/1 results."),
  "reference_dependence[" = paste0(
    "reference_dependence[k]: log odds ratio between the reference standard and\n",
    "  test k; exp() gives the odds ratio."),
  "reference_heterogeneity" = paste0(
    "reference_heterogeneity: standard deviation across profiles of the logit of\n",
    "  the reference sensitivity (diseased) or specificity (healthy)."),
  "reference_correlation" = paste0(
    "reference_correlation: correlation across profiles between the logit of the\n",
    "  reference sensitivity and the logit of the reference specificity."))

#' Plot the conditional dependence between tests
#'
#' For the pairwise measures, one matrix of tests per disease status, with the
#' posterior mean and credible interval in each cell; pairs fixed by
#' assumption of the model are grey and labelled "assumed". For the
#' parameters, the posterior mean with its credible interval.
#'
#' @param x Result of [test_dependence()].
#' @param ... Not used.
#' @return A `ggplot` object.
#' @export
plot.test_dependence <- function(x, ...) {
  measure <- attr(x, "measure")
  if (measure == "parameters") {
    x$parameter <- factor(x$parameter, levels = rev(unique(x$parameter)))
    return(ggplot2::ggplot(x, ggplot2::aes(x = .data$mean, y = .data$parameter)) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
      ggplot2::geom_pointrange(ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
                               colour = colours[["posterior"]]) +
      ggplot2::facet_wrap(ggplot2::vars(.data$class)) +
      ggplot2::labs(x = "posterior mean and credible interval", y = NULL,
                    title = "Dependence parameters") +
      ggplot2::theme_bw())
  }
  # upper triangular matrix: rows are the first test of each pair (top to
  # bottom), columns the second; the reference standard is the last column
  parts <- strsplit(x$pair, ":", fixed = TRUE)
  first <- vapply(parts, `[`, "", 1)
  second <- vapply(parts, `[`, "", 2)
  ref <- first == "reference"
  first[ref] <- second[ref]
  second[ref] <- "reference"
  levels <- unique(c(first, second))
  levels <- c(setdiff(levels, "reference"), intersect(levels, "reference"))
  x$first <- factor(first, levels = rev(levels[-length(levels)]))
  x$second <- factor(second, levels = levels[-1])
  # pairs fixed by assumption of the model: grey, labelled "assumed"
  assumed <- x$pair %in% attr(x, "assumed")
  x$label <- ifelse(assumed, sprintf("%.0f\n(assumed)", x$mean),
                    sprintf("%.2f\n(%.2f, %.2f)", x$mean, x$lower, x$upper))
  x$fill <- if (measure == "odds_ratio") log(x$mean) else x$mean
  x$fill[assumed] <- NA
  # fixed, symmetric limits, so that the colour shows the strength of the
  # dependence and not its size relative to the other pairs: the range of a
  # correlation, the largest covariance of two binary variables, and at least
  # odds ratios from 1/10 to 10
  limit <- switch(measure, correlation = 1, covariance = 0.25,
                  odds_ratio = max(log(10), abs(x$fill), na.rm = TRUE))
  ggplot2::ggplot(x, ggplot2::aes(x = .data$second, y = .data$first)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$fill), colour = "grey70") +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::scale_fill_gradient2(low = colours[["prior"]], high = colours[["posterior"]],
                                  mid = "white", midpoint = 0, na.value = "grey90",
                                  limits = c(-limit, limit),
                                  name = if (measure == "odds_ratio") "log odds ratio" else measure) +
    ggplot2::facet_wrap(ggplot2::vars(.data$class)) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste0("Conditional dependence between tests (", measure, ")")) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}
