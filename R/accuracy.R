#' @include rules.R fit.R
NULL

# Accuracy of tests and rules ---------------------------------------------------
#
# Every quantity is a function of the prevalence and of the distributions of the
# profiles in the diseased and in the healthy (specification, section 4): for a
# rule with vector r, TPR = r' theta_1 and FPR = r' theta_0. Each function
# computes them draw by draw and summarises the posterior.
#
# Identification (specification, Proposition 7.1), with MAR verification:
# - with no never-verified profile, everything is identified;
# - otherwise the absolute quantities are not, but for rules that declare no
#   never-verified profile positive the PPV and the ratios of TPR and FPR
#   between two such rules are.

#' Accuracy of the individual tests
#'
#' Posterior summaries of the prevalence and of the sensitivity (`Se`),
#' specificity (`Sp`), positive predictive value (`PPV`) and negative
#' predictive value (`NPV`) of each test (Begg and Greenes, 1983; Zhou, 1993; Zhou, 1994).
#'
#' @template accuracy
#' @template summary
#' @details The first row is the prevalence \eqn{\pi}, the proportion of
#'   diseased subjects in the population.
#' @param fit A fitted model, from [baysesp()].
#' @param level Probability of the equal-tailed credible intervals, a single
#'   number in (0, 1). Default `0.95`.
#' @return A data frame with one row per quantity and columns `quantity`,
#'   `mean`, `median`, `lower` and `upper` (equal-tailed credible interval) and
#'   `identified`: `TRUE` if the quantity is estimated from the data alone,
#'   `FALSE` if it also depends on the prior of a parameter that the data cannot
#'   estimate (the proportion of diseased in never-verified profiles, the odds
#'   ratio of verification with `verification = mnar()`, the accuracy of the
#'   reference standard with `reference = imperfect()`) or on the value fixed
#'   for it (Buzoianu and Kadane, 2008; Gustafson, 2015). With
#'   `reference = perfect()` and `verification = mar()` the reference standard
#'   is assumed to have no errors; this assumption is not counted in
#'   `identified`. With `reference = imperfect()` and priors on its sensitivity
#'   and specificity, the table ends with the rows `Se[reference]` and
#'   `Sp[reference]`: the posterior of the sensitivity
#'   \eqn{\sum_t \theta_{1,t}\, s_{1,t}} and of the specificity
#'   \eqn{\sum_t \theta_{0,t}\, (1 - s_{0,t})} of the reference standard, where
#'   \eqn{s_{d,t} = P(R = 1 \mid D = d, T = t)} is the probability of a positive
#'   reference result in class \eqn{d} and profile \eqn{t}.
#'   With fixed values these rows are left out, since they are the fixed values.
#' @references
#' Begg, C. B. and Greenes, R. A. (1983). Assessment of diagnostic tests when disease verification is subject to selection bias. *Biometrics*, 39(1), 207–215. \doi{10.2307/2530820}
#'
#' Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias in diagnostic test evaluation: A Bayesian approach. *Statistics in Medicine*, 27(13), 2453–2473. \doi{10.1002/sim.3099}
#'
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#'
#' Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent errors in the assessment of diagnostic test performance. *Statistics in Medicine*, 16(19), 2157–2175. \doi{10.1002/(SICI)1097-0258(19971015)16:19<2157::AID-SIM653>3.0.CO;2-X}
#'
#' Vacek, P. M. (1985). The effect of conditional dependence on the evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968. \doi{10.2307/2530967}
#'
#' Zhou, X.-H. (1993). Maximum likelihood estimators of sensitivity and specificity corrected for verification bias. *Communications in Statistics -- Theory and Methods*, 22(11), 3177–3198. \doi{10.1080/03610929308831209}
#'
#' Zhou, X.-H. (1994). Effect of verification bias on positive and negative predictive values. *Statistics in Medicine*, 13(17), 1737–1745. \doi{10.1002/sim.4780131705}
#' @seealso [rule_accuracy()] for combinations of tests, [compare_tests()].
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' test_accuracy(baysesp(d, seed = 1), level = 0.9)
#' }
#' @export
test_accuracy <- function(fit, level = 0.95) {
  x <- accuracy_draws(fit, fit@data@tests, level)
  out <- by_rule(list(Se = x$tpr, Sp = 1 - x$fpr, PPV = x$ppv, NPV = x$npv),
                 list(x$all, x$all, x$ppv_identified, x$all))
  ref <- reference_accuracy_draws(fit)
  summarise_draws(cbind(prevalence = x$prevalence, out$draws, ref), level,
                  identified = c(x$all[1], out$identified, rep(FALSE, NCOL(ref) * !is.null(ref))))
}

# Draws of the sensitivity and specificity of the reference standard, when they
# are parameters (imperfect() with priors); NULL otherwise.
reference_accuracy_draws <- function(fit) {
  if (!"reference_sensitivity" %in% posterior::variables(fit@draws)) return(NULL)
  m <- unclass(posterior::as_draws_matrix(posterior::subset_draws(
    fit@draws, c("reference_sensitivity", "reference_specificity"))))
  colnames(m) <- c("Se[reference]", "Sp[reference]")
  m
}

#' Accuracy of diagnostic rules
#'
#' Posterior summaries of the sensitivity (`Se`), specificity (`Sp`),
#' positive predictive value (`PPV`) and negative predictive value (`NPV`) of
#' rules that combine the tests (Begg and Greenes, 1983; Zhou, 1993;
#' Zhou, 1994). For a single test the result is the same as
#' in [test_accuracy()].
#'
#' @template accuracy
#' @template summary
#' @inheritParams test_accuracy
#' @param rules A rule, such as [any_positive()], the name of a test, or a list
#'   of them.
#' @return A data frame as in [test_accuracy()], without the row of the
#'   prevalence and without the rows of the reference standard.
#' @references
#' Begg, C. B. and Greenes, R. A. (1983). Assessment of diagnostic tests when disease verification is subject to selection bias. *Biometrics*, 39(1), 207–215. \doi{10.2307/2530820}
#'
#' Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent errors in the assessment of diagnostic test performance. *Statistics in Medicine*, 16(19), 2157–2175. \doi{10.1002/(SICI)1097-0258(19971015)16:19<2157::AID-SIM653>3.0.CO;2-X}
#'
#' Vacek, P. M. (1985). The effect of conditional dependence on the evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968. \doi{10.2307/2530967}
#'
#' Zhou, X.-H. (1993). Maximum likelihood estimators of sensitivity and specificity corrected for verification bias. *Communications in Statistics -- Theory and Methods*, 22(11), 3177–3198. \doi{10.1080/03610929308831209}
#'
#' Zhou, X.-H. (1994). Effect of verification bias on positive and negative predictive values. *Statistics in Medicine*, 13(17), 1737–1745. \doi{10.1002/sim.4780131705}
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, seed = 1)
#' rule_accuracy(fit, list(any_positive(), all_positive()))
#' }
#' @export
rule_accuracy <- function(fit, rules, level = 0.95) {
  x <- accuracy_draws(fit, rules, level)
  out <- by_rule(list(Se = x$tpr, Sp = 1 - x$fpr, PPV = x$ppv, NPV = x$npv),
                 list(x$all, x$all, x$ppv_identified, x$all))
  summarise_draws(out$draws, level, identified = out$identified)
}

#' Compare two tests or rules
#'
#' Posterior summaries of the differences in sensitivity, specificity and
#' Youden index (`first` minus `second`) and of the ratios of the true and false
#' positive rates (`first` over `second`) (Alonzo, 2005; Pepe and Alonzo, 2001;
#' Schatzkin et al., 1987).
#'
#' @template accuracy
#' @template summary
#' @details For two rules \eqn{R} (`first`) and \eqn{R'} (`second`):
#'
#' - **differences**: \eqn{\Delta Se = Se_R - Se_{R'}},
#'   \eqn{\Delta Sp = Sp_R - Sp_{R'}} and, for the Youden index
#'   \eqn{J_R = Se_R + Sp_R - 1}, which summarizes the accuracy in one number
#'   (0 for a useless test, 1 for a perfect one),
#'   \eqn{\Delta J = \Delta Se + \Delta Sp}. A positive difference favors the
#'   first rule;
#' - **ratios** of the true positive rates,
#'   \eqn{rTPR = Se_R / Se_{R'}}, and of the false positive rates,
#'   \eqn{rFPR = (1 - Sp_R) / (1 - Sp_{R'})}. For example, \eqn{rTPR = 1.2} means
#'   that the first rule detects 20% more diseased subjects; \eqn{rFPR < 1}
#'   means that it gives fewer false positives.
#'
#' The column `probability` is the posterior probability that a difference is
#' positive, or that a ratio is greater than 1. \eqn{P(rTPR > 1)} equals
#' \eqn{P(\Delta Se > 0)}, and \eqn{P(rFPR > 1)} equals \eqn{P(\Delta Sp < 0)}.
#'
#' What follows holds with `verification = mar()` and `reference = perfect()`;
#' otherwise every difference and ratio depends on a parameter that is not
#' identified, and `identified` is `FALSE`.
#'
#' When some profile is never verified, the differences depend on the prior of
#' its proportion of diseased (Gustafson, 2015), but the ratios do not, as long as
#' neither rule declares a never-verified profile positive (Alonzo, 2005; Pepe
#' and Alonzo, 2001; Schatzkin et al., 1987). In that case the signs of the differences in sensitivity
#' and in specificity are also identified, through the probabilities of the
#' ratios.
#' @inheritParams test_accuracy
#' @param first,second Two tests (by name) or two rules, see [test_rule].
#' @return A data frame as in [test_accuracy()], with the additional column
#'   `probability`: the posterior probability that a difference is positive or
#'   that a ratio is greater than 1.
#' @references
#' Alonzo, T. A. (2005). Verification bias-corrected estimators of the relative true and false positive rates of two binary screening tests. *Statistics in Medicine*, 24(3), 403–417. \doi{10.1002/sim.1959}
#'
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#'
#' Pepe, M. S. and Alonzo, T. A. (2001). Comparing disease screening tests when true disease status is ascertained only for screen positives. *Biostatistics*, 2(3), 249–260. \doi{10.1093/biostatistics/2.3.249}
#'
#' Schatzkin, A., Connor, R. J., Taylor, P. R. and Bunnag, B. (1987). Comparing new and old screening tests when a reference procedure cannot be performed on all screenees. *American Journal of Epidemiology*, 125(4), 672–678. \doi{10.1093/oxfordjournals.aje.a114580}
#'
#' Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent errors in the assessment of diagnostic test performance. *Statistics in Medicine*, 16(19), 2157–2175. \doi{10.1002/(SICI)1097-0258(19971015)16:19<2157::AID-SIM653>3.0.CO;2-X}
#'
#' Vacek, P. M. (1985). The effect of conditional dependence on the evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968. \doi{10.2307/2530967}
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 1000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, seed = 1)
#' compare_tests(fit, "A", "B")
#' compare_tests(fit, any_positive(), "A")
#' }
#' @export
compare_tests <- function(fit, first, second, level = 0.95) {
  rules <- c(as_rules(first, "first"), as_rules(second, "second"))
  if (length(rules) != 2L) {
    stop("`first` and `second` must be one test or rule each.", call. = FALSE)
  }
  x <- accuracy_draws(fit, rules, level)
  tpr <- x$tpr
  fpr <- x$fpr
  diff_se <- tpr[, 1] - tpr[, 2]
  diff_sp <- fpr[, 2] - fpr[, 1]
  draws <- cbind(diff_se, diff_sp, diff_se + diff_sp, tpr[, 1] / tpr[, 2], fpr[, 1] / fpr[, 2])
  a <- colnames(tpr)[1]
  b <- colnames(tpr)[2]
  colnames(draws) <- c(sprintf("%s[%s] - %s[%s]", c("Se", "Sp", "Youden"), a,
                               c("Se", "Sp", "Youden"), b),
                       sprintf("%s[%s] / %s[%s]", c("TPR", "FPR"), a, c("TPR", "FPR"), b))
  ratios_identified <- all(x$ppv_identified)
  out <- summarise_draws(draws, level,
                         identified = c(rep(x$all[1], 3), rep(ratios_identified, 2)))
  out$probability <- colMeans(sweep(draws, 2, c(0, 0, 0, 1, 1), `>`))
  out
}

# Draws of prevalence, TPR, FPR, PPV and NPV of a set of rules, with the
# identification of each rule.
accuracy_draws <- function(fit, rules, level) {
  if (!S7::S7_inherits(fit, baysesp_fit)) {
    stop("`fit` must be a model fitted with baysesp().", call. = FALSE)
  }
  check_level(level)
  rmat <- rule_matrix(as_rules(rules), fit@data)
  d <- core_draws(fit)
  p <- d$prevalence
  tpr <- d$theta_diseased %*% rmat
  fpr <- d$theta_healthy %*% rmat
  colnames(tpr) <- colnames(fpr) <- colnames(rmat)
  # the accuracy of an imperfect reference standard is not identified (D7):
  # with fixed values the quantities depend on them, as with a fixed odds ratio
  mar_model <- S7::S7_inherits(fit@model@verification, mar) &&
    S7::S7_inherits(fit@model@reference, perfect)
  list(
    prevalence = p, tpr = tpr, fpr = fpr,
    ppv = p * tpr / (p * tpr + (1 - p) * fpr),
    npv = (1 - p) * (1 - fpr) / ((1 - p) * (1 - fpr) + p * (1 - tpr)),
    all = rep(mar_model && !any(fit@data@never_verified), ncol(rmat)),
    ppv_identified = mar_model & avoids_never(rmat, fit@data)
  )
}

# Rules that declare no never-verified profile positive.
avoids_never <- function(rmat, data) {
  colSums(rmat[data@never_verified, , drop = FALSE]) == 0
}

# Binds draws x rules matrices, one per quantity, into one draws matrix with the
# columns grouped by rule ("Se[A]", "Sp[A]", ..., "Se[B]", ...).
by_rule <- function(blocks, identified) {
  B <- length(blocks)
  R <- ncol(blocks[[1]])
  order <- as.vector(outer((seq_len(B) - 1L) * R, seq_len(R), `+`))
  draws <- do.call(cbind, unname(blocks))[, order, drop = FALSE]
  colnames(draws) <- paste0(names(blocks), "[", rep(colnames(blocks[[1]]), each = B), "]")
  list(draws = draws, identified = unlist(identified)[order])
}

check_level <- function(level) {
  if (!is_scalar_number(level) || level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
}

# Posterior summaries of the columns of a draws x quantities matrix.
summarise_draws <- function(x, level, identified) {
  tail <- (1 - level) / 2
  data.frame(
    quantity = colnames(x),
    mean = colMeans(x),
    median = apply(x, 2, stats::median),
    lower = apply(x, 2, stats::quantile, probs = tail, names = FALSE),
    upper = apply(x, 2, stats::quantile, probs = 1 - tail, names = FALSE),
    identified = identified,
    row.names = NULL
  )
}

#' Accuracy of the reference standard in each response profile
#'
#' Gives the posterior sensitivity and specificity of the reference standard
#' in the subjects of each response profile, when they are allowed to differ
#' across profiles.
#'
#' @details
#' Let \eqn{T} be the response profile of the tests, \eqn{D} the disease status
#' and \eqn{R} the result of the reference standard. In the subjects with
#' profile \eqn{t}, the sensitivity of the reference standard is
#' \eqn{Se_{R,t} = P(R = 1 \mid D = 1, T = t)} and its specificity
#' \eqn{Sp_{R,t} = P(R = 0 \mid D = 0, T = t)}. They differ across profiles
#' when the reference standard and the tests are dependent given the disease,
#' for example when the cases that a test misses are also harder for the
#' reference standard (Dendukuri and Joseph, 2001):
#' - with `imperfect(dependence = "test")`,
#'   \eqn{\mathrm{logit}\,Se_{R,t} = \mu_1 + \sum_k \gamma_{1,k} t_k} and
#'   \eqn{\mathrm{logit}(1 - Sp_{R,t}) = \mu_0 + \sum_k \gamma_{0,k} t_k}, where
#'   \eqn{\gamma_{d,k}} is the log odds ratio between the reference standard
#'   and test \eqn{k} in class \eqn{d};
#' - with `imperfect(dependence = "profile")`, each profile has its own pair,
#'   drawn from a common distribution around a typical sensitivity and
#'   specificity.
#'
#' The data do not identify these quantities: what is concluded about them
#' comes from the priors of `imperfect()` (Gustafson, 2015). The sensitivity
#' and specificity of the reference standard over all subjects,
#' \eqn{\sum_t \theta_{1,t} Se_{R,t}} and \eqn{\sum_t \theta_{0,t} Sp_{R,t}},
#' with \eqn{\theta_{d,t} = P(T = t \mid D = d)}, are the rows
#' `Se[reference]` and `Sp[reference]` of [test_accuracy()].
#'
#' @param fit A model fitted with [baysesp()] with
#'   `reference = imperfect(dependence = "test")` or
#'   `reference = imperfect(dependence = "profile")`.
#' @inheritParams test_accuracy
#' @return A data frame with two rows per response profile,
#'   `Se[reference](t)` and `Sp[reference](t)`, with the profile written as
#'   `(0,1)`, and columns `quantity`, `mean`, `median`, `lower`, `upper`
#'   (equal-tailed credible interval) and `identified` (always `FALSE`).
#' @references
#' Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the conditional dependence between multiple diagnostic tests. *Biometrics*, 57(1), 158–167. \doi{10.1111/j.0006-341X.2001.00158.x}
#'
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#' @seealso [imperfect()], [test_accuracy()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 2000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.3, 0.9, 0.9, 1),
#'                     reference_sensitivity = c(0.85, 0.9, 0.9, 0.95),
#'                     reference_specificity = 0.98)
#' d <- baysesp_data(d, tests = c("A", "B"), reference = "reference")
#' m <- saturated(reference = imperfect(sensitivity_prior = prior_beta(0.9, 50),
#'                                      specificity_prior = prior_beta(0.98, 100),
#'                                      dependence = "test",
#'                                      dependence_prior = prior_normal(0, 0.5)))
#' fit <- baysesp(d, m, seed = 1)
#' reference_accuracy(fit)
#' }
#' @export
reference_accuracy <- function(fit, level = 0.95) {
  if (!S7::S7_inherits(fit, baysesp_fit)) {
    stop("`fit` must be a model fitted with baysesp().", call. = FALSE)
  }
  check_level(level)
  if (!"reference_positive[1,1]" %in% posterior::variables(fit@draws)) {
    stop("reference_accuracy() needs a model with `reference = imperfect()` and ",
         "`dependence = \"test\"` or `\"profile\"`; otherwise the accuracy of the ",
         "reference standard is the same in every profile, see test_accuracy().",
         call. = FALSE)
  }
  J <- nrow(fit@data@profiles)
  m <- unclass(posterior::as_draws_matrix(posterior::subset_draws(fit@draws,
                                                                  "reference_positive")))
  s0 <- m[, paste0("reference_positive[1,", seq_len(J), "]"), drop = FALSE]
  s1 <- m[, paste0("reference_positive[2,", seq_len(J), "]"), drop = FALSE]
  labels <- profile_labels(fit@data)
  draws <- cbind(s1, 1 - s0)[, as.vector(rbind(seq_len(J), J + seq_len(J))), drop = FALSE]
  colnames(draws) <- paste0(c("Se", "Sp"), "[reference]", rep(labels, each = 2))
  summarise_draws(draws, level, identified = FALSE)
}
