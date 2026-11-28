#' @include sensitivity.R
NULL

# Bounds and ratios with never-verified profiles ---------------------------
#
# Specification, Proposition 7.1. With P0 the set of never-verified profiles and
# R a rule that declares no profile of P0 positive:
#   TPR_R = A_R / prevalence,   FPR_R = B_R / (1 - prevalence),
#   A_R = sum over R-positive profiles of omega * psi, B_R = ... of omega * (1 - psi),
# and the prevalence is c + sum over P0 of omega * q, where c = sum over the
# other profiles of omega * psi; so it lies in [c, c + omega_0], omega_0 being
# the frequency of the profiles in P0. Under MAR psi = phi1 outside P0, and
# A_R, B_R and c are identified. Under MNAR psi also depends on beta
# (Proposition 7.2): for a fixed odds ratio the same results hold, with psi
# computed from beta.

#' Bounds for the absolute accuracy when some profiles are never verified
#'
#' Gives the range of values that the prevalence and the sensitivity and
#' specificity of each test (or rule) can take, whatever the proportion of
#' diseased subjects in the response profiles that are never verified.
#'
#' When some profiles (combinations of test results) are never verified, the
#' data say nothing about how many diseased subjects they contain, and the
#' absolute accuracy depends on it. A prior on that proportion gives a single
#' answer, which rests entirely on the prior (Buzoianu and Kadane, 2008). These bounds
#' instead show what the data alone allow (Gustafson, 2015): the lowest and highest value of each quantity when the
#' proportion of diseased in the never-verified profiles ranges from 0 to 1.
#' They do not depend on the prior. Wide bounds mean that the absolute accuracy
#' is mostly determined by the assumption on the never-verified profiles.
#'
#' The bounds also depend on the odds ratio of verification between diseased
#' and healthy subjects with the same profile, which the data cannot estimate
#' either: they are computed for one fixed value of `odds_ratio` (by default 1,
#' verification that does not depend on the disease), or over an interval of
#' values. They can also take into account a reference standard that
#' misclassifies, with `reference_sensitivity` and `reference_specificity`.
#' The result gives, for each quantity, the posterior medians of its two
#' bounds and a credible region for the interval between them.
#'
#' @template accuracy
#' @details **Bounds**. Let
#'   \eqn{\psi_t = P(D = 1 \mid T = t)} be the proportion of diseased in profile
#'   \eqn{t} and \eqn{\omega_t = P(T = t)} its frequency. For a profile with
#'   verified subjects \eqn{\psi_t} is estimated from the data: with odds
#'   ratio of verification \eqn{OR = \exp(\beta)},
#'   \eqn{\psi_t = v_t \phi_t + (1 - v_t)\,\mathrm{expit}(\mathrm{logit}\,\phi_t - \beta)},
#'   where \eqn{v_t} is the fraction of verified subjects in the profile and
#'   \eqn{\phi_t} the proportion of diseased among them (with \eqn{OR = 1},
#'   \eqn{\psi_t = \phi_t}). For a never-verified profile \eqn{\psi_t} is
#'   unknown. For a rule \eqn{R} that declares no never-verified
#'   profile positive, let
#'   \deqn{A_R = \sum_{t: r_R(t) = 1} \omega_t \psi_t, \qquad
#'   B_R = \sum_{t: r_R(t) = 1} \omega_t (1 - \psi_t),}
#'   the proportions of subjects who are declared positive and are diseased or
#'   healthy, \eqn{c} the proportion of diseased subjects with a verified
#'   profile and \eqn{\omega_0} the frequency of the never-verified profiles.
#'   Then \eqn{Se_R = A_R / \pi} and \eqn{1 - Sp_R = B_R / (1 - \pi)}, and since
#'   \eqn{c \le \pi \le c + \omega_0},
#'   \deqn{\frac{A_R}{c + \omega_0} \le Se_R \le \frac{A_R}{c}, \qquad
#'   1 - \frac{B_R}{1 - c - \omega_0} \le Sp_R \le 1 - \frac{B_R}{1 - c}.}
#'   The upper bound of the sensitivity and the lower bound of the specificity
#'   are the values of the naive analysis that considers healthy every subject
#'   with a never-verified profile; the other bounds correspond to considering
#'   all of them diseased.
#'
#'   The bounds are functions of identified parameters (and of the odds ratio),
#'   so they have a posterior distribution: the result gives their posterior
#'   medians and a credible region that contains the whole identification
#'   interval with probability at least `level` (Gustafson, 2015). For rules that declare a
#'   never-verified profile positive the bounds are `NA`.
#' @details **Imperfect reference standard.** When the reference standard can
#'   misclassify, with the same sensitivity \eqn{Se_{Ref}} and specificity
#'   \eqn{Sp_{Ref}} in every profile, the data estimate the proportion
#'   \eqn{\rho_t} of positive reference results among the verified subjects of
#'   each profile, and the proportion of diseased among them is
#'   \eqn{\phi_t = (\rho_t - 1 + Sp_{Ref}) / (Se_{Ref} + Sp_{Ref} - 1)}. The
#'   bounds are then the smallest and largest value of each quantity when, at
#'   the same time, the proportion of diseased in the never-verified profiles
#'   ranges from 0 to 1, \eqn{(Se_{Ref}, Sp_{Ref})} ranges over the values
#'   compatible with the data,
#'   \eqn{Se_{Ref} \ge \max_t \rho_t} and \eqn{Sp_{Ref} \ge 1 - \min_t \rho_t}
#'   (see [reference_bounds()]), restricted to the intervals
#'   `reference_sensitivity` and `reference_specificity`, and the odds ratio
#'   ranges over `odds_ratio`. Every quantity is monotone in the proportion of
#'   diseased of each never-verified profile, so the extremes are at 0 or 1.
#'   With `odds_ratio = 1` each quantity is a ratio of two linear functions of
#'   \eqn{Se_{Ref}} and \eqn{1 - Sp_{Ref}}, so the extremes are at the four
#'   corners of the rectangle of their values. With another odds ratio, or an
#'   interval, the extremes can be inside the box: they are found, for every
#'   posterior draw, by evaluating the quantity on a coarse grid of the box and
#'   refining the best point with a local optimization (`stats::optim()`). This
#'   takes about a minute for 4000 draws. Draws for which no value of the
#'   reference accuracy within the intervals given is compatible with the data
#'   are left out, with a warning.
#' @inheritParams test_accuracy
#' @param reference_sensitivity,reference_specificity Sensitivity and
#'   specificity of the reference standard (`accuracy_bounds()` only): each a
#'   single number in (0, 1], an interval `c(lower, upper)`, or `NULL` (the
#'   default), which means 1, a reference standard without errors. Use
#'   `c(0, 1)` for every value compatible with the data.
#' @param fit A model fitted with [baysesp()] and [saturated()], with
#'   `reference = perfect()`: the accuracy of the reference standard is given
#'   here, not in the model. A model fitted with `reference = imperfect()`
#'   restricts the proportions of positive reference results to the values
#'   compatible with its reference standard, so it is not accepted.
#' @param rules Rules or test names, see [rule_accuracy()]. By default, the
#'   individual tests.
#' @param odds_ratio The odds ratio of verification between diseased and
#'   healthy subjects with the same response profile, \eqn{\exp(\beta)}: a
#'   single positive number, or, in `accuracy_bounds()` only, an interval
#'   `c(lower, upper)` over which the bounds are taken. 1 means that verification does not depend on
#'   the disease status (missing at random); values above 1 mean that the
#'   diseased are verified more often. The default, `NULL`, uses 1 for a model
#'   fitted with `verification = mar()`, and gives an error for a model fitted
#'   with `verification = mnar()`, for which a value must be given.
#' @return A data frame with columns `quantity`, `lower_bound`, `upper_bound`
#'   (posterior medians of the bounds), `lower` and `upper` (the lower quantile
#'   of the lower bound and the upper quantile of the upper bound).
#' @references
#' Buzoianu, M. and Kadane, J. B. (2008). Adjusting for verification bias in diagnostic test evaluation: A Bayesian approach. *Statistics in Medicine*, 27(13), 2453–2473. \doi{10.1002/sim.3099}
#'
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#'
#' Torrance-Rynard, V. L. and Walter, S. D. (1997). Effects of dependent errors in the assessment of diagnostic test performance. *Statistics in Medicine*, 16(19), 2157–2175. \doi{10.1002/(SICI)1097-0258(19971015)16:19<2157::AID-SIM653>3.0.CO;2-X}
#'
#' Vacek, P. M. (1985). The effect of conditional dependence on the evaluation of diagnostic tests. *Biometrics*, 41(4), 959–968. \doi{10.2307/2530967}
#' @seealso [accuracy_ratios()], [sensitivity_analysis()]
#' @examples
#' \donttest{
#' set.seed(1)
#' # profile (0,0) is never verified
#' d <- simulate_study(n = 2000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, saturated(unverified_prevalence_prior = elicit_beta(0.03, 0.06)),
#'                seed = 1)
#' accuracy_bounds(fit)
#' accuracy_bounds(fit, odds_ratio = 2)
#' }
#' @export
accuracy_bounds <- function(fit, rules = fit@data@tests, odds_ratio = NULL,
                            reference_sensitivity = NULL, reference_specificity = NULL,
                            level = 0.95) {
  if (!is.null(reference_sensitivity) || !is.null(reference_specificity) ||
      length(odds_ratio) == 2L ||
      (S7::S7_inherits(fit, baysesp_fit) && !S7::S7_inherits(fit@model@reference, perfect))) {
    return(imperfect_bounds(fit, rules, odds_ratio, reference_sensitivity,
                            reference_specificity, level))
  }
  x <- identification_draws(fit, rules, odds_ratio, level)
  ok <- x$avoids_never
  # Se = TPR; Sp = 1 - FPR, so its lower bound comes from the upper bound of FPR
  lower <- by_rule(list(Se = x$A / (x$c + x$omega0), Sp = 1 - x$B / (1 - x$c - x$omega0)),
                   list(ok, ok))
  upper <- by_rule(list(Se = x$A / x$c, Sp = 1 - x$B / (1 - x$c)), list(ok, ok))
  lower_draws <- cbind(prevalence = x$c, lower$draws)
  upper_draws <- cbind(prevalence = x$c + x$omega0, upper$draws)
  usable <- c(TRUE, lower$identified)

  tail <- (1 - level) / 2
  na_if <- function(v) ifelse(usable, v, NA_real_)
  data.frame(
    quantity = colnames(lower_draws),
    lower_bound = na_if(apply(lower_draws, 2, stats::median)),
    upper_bound = na_if(apply(upper_draws, 2, stats::median)),
    lower = na_if(apply(lower_draws, 2, stats::quantile, probs = tail, names = FALSE)),
    upper = na_if(apply(upper_draws, 2, stats::quantile, probs = 1 - tail, names = FALSE)),
    row.names = NULL
  )
}

#' Ratios between the accuracy of tests when some profiles are never verified
#'
#' Gives, for each pair of tests (or rules), the ratio of their sensitivities
#' and the ratio of their false positive rates (one minus the specificity).
#' Unlike the absolute accuracy, these ratios are estimated by the data even
#' when some response profiles are never verified (Alonzo, 2005; Pepe and Alonzo,
#' 2001; Schatzkin et al., 1987).
#'
#' When some profiles (combinations of test results) are never verified, the
#' data say nothing about how many diseased subjects they contain (Gustafson, 2015), and the
#' sensitivities and specificities depend on it. If neither test declares a
#' never-verified profile positive, however, the unknown diseased subjects are
#' missed by both tests: they lower the two sensitivities by the same factor,
#' and the ratio of the sensitivities does not change. The same holds for the
#' false positive rates. These ratios therefore tell how the tests compare,
#' for example that one detects 15% more diseased subjects than the other,
#' without any assumption on the never-verified profiles; the posterior
#' probability that a ratio is greater than 1 tells which test is more
#' sensitive, or less specific. Tests or rules that declare a never-verified
#' profile positive are left out.
#'
#' The ratios depend on the odds ratio of verification between diseased and
#' healthy subjects with the same profile, which the data cannot estimate:
#' they are computed for one fixed value, `odds_ratio` (by default 1,
#' verification that does not depend on the disease).
#'
#' @template accuracy
#' @template summary
#' @details **Why the ratios are estimated by the data.** Let
#'   \eqn{\omega_t} be the frequency of profile \eqn{t}, \eqn{\psi_t} the
#'   proportion of diseased in it, known from the data for the profiles with
#'   verified subjects, and \eqn{\pi} the prevalence, which depends on the
#'   unknown \eqn{\psi_t} of the never-verified profiles. For a rule \eqn{R}
#'   that declares no never-verified profile positive,
#'   \deqn{A_R = \sum_{t: r_R(t) = 1} \omega_t \psi_t, \qquad
#'   B_R = \sum_{t: r_R(t) = 1} \omega_t (1 - \psi_t)}
#'   are known, and \eqn{Se_R = A_R / \pi}, \eqn{1 - Sp_R = B_R / (1 - \pi)}.
#'   For two such rules the unknown prevalence cancels out in the ratios
#'   \deqn{rTPR = \frac{Se_R}{Se_{R'}} = \frac{A_R}{A_{R'}}, \qquad
#'   rFPR = \frac{1 - Sp_R}{1 - Sp_{R'}} = \frac{B_R}{B_{R'}},}
#'   which are therefore estimated from the data alone (Alonzo, 2005; Pepe and Alonzo, 2001; Schatzkin
#'   et al., 1987). \eqn{rTPR > 1} means
#'   that \eqn{R} is more sensitive than \eqn{R'}, \eqn{rFPR > 1} that it is
#'   less specific, whatever the proportion of diseased in the never-verified
#'   profiles.
#' @details **Imperfect reference standard.** When the reference standard
#'   can misclassify, with the same sensitivity \eqn{Se_{Ref}} and specificity
#'   \eqn{Sp_{Ref}} in every profile, the data estimate the proportion
#'   \eqn{\rho_t} of positive reference results among the verified subjects
#'   with profile \eqn{t}, and the proportion of diseased among them is
#'   \eqn{\phi_t = (\rho_t - 1 + Sp_{Ref}) / (Se_{Ref} + Sp_{Ref} - 1)}.
#'   With verification that does not depend on the disease (`odds_ratio = 1`)
#'   the common factor \eqn{Se_{Ref} + Sp_{Ref} - 1} cancels out, and
#'   \deqn{rTPR = \frac{\sum_{t: r_R(t) = 1} \omega_t (\rho_t - 1 + Sp_{Ref})}{\sum_{t: r_{R'}(t) = 1} \omega_t (\rho_t - 1 + Sp_{Ref})}, \qquad
#'   rFPR = \frac{\sum_{t: r_R(t) = 1} \omega_t (Se_{Ref} - \rho_t)}{\sum_{t: r_{R'}(t) = 1} \omega_t (Se_{Ref} - \rho_t)}:}
#'   the ratios of the sensitivities depend only on the specificity of the
#'   reference standard, the ratios of the false positive rates only on its
#'   sensitivity. With `odds_ratio` different from 1 both ratios depend on
#'   both. The data cannot estimate the accuracy of the reference standard, so
#'   the ratios are computed for fixed values, `reference_sensitivity` and
#'   `reference_specificity`. Posterior draws in which the values given are not
#'   compatible with the data (a proportion of diseased outside 0 and 1 in some
#'   profile) are left out, with a warning.
#' @inheritParams accuracy_bounds
#' @param reference_sensitivity,reference_specificity Sensitivity and
#'   specificity of the reference standard: each a single number in (0, 1], or
#'   `NULL` (the default). With both `NULL` the reference standard is taken as
#'   perfect. `reference_specificity` alone gives the ratios of the
#'   sensitivities (rTPR), `reference_sensitivity` alone those of the false
#'   positive rates (rFPR); with `odds_ratio` different from 1 both are
#'   required, with `reference_sensitivity + reference_specificity > 1`. The
#'   model must be fitted with `reference = perfect()`: a model fitted with
#'   `reference = imperfect()` restricts the proportions of positive reference
#'   results to the values compatible with its reference standard, so it is
#'   not accepted.
#' @return A data frame with one row per ratio and pair of rules and columns
#'   `quantity`, `mean`, `median`, `lower`, `upper` and `probability`, the
#'   posterior probability that the ratio is greater than 1: for rTPR, that the
#'   first rule is more sensitive; for rFPR, that it is less specific. Only the
#'   rules that declare no never-verified profile positive are compared.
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
#' @seealso [accuracy_bounds()], [compare_tests()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 2000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0, 0.9, 0.9, 1))
#' d <- baysesp_data(d, tests = c("A", "B"), verified = "verified", reference = "reference")
#' fit <- baysesp(d, saturated(unverified_prevalence_prior = elicit_beta(0.03, 0.06)),
#'                seed = 1)
#' accuracy_ratios(fit, rules = list("A", "B", any_positive()))
#' }
#' @export
accuracy_ratios <- function(fit, rules = fit@data@tests, odds_ratio = NULL,
                            reference_sensitivity = NULL, reference_specificity = NULL,
                            level = 0.95) {
  x <- identification_draws(fit, rules, odds_ratio, level,
                            reference_ratios(fit, reference_sensitivity, reference_specificity))
  keep <- which(x$avoids_never)
  if (length(keep) < 2L) {
    stop("At least two rules that declare no never-verified profile positive are needed.",
         call. = FALSE)
  }
  pairs <- utils::combn(keep, 2L)
  names <- colnames(if (!is.null(x$A)) x$A else x$B)
  draws <- do.call(cbind, lapply(seq_len(ncol(pairs)), function(i) {
    a <- pairs[1, i]
    b <- pairs[2, i]
    r <- cbind(TPR = if (!is.null(x$A)) x$A[, a] / x$A[, b],
               FPR = if (!is.null(x$B)) x$B[, a] / x$B[, b])
    colnames(r) <- sprintf("%s[%s] / %s[%s]", colnames(r), names[a], colnames(r), names[b])
    r
  }))
  out <- summarise_draws(draws, level, identified = TRUE)
  out$identified <- NULL
  out$probability <- colMeans(draws > 1)
  out
}

# A_R, B_R, c and omega_0 of Proposition 7.1, draw by draw, for a fixed odds ratio.
# With `reference` (from reference_ratios()), the reference standard has the
# given sensitivity and specificity: under MAR A_R and B_R are computed up to
# the factor Se + Sp - 1, which cancels in the ratios (specification,
# Proposition 10.4), and A_R (B_R) is NULL when the specificity (sensitivity)
# is not given.
identification_draws <- function(fit, rules, odds_ratio, level, reference = NULL) {
  check_saturated_fit(fit, "This function")
  check_level(level)
  beta <- log(resolve_odds_ratio(fit, odds_ratio))
  rmat <- rule_matrix(as_rules(rules), fit@data)
  never <- fit@data@never_verified
  t <- transparent_draws(fit)
  if (!is.null(reference)) return(reference_identification(t, reference, beta, rmat, fit@data))
  psi <- profile_prevalence(t, beta, never)
  healthy <- t$omega * (1 - psi)
  healthy[, never] <- 0
  A <- (t$omega * psi) %*% rmat
  B <- healthy %*% rmat
  colnames(A) <- colnames(B) <- colnames(rmat)
  list(A = A, B = B, c = rowSums(t$omega * psi),
       omega0 = rowSums(t$omega[, never, drop = FALSE]),
       avoids_never = avoids_never(rmat, fit@data))
}

resolve_odds_ratio <- function(fit, odds_ratio) {
  if (is.null(odds_ratio)) {
    if (S7::S7_inherits(fit@model@verification, mar)) return(1)
    stop("With MNAR verification the result depends on the odds ratio of ",
         "verification: give it with `odds_ratio` (1 is MAR).", call. = FALSE)
  }
  if (!is_scalar_number(odds_ratio) || odds_ratio <= 0) {
    stop("`odds_ratio` must be a single positive number.", call. = FALSE)
  }
  odds_ratio
}

#' Values of the reference accuracy compatible with the data
#'
#' Gives the smallest sensitivity and the smallest specificity of the
#' reference standard that are compatible with the data, when the reference
#' standard has the same accuracy in every response profile. Every pair of
#' values at or above these limits explains the data equally well; pairs
#' below them are excluded by the data.
#'
#' @details
#' Let \eqn{Se_R} and \eqn{Sp_R} be the sensitivity and the specificity of
#' the reference standard, the same in every response profile \eqn{t}, and
#' \eqn{\phi^{(1)}_t = P(D = 1 \mid T = t, V = 1)} the proportion of
#' diseased among the verified subjects with profile \eqn{t}. Among these
#' subjects, the proportion of positive reference results is
#' \deqn{\rho_t = Se_R\, \phi^{(1)}_t + (1 - Sp_R)(1 - \phi^{(1)}_t),}
#' a weighted mean of \eqn{Se_R} and \eqn{1 - Sp_R}, so it lies between them.
#' The data estimate \eqn{\rho_t} for every profile with verified subjects,
#' and a pair \eqn{(Se_R, Sp_R)} gives proportions of diseased between 0 and 1
#' in all of them if and only if
#' \deqn{Se_R \ge \max_t \rho_t, \qquad Sp_R \ge 1 - \min_t \rho_t,}
#' over the profiles with verified subjects. This rectangle is the identified
#' set of \eqn{(Se_R, Sp_R)}: the data cannot tell apart the pairs inside it.
#' For example, if 85% of the verified subjects positive to both tests are
#' positive to the reference standard, its sensitivity is at least 0.85: even
#' among diseased subjects only, a less sensitive reference standard would not
#' give so many positive results.
#'
#' The two limits are computed from every posterior draw of \eqn{\rho_t}, and
#' their posterior is summarised by its mean and median and an equal-tailed
#' credible interval with probability `level`. The limits are identified: they
#' depend on the data alone. The rectangle is narrow when some profile has
#' almost only positive reference results and another almost only negative
#' ones, that is, when the tests separate the subjects well (Gustafson, 2015).
#'
#' @param fit A model fitted with [baysesp()]: a saturated model with
#'   `reference = perfect()`, whose proportions of diseased among the verified
#'   are the proportions of positive reference results \eqn{\rho_t}. A model
#'   fitted with `reference = imperfect()` restricts \eqn{\rho_t} to the values
#'   compatible with its reference standard, so it is not accepted.
#' @param level Probability of the credible intervals, a single number in
#'   (0, 1). Default `0.95`.
#' @return A data frame with two rows, `min Se[reference]` and
#'   `min Sp[reference]`, and columns `quantity`, `mean`, `median`, `lower`,
#'   `upper` (equal-tailed credible interval) and `identified` (always `TRUE`).
#' @references
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#' @seealso [imperfect()], [test_accuracy()]
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_study(n = 2000, prevalence = 0.2,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.85, B = 0.95),
#'                     verification_prob = c(0.2, 0.9, 0.9, 1),
#'                     reference_sensitivity = 0.95, reference_specificity = 0.98)
#' d <- baysesp_data(d, tests = c("A", "B"), reference = "reference")
#' # the proportions of positive reference results, from a fit with a perfect
#' # reference standard
#' fit <- baysesp(d, seed = 1)
#' reference_bounds(fit)
#' }
#' @export
reference_bounds <- function(fit, level = 0.95) {
  check_saturated_fit(fit, "reference_bounds()")
  check_perfect_fit(fit, "reference_bounds()")
  check_level(level)
  verified <- !fit@data@never_verified
  rho <- transparent_draws(fit)$phi1[, verified, drop = FALSE]
  draws <- cbind(`min Se[reference]` = apply(rho, 1, max),
                 `min Sp[reference]` = 1 - apply(rho, 1, min))
  summarise_draws(draws, level, identified = TRUE)
}

# Fixed sensitivity and specificity of the reference standard for
# accuracy_ratios(): NULL when the reference is perfect and none is given.
reference_ratios <- function(fit, se, sp) {
  for (x in list(list(se, "reference_sensitivity"), list(sp, "reference_specificity"))) {
    if (!is.null(x[[1]]) && (!is_scalar_number(x[[1]]) || x[[1]] <= 0 || x[[1]] > 1)) {
      stop("`", x[[2]], "` must be a single number in (0, 1].", call. = FALSE)
    }
  }
  check_perfect_fit(fit, "accuracy_ratios()")
  if (is.null(se) && is.null(sp)) return(NULL)
  if (!is.null(se) && !is.null(sp) && se + sp <= 1) {
    stop("`reference_sensitivity + reference_specificity` must be greater than 1.",
         call. = FALSE)
  }
  list(se = se, sp = sp)
}

# A_R and B_R for a reference standard of given accuracy. rho is the proportion
# of positive reference results among the verified subjects of each profile.
reference_identification <- function(t, reference, beta, rmat, data) {
  never <- data@never_verified
  rho <- if (is.null(t$rho)) t$phi1 else t$rho
  se <- reference$se
  sp <- reference$sp
  mar_case <- beta == 0
  if (!mar_case && (is.null(se) || is.null(sp))) {
    stop("With `odds_ratio` different from 1 the ratios depend on both ",
         "`reference_sensitivity` and `reference_specificity`.", call. = FALSE)
  }
  # draws compatible with the values given: 1 - Sp <= rho_t <= Se in every
  # profile with verified subjects
  ok <- rep(TRUE, nrow(rho))
  if (!is.null(sp)) ok <- ok & apply(rho[, !never, drop = FALSE] >= 1 - sp, 1, all)
  if (!is.null(se)) ok <- ok & apply(rho[, !never, drop = FALSE] <= se, 1, all)
  if (!any(ok)) {
    stop("No posterior draw is compatible with the accuracy given for the reference ",
         "standard; see reference_bounds().", call. = FALSE)
  }
  if (!all(ok)) {
    warning(sprintf("%.1f%% of the draws are not compatible with the accuracy given ",
                    100 * mean(!ok)), "for the reference standard and were left out.",
            call. = FALSE)
  }
  omega <- t$omega[ok, , drop = FALSE]
  rho <- rho[ok, , drop = FALSE]
  if (mar_case) {
    A <- if (!is.null(sp)) (omega * (rho - 1 + sp)) %*% rmat
    B <- if (!is.null(se)) (omega * (se - rho)) %*% rmat
  } else {
    t$phi1 <- pmin(pmax((rho - 1 + sp) / (se + sp - 1), 0), 1)
    t$v <- t$v[ok, , drop = FALSE]
    t$phi1[, never] <- 0.5      # never-verified profiles: not used
    psi <- profile_prevalence(t, beta, never)
    A <- (omega * psi) %*% rmat
    B <- (omega * (1 - psi)) %*% rmat
  }
  if (!is.null(A)) colnames(A) <- colnames(rmat)
  if (!is.null(B)) colnames(B) <- colnames(rmat)
  list(A = A, B = B, avoids_never = avoids_never(rmat, data))
}

# Bounds with an imperfect reference standard ---------------------------------
#
# Specification, Proposition 10.5 (model 3). For each draw of the identified
# parameters (omega, v, rho) the bounds of a quantity are its minimum and
# maximum when q (never-verified profiles) ranges over [0, 1], (Se_R, Sp_R) over
# the identified rectangle Se_R >= max rho, Sp_R >= 1 - min rho intersected
# with the intervals given, and beta over an interval. The quantity is monotone
# in every q_t (all in the same direction for rules that declare no
# never-verified profile positive), so q is 0 or 1. Under MAR it is a ratio of
# affine functions of (Se_R, 1 - Sp_R): the extremes are at the vertices of the
# rectangle. Under MNAR they can be inside the box: coarse grid, then a local
# search from the best grid point.

# A value or an interval in (0, 1] for the reference accuracy, as c(lower, upper).
reference_range <- function(x, argument, default) {
  if (is.null(x)) return(default)
  # a single value in (0, 1]; the ends of an interval in [0, 1]
  if (!is.numeric(x) || !length(x) %in% 1:2 || anyNA(x) || any(x < 0 | x > 1) ||
      max(x) == 0 || is.unsorted(x)) {
    stop("`", argument, "` must be a number in (0, 1] or an interval c(lower, upper) ",
         "within [0, 1].", call. = FALSE)
  }
  range(x)
}

# The odds ratio as an interval of beta = log(odds ratio).
beta_range <- function(fit, odds_ratio) {
  if (length(odds_ratio) == 2L) {
    if (!is.numeric(odds_ratio) || anyNA(odds_ratio) || any(odds_ratio <= 0) ||
        any(!is.finite(odds_ratio)) || is.unsorted(odds_ratio)) {
      stop("`odds_ratio` must be a positive number or an interval c(lower, upper).",
           call. = FALSE)
    }
    return(log(odds_ratio))
  }
  rep(log(resolve_odds_ratio(fit, odds_ratio)), 2)
}

# Prevalence, Se and Sp of each rule (columns in the order of by_rule()) for
# draws with identified parameters x and values se, sp, beta (one per draw) and
# q (0 or 1) in the never-verified profiles.
bounds_quantities <- function(x, se, sp, beta, q) {
  c0 <- 1 - sp
  # se = 1 - sp only at a corner with a single verified profile, where every
  # rho equals se: phi1 is then 1, the limit along the edges
  phi1 <- (x$rho - c0) / (se - c0)
  phi1[!is.finite(phi1)] <- 1
  phi1 <- pmin(pmax(phi1, 0), 1)
  e <- exp(-beta)
  phi0 <- phi1 * e / (1 - phi1 + phi1 * e)
  psi <- x$v * phi1 + (1 - x$v) * phi0
  psi[, x$never] <- q
  w <- x$omega * psi
  prevalence <- rowSums(w)
  healthy <- x$omega - w
  clamp <- function(v) pmin(pmax(v, 0), 1)
  # 1 - prevalence as the sum of its terms, which does not round below 0
  out <- by_rule(list(Se = clamp((w %*% x$rmat) / prevalence),
                      Sp = clamp(1 - (healthy %*% x$rmat) / rowSums(healthy))),
                 list(NULL, NULL))$draws
  cbind(prevalence = prevalence, out)
}

imperfect_bounds <- function(fit, rules, odds_ratio, reference_sensitivity,
                             reference_specificity, level) {
  check_saturated_fit(fit, "accuracy_bounds()")
  check_level(level)
  check_perfect_fit(fit, "accuracy_bounds()")
  se <- reference_range(reference_sensitivity, "reference_sensitivity", c(1, 1))
  sp <- reference_range(reference_specificity, "reference_specificity", c(1, 1))
  beta <- beta_range(fit, odds_ratio)
  rmat <- rule_matrix(as_rules(rules), fit@data)
  never <- fit@data@never_verified
  t <- transparent_draws(fit)
  rho <- if (is.null(t$rho)) t$phi1 else t$rho
  # identified rectangle, intersected with the intervals given
  lS <- pmax(se[1], apply(rho[, !never, drop = FALSE], 1, max))
  lP <- pmax(sp[1], 1 - apply(rho[, !never, drop = FALSE], 1, min))
  keep <- lS <= se[2] & lP <= sp[2] & se[2] + sp[2] > 1
  if (!any(keep)) {
    stop("No posterior draw is compatible with the accuracy given for the reference ",
         "standard; see reference_bounds().", call. = FALSE)
  }
  if (!all(keep)) {
    warning(sprintf("%.1f%% of the draws are not compatible with the accuracy given ",
                    100 * mean(!keep)), "for the reference standard and were left out.",
            call. = FALSE)
  }
  x <- list(omega = t$omega[keep, , drop = FALSE], v = t$v[keep, , drop = FALSE],
            rho = rho[keep, , drop = FALSE], never = never, rmat = rmat)
  box <- cbind(se_lo = lS[keep], se_hi = se[2], sp_lo = lP[keep], sp_hi = sp[2],
               b_lo = beta[1], b_hi = beta[2])
  usable <- c(TRUE, rep(avoids_never(rmat, fit@data), each = 2))
  # with every subject verified psi = phi1 whatever the odds ratio, so the
  # quantities are ratios of linear functions as under MAR
  linear <- (beta[1] == 0 && beta[2] == 0) || fit@data@complete_verification
  extremes <- if (linear) vertex_extremes(x, box) else search_extremes(x, box, usable)

  tail <- (1 - level) / 2
  na_if <- function(v) ifelse(usable, v, NA_real_)
  data.frame(
    quantity = colnames(extremes$lower),
    lower_bound = na_if(apply(extremes$lower, 2, stats::median)),
    upper_bound = na_if(apply(extremes$upper, 2, stats::median)),
    lower = na_if(apply(extremes$lower, 2, stats::quantile, probs = tail, names = FALSE)),
    upper = na_if(apply(extremes$upper, 2, stats::quantile, probs = 1 - tail, names = FALSE)),
    row.names = NULL
  )
}

# MAR: the 4 vertices of the rectangle, with q = 0 and q = 1 (8 evaluations).
vertex_extremes <- function(x, box) {
  values <- list()
  for (s in c("se_lo", "se_hi")) for (p in c("sp_lo", "sp_hi")) for (q in 0:1) {
    values[[length(values) + 1L]] <- bounds_quantities(x, box[, s], box[, p], 0, q)
  }
  list(lower = Reduce(function(a, b) pmin(a, b, na.rm = TRUE), values),
       upper = Reduce(function(a, b) pmax(a, b, na.rm = TRUE), values))
}

# MNAR: for each draw and quantity, a coarse grid on the box of (Se_R, Sp_R,
# beta), then optim(L-BFGS-B) from the best grid point. q is at the vertex
# given by the monotonicity in q: the prevalence is smallest with q = 0, the
# sensitivity and specificity of a rule that declares no never-verified profile
# positive with q = 1. ponytail: 5 points per side and one local search per
# draw and quantity; a draw-wise loop, about 1 ms per search.
search_extremes <- function(x, box, usable, points = 5L) {
  free <- c(se = box[1, "se_hi"] > min(box[, "se_lo"]), sp = box[1, "sp_hi"] > min(box[, "sp_lo"]),
            b = box[1, "b_hi"] > box[1, "b_lo"])
  # point on the box from coordinates u in [0, 1]^3
  at <- function(u, rows) {
    list(se = box[rows, "se_lo"] + u[1] * (box[rows, "se_hi"] - box[rows, "se_lo"]),
         sp = box[rows, "sp_lo"] + u[2] * (box[rows, "sp_hi"] - box[rows, "sp_lo"]),
         b = box[rows, "b_lo"] + u[3] * (box[rows, "b_hi"] - box[rows, "b_lo"]))
  }
  side <- function(f) if (f) seq(0, 1, length.out = points) else 0
  grid <- as.matrix(expand.grid(side(free[1]), side(free[2]), side(free[3])))
  n <- nrow(x$omega)
  rows <- seq_len(n)
  value <- function(u, rows, q) {
    p <- at(u, rows)
    xs <- lapply(x, function(m) if (is.matrix(m) && nrow(m) == n) m[rows, , drop = FALSE] else m)
    xs$rmat <- x$rmat
    bounds_quantities(xs, p$se, p$sp, p$b, q)
  }
  # values on the grid: a list over q = 0, 1 of arrays draws x quantities x points
  on_grid <- lapply(0:1, function(q) {
    simplify2array(lapply(seq_len(nrow(grid)), function(g) value(grid[g, ], rows, q)))
  })
  K <- dim(on_grid[[1]])[2]
  names <- dimnames(on_grid[[1]])[[2]]
  lower <- upper <- matrix(NA_real_, n, K, dimnames = list(NULL, names))
  for (k in which(usable[seq_len(K)])) {
    for (direction in c(-1, 1)) {           # -1 minimum, +1 maximum
      q <- if (k == 1L) as.integer(direction > 0) else as.integer(direction < 0)
      g <- on_grid[[q + 1L]][, k, , drop = FALSE]
      best <- apply(matrix(g, n), 1, function(v) {
        if (all(is.na(v))) NA_integer_ else which.max(direction * v)
      })
      result <- vapply(rows, function(i) {
        if (is.na(best[i])) return(NA_real_)
        start <- grid[best[i], ]
        if (!any(free)) return(g[i, 1, best[i]])
        # a quantity can be undefined at an edge of the box (a prevalence of 0
        # or 1): there it counts as the worst value, so the search moves away
        f <- function(z) {
          u <- start
          u[free] <- z
          out <- -direction * value(u, i, q)[, k]
          if (is.finite(out)) out else 1e10
        }
        o <- stats::optim(start[free], f, method = "L-BFGS-B",
                          lower = rep(0, sum(free)), upper = rep(1, sum(free)))
        candidates <- c(-o$value * direction, g[i, 1, best[i]])
        if (direction > 0) max(candidates) else min(candidates)
      }, numeric(1))
      if (direction < 0) lower[, k] <- result else upper[, k] <- result
    }
  }
  list(lower = lower, upper = upper)
}

# The analyses that pair the proportions of positive reference results with a
# reference accuracy need their posterior with a perfect reference: with
# `reference = imperfect()` the fit restricts (fixed values) or reweights
# (priors) them (specification, Proposition 9.7 and section 10.5).
check_perfect_fit <- function(fit, what) {
  if (!S7::S7_inherits(fit@model@reference, perfect)) {
    stop(what, " needs a model fitted with `reference = perfect()`: with ",
         "`reference = imperfect()` the proportions of positive reference results are ",
         "restricted by the reference accuracy of the fit. Fit the same model with ",
         "`reference = perfect()` and give the accuracy of the reference standard here.",
         call. = FALSE)
  }
}
