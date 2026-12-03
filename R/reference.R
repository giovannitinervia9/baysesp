#' @include priors.R generics.R
NULL

#' Reference standards
#'
#' `reference_standard` is the abstract parent class of the assumptions on the
#' accuracy of the reference standard, the test applied to the verified
#' subjects. It cannot be instantiated: the concrete assumptions are a
#' reference without errors and a reference with errors. Each has its own page.
#'
#' @seealso [perfect()], [imperfect()]
#' @examples
#' S7::S7_inherits(perfect(), reference_standard)
#' @export
reference_standard <- S7::new_class("reference_standard", abstract = TRUE)

#' Perfect reference standard
#'
#' `perfect()` is the assumption that the reference standard has no errors:
#' its result \eqn{R} on a verified subject is the disease status \eqn{D}. The
#' function has no arguments.
#'
#' @details
#' With \eqn{R} the result of the reference standard and \eqn{D} the disease
#' status, the assumption is \eqn{P(R = D) = 1}: the sensitivity and the
#' specificity of the reference standard are both 1. The verified subjects
#' with a positive reference result are then diseased and those with a
#' negative result are healthy, so the counts \eqn{n_{t,1}} and \eqn{n_{t,0}}
#' of verified positive and negative subjects with profile \eqn{t} are counts
#' of diseased and healthy subjects.
#'
#' When the reference standard can misclassify, treating it as perfect biases
#' the accuracy of the tests (Joseph et al., 1995; Umemneku Chikere et al., 2019).
#'
#' @return An object of class `perfect`.
#' @references
#' Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of disease prevalence and the parameters of diagnostic tests in the absence of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272. \doi{10.1093/oxfordjournals.aje.a117428}
#'
#' Umemneku Chikere, C. M., Wilson, K., Graziadio, S., Vale, L. and Allen, A. J. (2019). Diagnostic test evaluation methodology: A systematic review of methods employed to evaluate diagnostic tests in the absence of gold standard -- An update. *PLOS ONE*, 14(10), e0223832. \doi{10.1371/journal.pone.0223832}
#' @seealso [imperfect()], [reference_standard]
#' @examples
#' perfect()
#' @export
perfect <- S7::new_class("perfect", parent = reference_standard)

S7::method(print_generic, perfect) <- function(x, ...) {
  cat("<perfect> reference standard without errors\n")
  invisible(x)
}

#' Imperfect reference standard
#'
#' `imperfect()` is the assumption that the reference standard can
#' misclassify: its result \eqn{R} on a verified subject may differ from the
#' disease status \eqn{D}. Its accuracy is either known, given as two fixed
#' values, or uncertain, given as priors.
#'
#' @details
#' Let \eqn{T} be the response profile of the tests, \eqn{D} the disease status
#' and \eqn{R} the result of the reference standard. The accuracy of the
#' reference standard in the subjects with profile \eqn{t} is
#' \deqn{s_{1,t} = P(R = 1 \mid D = 1, T = t), \qquad s_{0,t} = P(R = 1 \mid D = 0, T = t),}
#' so that its sensitivity is \eqn{s_{1,t}} and its specificity
#' \eqn{1 - s_{0,t}}. The reference standard is assumed better than chance in
#' every profile, \eqn{s_{1,t} > s_{0,t}}; without this, the labels "diseased"
#' and "healthy" could be exchanged.
#'
#' `dependence` states how \eqn{s_{d,t}} varies across profiles:
#' - `"none"`: the reference standard is conditionally independent of the
#'   tests given the disease, so \eqn{s_{1,t} = Se_R} and
#'   \eqn{s_{0,t} = 1 - Sp_R} for every profile (Joseph et al., 1995). The
#'   constraint is \eqn{Se_R + Sp_R > 1}. `sensitivity_prior` is the prior on
#'   \eqn{Se_R} and `specificity_prior` the prior on \eqn{Sp_R}.
#' - `"test"`: the log odds of a positive reference result depend on each
#'   test result,
#'   \deqn{\mathrm{logit}\,s_{d,t} = \mu_d + \sum_{k=1}^K \gamma_{d,k} t_k,}
#'   where \eqn{\gamma_{d,k}} is the log odds ratio between the reference
#'   standard and test \eqn{k} in class \eqn{d} (Dendukuri and Joseph, 2001).
#'   `sensitivity_prior` is the prior on \eqn{\mathrm{expit}(\mu_1)}, the
#'   sensitivity in the subjects with all tests negative, `specificity_prior`
#'   the prior on \eqn{1 - \mathrm{expit}(\mu_0)}, the specificity in the same
#'   subjects, and `dependence_prior` the prior on each \eqn{\gamma_{d,k}}. The
#'   constraint \eqn{s_{1,t} > s_{0,t}} is imposed through \eqn{\mu_1 > \mu_0}
#'   and \eqn{\gamma_{1,k} \ge \gamma_{0,k}}.
#' - `"profile"`: each profile has its own sensitivity \eqn{Se_{R,t}} and
#'   specificity \eqn{Sp_{R,t}}, drawn from a common distribution:
#'   \deqn{\mathrm{logit}\,Se_{R,t} \sim N(m_1, \tau_1^2), \qquad \mathrm{logit}\,Sp_{R,t} \sim N(m_0, \tau_0^2),}
#'   the second truncated to \eqn{Sp_{R,t} > 1 - Se_{R,t}}. `sensitivity_prior`
#'   is the prior on \eqn{\mathrm{expit}(m_1)}, the typical sensitivity,
#'   `specificity_prior` the prior on \eqn{\mathrm{expit}(m_0)}, the typical
#'   specificity, and `heterogeneity_prior` the prior on \eqn{\tau_1} and
#'   \eqn{\tau_0}, truncated to positive values. The deviations of the
#'   profiles from the typical values are exchangeable: a dependence with a
#'   direction is expressed by `dependence = "test"`.
#'
#' The data identify, for each profile with verified subjects, only the
#' proportion of positive reference results among them,
#' \eqn{\rho_t = s_{0,t} + (s_{1,t} - s_{0,t})\,\phi^{(1)}_t}, where
#' \eqn{\phi^{(1)}_t} is the proportion of diseased among the verified
#' subjects with profile \eqn{t}. The accuracy of the reference standard is
#' therefore not identified: what is concluded about it comes from the fixed
#' values or from the priors, which are required and have no default
#' (Gustafson, 2015).
#'
#' How much the data still restrict the model depends on `dependence`. A
#' reference accuracy is compatible with the data only if
#' \eqn{s_{0,t} \le \rho_t \le s_{1,t}} in every verified profile. With
#' `"profile"` each profile has its own \eqn{s_{1,t}} and \eqn{s_{0,t}}, so
#' for any proportion of diseased \eqn{\phi^{(1)}_t} in \eqn{[0, 1]} there is
#' a reference accuracy that reproduces \eqn{\rho_t}: the data give no
#' information on the accuracy in each profile, and the prevalence,
#' sensitivities, specificities and predictive values follow entirely from
#' `sensitivity_prior`, `specificity_prior` and `heterogeneity_prior`. With
#' `"test"` the inequalities above restrict \eqn{\mu_d} and
#' \eqn{\gamma_{d,k}}, but only weakly, especially when the tests are close to
#' conditionally independent given disease: the log odds of disease given the
#' profile are then additive in the test results, so a reference standard
#' whose accuracy changes additively with the tests can reproduce the data
#' almost as well as the disease does. In that case `dependence_prior` and the
#' priors on the reference accuracy are decisive. With a single test (\eqn{K = 1})
#' the two levels coincide. Comparing prior and posterior with
#' [prior_posterior()] and refitting with different priors shows how much the
#' results depend on them.
#'
#' @param sensitivity,specificity Known sensitivity and specificity of the
#'   reference standard: two single numbers in (0, 1] with
#'   `sensitivity + specificity > 1`. With both equal to 1 the model fitted
#'   is the same as with `reference = perfect()`, but the results are still
#'   those of a reference standard with assumed accuracy (for example, no
#'   quantity is marked as identified): use `reference = perfect()` for a
#'   reference standard without errors. Default `NULL`, meaning that they are not
#'   given. Give both of them, or `sensitivity_prior` and `specificity_prior`,
#'   but not both pairs. Fixed values are allowed only with
#'   `dependence = "none"`.
#' @param sensitivity_prior,specificity_prior Priors on the sensitivity and on
#'   the specificity of the reference standard. Each is a prior on a
#'   probability, such as [prior_beta()] or [elicit_beta()]; priors on the real
#'   line are not accepted. Their meaning depends on `dependence` (see
#'   Details). Default `NULL`, meaning that they are not given.
#' @param dependence A single string: `"none"` (default), `"test"` or
#'   `"profile"`, the dependence between the reference standard and the tests
#'   given the disease (see Details).
#' @param dependence_prior Prior on the log odds ratios \eqn{\gamma_{d,k}}
#'   between the reference standard and each test. It must act on the real
#'   line, such as [prior_normal()] or [prior_student()]. It has no default: it
#'   is required with `dependence = "test"` and not allowed otherwise.
#'   `prior_normal(0, 0.5)` is a possible starting point: with a sensitivity of
#'   0.90 in the subjects with all tests negative, and the constraint
#'   \eqn{\gamma_{1,k} \ge \gamma_{0,k}}, it puts 95% of the sensitivity with
#'   one positive test between about 0.84 and 0.97.
#' @param heterogeneity_prior Prior on \eqn{\tau_1} and \eqn{\tau_0}, the
#'   standard deviations across profiles of the logit sensitivity and of the
#'   logit specificity of the reference standard. It must act on the real line,
#'   such as [prior_normal()] or [prior_student()], and is truncated to
#'   positive values, so `prior_normal(0, s)` is a half-normal. It has no
#'   default: it is required with `dependence = "profile"` and not allowed
#'   otherwise. `prior_normal(0, 0.5)` is a possible starting point: with a
#'   typical sensitivity of 0.90, \eqn{\tau_1 = 0.5} puts the sensitivity of
#'   95% of the profiles between about 0.77 and 0.96.
#' @return An object of class `imperfect`.
#' @references
#' Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the conditional dependence between multiple diagnostic tests. *Biometrics*, 57(1), 158–167. \doi{10.1111/j.0006-341X.2001.00158.x}
#'
#' Gustafson, P. (2015). *Bayesian Inference for Partially Identified Models: Exploring the Limits of Limited Data*. Chapman & Hall/CRC, Boca Raton, FL.
#'
#' Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of disease prevalence and the parameters of diagnostic tests in the absence of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272. \doi{10.1093/oxfordjournals.aje.a117428}
#' @seealso [perfect()], [reference_standard]
#' @examples
#' imperfect(sensitivity = 0.90, specificity = 0.98)
#' imperfect(sensitivity_prior = prior_beta(0.90, 100),
#'           specificity_prior = prior_beta(0.98, 200))
#' imperfect(sensitivity_prior = prior_beta(0.90, 100),
#'           specificity_prior = prior_beta(0.98, 200),
#'           dependence = "test", dependence_prior = prior_normal(0, 0.5))
#' @export
imperfect <- S7::new_class(
  "imperfect",
  parent = reference_standard,
  properties = list(
    sensitivity = S7::new_union(NULL, S7::class_numeric),
    specificity = S7::new_union(NULL, S7::class_numeric),
    sensitivity_prior = S7::new_union(NULL, prior_distribution),
    specificity_prior = S7::new_union(NULL, prior_distribution),
    dependence = S7::class_character,
    dependence_prior = S7::new_union(NULL, prior_distribution),
    heterogeneity_prior = S7::new_union(NULL, prior_distribution)
  ),
  constructor = function(sensitivity = NULL, specificity = NULL,
                         sensitivity_prior = NULL, specificity_prior = NULL,
                         dependence = c("none", "test", "profile"),
                         dependence_prior = NULL, heterogeneity_prior = NULL) {
    dependence <- match.arg(dependence)
    S7::new_object(S7::S7_object(), sensitivity = sensitivity,
                   specificity = specificity, sensitivity_prior = sensitivity_prior,
                   specificity_prior = specificity_prior, dependence = dependence,
                   dependence_prior = dependence_prior,
                   heterogeneity_prior = heterogeneity_prior)
  },
  validator = function(self) {
    if (length(self@dependence) != 1L ||
        !self@dependence %in% c("none", "test", "profile")) {
      return("@dependence must be \"none\", \"test\" or \"profile\"")
    }
    values <- !c(is.null(self@sensitivity), is.null(self@specificity))
    priors <- !c(is.null(self@sensitivity_prior), is.null(self@specificity_prior))
    if (any(values) && any(priors)) {
      return("give `sensitivity` and `specificity`, or `sensitivity_prior` and `specificity_prior`, not both")
    }
    if (!all(values) && !all(priors)) {
      return(paste("the accuracy of the reference standard has no default: give",
                   "`sensitivity` and `specificity` (known values), or",
                   "`sensitivity_prior` and `specificity_prior`"))
    }
    if (all(values)) {
      for (name in c("sensitivity", "specificity")) {
        x <- S7::prop(self, name)
        if (!is_scalar_number(x) || x <= 0 || x > 1) {
          return(sprintf("@%s must be a single number in (0, 1]", name))
        }
      }
      if (self@sensitivity + self@specificity <= 1) {
        return("@sensitivity + @specificity must be greater than 1")
      }
      if (self@dependence != "none") {
        return("fixed values of `sensitivity` and `specificity` need `dependence = \"none\"`")
      }
    } else {
      for (name in c("sensitivity_prior", "specificity_prior")) {
        if (S7::prop(self, name)@support != "probability") {
          return(sprintf("`%s` must be a prior on a probability, such as prior_beta()", name))
        }
      }
    }
    hint <- " (for example prior_normal(0, 0.5))"
    for (x in list(c("dependence_prior", "test"), c("heterogeneity_prior", "profile"))) {
      prior <- S7::prop(self, x[1])
      if (self@dependence == x[2] && is.null(prior)) {
        return(sprintf("`dependence = \"%s\"` needs `%s`, which has no default%s",
                       x[2], x[1], hint))
      }
      if (self@dependence != x[2] && !is.null(prior)) {
        return(sprintf("`%s` is used only with `dependence = \"%s\"`", x[1], x[2]))
      }
      if (!is.null(prior)) {
        problem <- tryCatch(check_prior(prior, "real", x[1]), error = conditionMessage)
        if (is.character(problem)) return(problem)
      }
    }
  }
)

S7::method(print_generic, imperfect) <- function(x, ...) {
  if (!is.null(x@sensitivity)) {
    cat("<imperfect> reference standard with known accuracy\n",
        "  sensitivity: ", format_number(x@sensitivity), "\n",
        "  specificity: ", format_number(x@specificity), "\n", sep = "")
    return(invisible(x))
  }
  cat("<imperfect> reference standard with uncertain accuracy\n",
      "  sensitivity_prior:   ", prior_label(x@sensitivity_prior), "\n",
      "  specificity_prior:   ", prior_label(x@specificity_prior), "\n",
      "  dependence:          ", x@dependence, "\n",
      if (!is.null(x@dependence_prior))
        paste0("  dependence_prior:    ", prior_label(x@dependence_prior), "\n"),
      if (!is.null(x@heterogeneity_prior))
        paste0("  heterogeneity_prior: ", prior_label(x@heterogeneity_prior), "\n"),
      sep = "")
  invisible(x)
}

# Label of a reference standard, for the print() methods of the models.
reference_label <- function(x) {
  if (S7::S7_inherits(x, perfect)) return("perfect")
  if (!is.null(x@sensitivity)) {
    return(sprintf("imperfect, sensitivity = %s, specificity = %s",
                   format_number(x@sensitivity), format_number(x@specificity)))
  }
  sprintf("imperfect, priors, dependence = \"%s\"", x@dependence)
}

#' Grid of reference standards of known accuracy
#'
#' Builds the reference standards for every pair of a sensitivity and a
#' specificity, for a sensitivity analysis over the accuracy of the reference
#' standard with `sensitivity_analysis(reference = )`.
#'
#' @param sensitivity,specificity Numeric vectors of values in (0, 1], the
#'   sensitivities and specificities of the reference standard. Every pair
#'   must have `sensitivity + specificity > 1`.
#' @return A list of reference standards, one for each pair, with the
#'   sensitivity varying fastest: `imperfect(sensitivity = , specificity = )`,
#'   or `perfect()` for the pair (1, 1).
#' @seealso [imperfect()], [sensitivity_analysis()]
#' @examples
#' reference_grid(sensitivity = c(0.9, 1), specificity = c(0.95, 1))
#' @export
reference_grid <- function(sensitivity, specificity) {
  if (!length(sensitivity) || !length(specificity)) {
    stop("`sensitivity` and `specificity` must have at least one value.", call. = FALSE)
  }
  pairs <- expand.grid(se = sensitivity, sp = specificity)
  lapply(seq_len(nrow(pairs)), function(i) {
    if (isTRUE(pairs$se[i] == 1 && pairs$sp[i] == 1)) return(perfect())
    imperfect(sensitivity = pairs$se[i], specificity = pairs$sp[i])
  })
}
