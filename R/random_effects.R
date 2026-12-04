#' @include models.R generics.R
NULL

#' Random effects model
#'
#' Models the joint distribution of the test results with one continuous
#' latent variable \eqn{Z \sim N(0, 1)}, independent of the disease and that
#' can be read as the severity of the condition. Within each disease class the
#' tests are independent given \eqn{Z}, and they are dependent overall because
#' they share \eqn{Z}. The model needs at least two tests.
#'
#' @details
#' Let \eqn{t = (t_1, \dots, t_K)} be a response profile, with \eqn{t_k = 1}
#' for a positive result, and \eqn{d \in \{0, 1\}} the disease status. Given
#' \eqn{D = d} and \eqn{Z = z}, the test results are independent and
#' \deqn{P(T_k = 1 \mid D = d, Z = z) = \Phi(a_{dk} + b_{dk} z),}
#' where \eqn{\Phi} is the standard normal distribution function, \eqn{a_{dk}}
#' is an intercept and \eqn{b_{dk}} a loading, for each test \eqn{k} and class
#' \eqn{d}. The model has \eqn{2K} intercepts and loadings per class, plus the
#' prevalence \eqn{\pi = P(D = 1)}. This is the Gaussian random effects (probit
#' latent variable) model for conditional dependence between tests
#' (Qu et al., 1996; Dendukuri and Joseph, 2001).
#'
#' Integrating out \eqn{Z} gives the probability of each profile in class
#' \eqn{d}, \eqn{\theta_{d,t} = P(T = t \mid D = d)}:
#' \deqn{\theta_{d,t} = \int \prod_{k=1}^{K} \Phi(a_{dk} + b_{dk} z)^{t_k}\,
#' [1 - \Phi(a_{dk} + b_{dk} z)]^{1 - t_k}\,\phi(z)\,dz,}
#' where \eqn{\phi} is the standard normal density. The integral is computed
#' by Gauss-Hermite quadrature with \eqn{Q} nodes \eqn{z_q} and weights
#' \eqn{w_q}, \eqn{q = 1, \dots, Q}, chosen for the standard normal
#' distribution:
#' \deqn{\theta_{d,t} \approx \sum_{q=1}^{Q} w_q \prod_{k=1}^{K}
#' \Phi(a_{dk} + b_{dk} z_q)^{t_k}\, [1 - \Phi(a_{dk} + b_{dk} z_q)]^{1 - t_k},}
#' with \eqn{Q} set by `quad_nodes` (default 32). The rule is exact for
#' polynomials in \eqn{z} of degree up to \eqn{2Q - 1}. The integrand is
#' smooth, but it changes faster in \eqn{z} as the loadings grow, so the error
#' grows with them. With 32 nodes and \eqn{a_{dk}/\sqrt{1 + b_{dk}^2} = 0.7},
#' that is \eqn{P(T_k = 1 \mid D = d) = \Phi(0.7) \approx 0.76}, the absolute
#' error on this probability is about \eqn{10^{-7}} for \eqn{b_{dk} = 2},
#' \eqn{8 \times 10^{-5}} for \eqn{b_{dk} = 3} and
#' \eqn{5 \times 10^{-3}} for \eqn{b_{dk} = 5}; with 64 nodes it is about
#' \eqn{10^{-7}} for \eqn{b_{dk} = 3} and \eqn{3 \times 10^{-4}} for
#' \eqn{b_{dk} = 5}.
#'
#' **Check of the quadrature after the fit.** After sampling, [baysesp()]
#' takes 200 posterior draws, evenly spaced over the iterations of all the
#' chains, and for each of them recomputes \eqn{\theta_{d,t}} for both classes
#' \eqn{d} and every profile \eqn{t} from the intercepts \eqn{a_{dk}} and the
#' loadings \eqn{b_{dk}} of the draw, once with \eqn{Q} nodes and once with
#' \eqn{2Q} nodes. Since the rule with \eqn{2Q} nodes is much more accurate,
#' the difference between the two estimates the error of the rule with
#' \eqn{Q} nodes. If the largest absolute difference exceeds \eqn{10^{-4}},
#' [baysesp()] gives a warning that reports it and suggests refitting with
#' twice the nodes, for example with `model = random_effects(quad_nodes = 64)`
#' after a fit with the default. The check takes well under a second and is not
#' made on draws from the prior alone.
#'
#' Integrating out \eqn{Z} also gives the marginal probits
#' \deqn{P(T_k = 1 \mid D = d) = \Phi(m_{dk}), \qquad
#' m_{dk} = \frac{a_{dk}}{\sqrt{1 + b_{dk}^2}},}
#' so that the sensitivity of test \eqn{k} is \eqn{Se_k = \Phi(m_{1k})} and
#' its specificity is \eqn{Sp_k = 1 - \Phi(m_{0k})}. The model is sampled in
#' the marginal probits \eqn{m_{dk}}, which the data inform directly, and
#' \eqn{a_{dk} = m_{dk}\sqrt{1 + b_{dk}^2}}. Since \eqn{Se_k = \Phi(m_{1k})} and
#' \eqn{Sp_k = 1 - \Phi(m_{0k})} whatever the loadings, `sensitivity_prior` and
#' `specificity_prior` are translated into priors on \eqn{m_{1k}} and
#' \eqn{m_{0k}} and are exactly the priors of the marginal sensitivity and
#' specificity. The uniform default corresponds to a standard normal prior on
#' \eqn{m_{dk}}.
#'
#' The loadings describe the dependence between the tests within each class.
#' Given \eqn{D = d}, the covariance between tests \eqn{j} and \eqn{k} has the
#' sign of \eqn{b_{dj} b_{dk}}: a positive product means the tests tend to
#' agree beyond what the disease explains, a negative product means they tend
#' to disagree. The size of the loadings sets the strength of the dependence,
#' and a loading close to 0 makes its test almost independent of the others in
#' that class. Loadings are specific to each class, so the dependence can
#' differ between diseased and healthy subjects.
#'
#' Let \eqn{n_{t,1}} and \eqn{n_{t,0}} be the numbers of verified diseased and
#' verified healthy subjects with profile \eqn{t}, \eqn{u_t} the number of
#' unverified subjects with profile \eqn{t}, \eqn{\pi_1 = \pi} and
#' \eqn{\pi_0 = 1 - \pi}. The log-likelihood of the aggregated data is
#' \deqn{\ell = \sum_t \Big[\sum_{d} n_{t,d} \log(\pi_d\,\theta_{d,t}\,
#' \lambda_{t,d}) + u_t \log \sum_{d} \pi_d\,\theta_{d,t}\,(1 - \lambda_{t,d})\Big],}
#' where \eqn{\lambda_{t,d} = P(V = 1 \mid T = t, D = d)} is the probability of
#' verification.
#' Dependence models with partial verification of this kind are discussed by
#' Albert and Dodd (2008).
#'
#' With `verification = mar()` (missing at random) the verification probability does not depend on the
#' disease status (Rubin, 1976), so the verification terms carry no information on the
#' parameters and are dropped:
#' \deqn{\ell = \sum_t \Big[\sum_{d} n_{t,d} \log(\pi_d\,\theta_{d,t}) +
#' u_t \log \sum_{d} \pi_d\,\theta_{d,t}\Big] + \textrm{const.}}
#'
#' With `verification = mnar()` (missing not at random) the verification probability depends on the disease
#' status (Kosinski and Barnhart, 2003): \eqn{\mathrm{logit}\,\lambda_{t,d} = \alpha_t + \beta d} for every
#' profile with at least one verified subject, while \eqn{\lambda_{t,d} = 0}
#' for profiles that are never verified. The parameter \eqn{\beta} is the log
#' odds ratio of verification between diseased and healthy subjects with the
#' same profile; \eqn{\beta > 0} means that the diseased are verified more
#' often, and \eqn{\exp(-\beta)} is the odds ratio of disease between unverified
#' and verified subjects with the same profile. With `by_profile = TRUE` in
#' `verification = mnar(by_profile = TRUE)`, each profile has its own \eqn{\beta_t}.
#'
#' The data do not inform every parameter directly. The probabilities
#' \eqn{\theta_{d,t}} of the profiles that are never verified are determined
#' only by the assumed latent structure, and under MNAR the parameter
#' \eqn{\beta} is also informed only by that structure. Both depend on the
#' correctness of the model, so the results on these quantities are fragile
#' if the structure is wrong (Albert and Dodd, 2004).
#'
#' **Constraint on the signs of the loadings.** Since \eqn{Z} and \eqn{-Z}
#' have the same distribution, changing the sign of all the loadings of a class
#' gives exactly the same profile probabilities: the parameters
#' \eqn{(a_{d1}, \dots, a_{dK}, b_{d1}, \dots, b_{dK})} and
#' \eqn{(a_{d1}, \dots, a_{dK}, -b_{d1}, \dots, -b_{dK})} fit the data equally
#' well. Without a constraint the posterior would have two mirror-image modes,
#' and different chains could settle in different ones. Two constraints are
#' available:
#'
#' - `positive_loadings = TRUE` (default): all the loadings are positive. The
#'   mirror image is excluded entirely, and every pair of tests is positively
#'   dependent within each class: the tests tend to err together, as is usual
#'   for tests that measure the same condition. Negative dependence cannot be
#'   represented, and independence (all loadings 0) is on the boundary of the
#'   parameter space: when the tests are in fact conditionally independent,
#'   the posterior keeps some positive dependence. The accuracy of each test is
#'   then estimated well, but quantities driven by the dependence are not: in
#'   simulations with independent tests, the 95% interval for the
#'   sensitivity of the rule "any test positive" covered the true value in
#'   only about 75% of the datasets, because the true value lies at the edge of what the model can represent.
#'   Compare the model with `loglinear(interaction_order = 1)` in
#'   [compare_models()] before relying on such quantities.
#' - `positive_loadings = FALSE`: only the first loading of each class is
#'   positive, the others can take any sign, so any sign of dependence is
#'   allowed. This removes the mirror image only when the first loading is
#'   clearly away from 0. When it is close to 0, for example because the first
#'   test is nearly independent of the others, the mirror-image configuration
#'   (first loading near 0, the others with the opposite sign) can be reached
#'   continuously, and the posterior keeps a second mode. Chains that settle in
#'   different modes give different estimates (R-hat well above 1), and the
#'   sampler can produce divergent transitions near the boundary. On simulated
#'   data with dependent tests this happens in most fits. Use this option only
#'   when negative dependence is plausible, with several chains, and check that
#'   the chains agree.
#'
#' **Reference standard and complete verification.** With
#' `reference = imperfect()` the result \eqn{R} of the reference standard on a
#' verified subject may differ from the disease status \eqn{D}: with
#' \eqn{s_{d,t} = P(R = 1 \mid D = d, T = t)}, the verified subjects with
#' profile \eqn{t} and result \eqn{r} have probability
#' \eqn{\sum_d \pi_d\, \theta_{d,t}\, s_{d,t}^r (1 - s_{d,t})^{1 - r} \lambda_{t,d}}
#' in place of \eqn{\pi_r\, \theta_{r,t}\, \lambda_{t,r}}, while the unverified
#' subjects keep their probability (Joseph et al., 1995). The accuracy of the
#' reference standard has fixed values or priors, the same in every profile or
#' depending on the tests. When every subject is verified, the verification
#' probabilities are 1 and have no parameters, and `verification = mnar()` is
#' not allowed.
#'
#' @param prevalence_prior Prior on the prevalence \eqn{\pi}: a single prior,
#'   either on a probability, such as `prior_beta()`, which acts on \eqn{\pi},
#'   or on the real line, such as `prior_normal()`, which acts on
#'   \eqn{\mathrm{logit}\,\pi}. Default `prior_beta(0.5, 2)`, the uniform
#'   distribution on (0, 1).
#' @param sensitivity_prior,specificity_prior Priors on the sensitivity and
#'   on the specificity of the tests: a single prior on a probability,
#'   `prior_beta()` or `elicit_beta()`, used for all tests, or a list with one
#'   such prior per test, in the order of the tests. Default
#'   `prior_beta(0.5, 2)`, the uniform distribution on (0, 1). They are the
#'   priors of the marginal sensitivity and specificity, see Details.
#' @param loadings_prior Prior on the loadings \eqn{b_{dk}}, a real-valued prior
#'   applied to all \eqn{2K} loadings with the same prior, for example
#'   `prior_normal()`. If `positive_loadings = TRUE` the prior is restricted to
#'   positive values for all loadings; if `FALSE` it is restricted to positive
#'   values only for the first loading of each class, the others are real.
#'   Default `prior_normal(0, 1)`.
#' @param positive_loadings A single logical value, `TRUE` or `FALSE`, not
#'   `NA`. If `TRUE` (default), all the loadings are positive, so the tests can
#'   only be positively dependent within each class. If `FALSE`, only the first
#'   loading of each class is positive and the others can take any sign, which
#'   can make the sampler unreliable. See Details for why a constraint is
#'   needed and how the two options behave.
#' @param quad_nodes Number \eqn{Q} of Gauss-Hermite nodes used to integrate
#'   out \eqn{Z} in the profile probabilities \eqn{\theta_{d,t}}: a single
#'   whole number, at least 2. Default `32`. More nodes make the integral more
#'   accurate when the loadings are large (see Details), for example
#'   `random_effects(quad_nodes = 64)`, at a cost: the time to evaluate the
#'   likelihood, and hence the time of the fit, grows in proportion to
#'   `quad_nodes`. Increase it when [baysesp()] warns that the quadrature may
#'   be inaccurate.
#' @param verification Verification mechanism: an object of class `mar`
#'   (default, `mar()`) or `mnar()`. The priors of the verification mechanism
#'   (for example `verification = mnar(odds_ratio_prior = prior_normal(0, 1), by_profile = TRUE)`) are set in
#'   that object, not in this function.
#' @param reference Reference standard: `perfect()` (the default), a
#'   reference standard without errors, or `imperfect()`, one that can
#'   misclassify.
#' @return An object of class `random_effects`.
#' @references
#' Albert, P. S. and Dodd, L. E. (2004). A cautionary note on the robustness of latent class models for estimating diagnostic error without a gold standard. *Biometrics*, 60(2), 427–435. \doi{10.1111/j.0006-341X.2004.00187.x}
#'
#' Albert, P. S. and Dodd, L. E. (2008). On estimating diagnostic accuracy from studies with multiple raters and partial gold standard evaluation. *Journal of the American Statistical Association*, 103(481), 61–73. \doi{10.1198/016214507000000329}
#'
#' Dendukuri, N. and Joseph, L. (2001). Bayesian approaches to modeling the conditional dependence between multiple diagnostic tests. *Biometrics*, 57(1), 158–167. \doi{10.1111/j.0006-341X.2001.00158.x}
#'
#' Joseph, L., Gyorkos, T. W. and Coupal, L. (1995). Bayesian estimation of disease prevalence and the parameters of diagnostic tests in the absence of a gold standard. *American Journal of Epidemiology*, 141(3), 263–272. \doi{10.1093/oxfordjournals.aje.a117428}
#'
#' Kosinski, A. S. and Barnhart, H. X. (2003). Accounting for nonignorable verification bias in assessment of diagnostic tests. *Biometrics*, 59(1), 163–171. \doi{10.1111/1541-0420.00019}
#'
#' Qu, Y., Tan, M. and Kutner, M. H. (1996). Random effects models in latent class analysis for evaluating accuracy of diagnostic tests. *Biometrics*, 52(3), 797–810. \doi{10.2307/2533043}
#'
#' Rubin, D. B. (1976). Inference and missing data. *Biometrika*, 63(3), 581–592. \doi{10.1093/biomet/63.3.581}
#' @examples
#' random_effects()
#' random_effects(positive_loadings = FALSE)
#' random_effects(quad_nodes = 64)
#' @export
random_effects <- S7::new_class(
  "random_effects",
  parent = accuracy_model,
  properties = list(
    prevalence_prior = prior_distribution,
    sensitivity_prior = accuracy_prior,
    specificity_prior = accuracy_prior,
    loadings_prior = prior_distribution,
    positive_loadings = S7::class_logical,
    quad_nodes = S7::class_numeric
  ),
  constructor = function(prevalence_prior = prior_beta(0.5, 2),
                         sensitivity_prior = prior_beta(0.5, 2),
                         specificity_prior = prior_beta(0.5, 2),
                         loadings_prior = prior_normal(0, 1),
                         positive_loadings = TRUE,
                         quad_nodes = 32L,
                         verification = mar(),
                         reference = perfect()) {
    S7::new_object(
      S7::S7_object(),
      verification = verification,
      reference = reference,
      prevalence_prior = prevalence_prior,
      sensitivity_prior = sensitivity_prior,
      specificity_prior = specificity_prior,
      loadings_prior = loadings_prior,
      positive_loadings = positive_loadings,
      quad_nodes = if (is_count(quad_nodes)) as.integer(quad_nodes) else quad_nodes
    )
  },
  validator = function(self) {
    targets <- c(prevalence_prior = "probability", loadings_prior = "real")
    for (name in names(targets)) {
      problem <- tryCatch(check_prior(S7::prop(self, name), targets[[name]], name),
                          error = conditionMessage)
      if (is.character(problem)) return(problem)
    }
    for (name in c("sensitivity_prior", "specificity_prior")) {
      problem <- tryCatch(check_accuracy_prior(S7::prop(self, name), name),
                          error = conditionMessage)
      if (is.character(problem)) return(problem)
    }
    if (length(self@positive_loadings) != 1L || is.na(self@positive_loadings)) {
      return("@positive_loadings must be TRUE or FALSE")
    }
    if (!is_count(self@quad_nodes) || self@quad_nodes < 2) {
      "@quad_nodes must be a single whole number, at least 2"
    }
  }
)

S7::method(print_generic, random_effects) <- function(x, ...) {
  cat("<random_effects> random effects model, Gauss-Hermite quadrature with ",
      x@quad_nodes, " nodes\n",
      "  prevalence_prior:  ", prior_label(x@prevalence_prior), "\n",
      "  sensitivity_prior: ", priors_label(x@sensitivity_prior), "\n",
      "  specificity_prior: ", priors_label(x@specificity_prior), "\n",
      "  loadings_prior:    ", prior_label(x@loadings_prior),
      if (x@positive_loadings) ", all loadings positive" else ", first loading positive",
      "\n",
      "  verification:      ", sub("^baysesp::", "", class(x@verification)[1]),
      "\n",
      "  reference:         ", reference_label(x@reference), "\n", sep = "")
  invisible(x)
}

# TRUE for a single finite whole number that fits in an integer.
is_count <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) &&
    abs(x) <= .Machine$integer.max
}
