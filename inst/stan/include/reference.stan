  // Layer of the reference standard (specification, sections 7 and 13.4).
  //
  // s1 = P(R = 1 | D = 1, T = t), s0 = P(R = 1 | D = 0, T = t). Among the
  // verified subjects of profile t the proportion of positive reference results
  // is rho = s0 + (s1 - s0) * phi1, with phi1 the proportion of diseased.

  // Prior of parametrization (a), a prior on rho, when x = logit(phi1) is the
  // sampled parameter (specification, Proposition 13.1). prior_lpdf() is a
  // density of logit(rho) for every family (priors.stan), so the change of
  // variables x -> logit(rho) adds
  //   log(s1 - s0) + log phi1 + log(1 - phi1) - log rho - log(1 - rho).
  // log rho and log(1 - rho) are computed as sums of logs, finite also when
  // s0 = 0 or s1 = 1.
  real rho_prior_lpdf(real x, real s0, real s1, int family, vector params) {
    real log_width = log(s1 - s0);
    real log_phi = log_inv_logit(x);
    real log1m_phi = log1m_inv_logit(x);
    real log_rho = log_sum_exp(log(s0), log_width + log_phi);
    real log1m_rho = log_sum_exp(log1m(s1), log_width + log1m_phi);
    return prior_lpdf(log_rho - log1m_rho | family, params)
           + log_width + log_phi + log1m_phi - log_rho - log1m_rho;
  }
