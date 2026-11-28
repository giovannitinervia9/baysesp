  // Layer of the reference standard (specification, sections 7 and 13.4).
  //
  // s1 = P(R = 1 | D = 1, T = t), s0 = P(R = 1 | D = 0, T = t). Among the
  // verified subjects of profile t the proportion of positive reference results
  // is rho = s0 + (s1 - s0) * phi1, with phi1 = inv_logit(x) the proportion of
  // diseased. Everything is on the log scale, from log s0, log(1 - s1) and
  // log(s1 - s0) of the reference layer, so that rho close to 0 or 1 does not
  // round.

  // [log rho, log(1 - rho)]: sums of logs, finite also when s0 = 0 or s1 = 1
  vector log_rho(real x, real log_s0, real log1m_s1, real log_width) {
    return [log_sum_exp(log_s0, log_width + log_inv_logit(x)),
            log_sum_exp(log1m_s1, log_width + log1m_inv_logit(x))]';
  }

  // Prior of parametrization (a), a prior on rho, when x = logit(phi1) is the
  // sampled parameter (specification, Proposition 13.1). prior_lpdf() is a
  // density of logit(rho) for every family (priors.stan), so the change of
  // variables x -> logit(rho) adds
  //   log(s1 - s0) + log phi1 + log(1 - phi1) - log rho - log(1 - rho).
  real rho_prior_lpdf(real x, real log_s0, real log1m_s1, real log_width, int family,
                      vector params) {
    vector[2] r = log_rho(x, log_s0, log1m_s1, log_width);
    return prior_lpdf(r[1] - r[2] | family, params)
           + log_width + log_inv_logit(x) + log1m_inv_logit(x) - r[1] - r[2];
  }
