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


  // A parameter of the reference that is either estimated, x of size 1, or
  // fixed at `value`, x of size 0
  real estimated_or(vector x, real value) {
    if (num_elements(x) > 0) return x[1];
    return value;
  }
