  vector[J] s1;                                  // P(R = 1 | D = 1, T = t)
  vector[J] s0;                                  // P(R = 1 | D = 0, T = t)
  // their logarithms, and log(s1 - s0), computed from the logits where s1 and
  // s0 can round to 0 or 1: log(expit(a) - expit(b)) =
  // log(e^a - e^b) - log(1 + e^a) - log(1 + e^b)
  vector[J] log_s1;
  vector[J] log1m_s1;
  vector[J] log_s0;
  vector[J] log1m_s0;
  vector[J] log_width;
  if (reference == 3 || reference == 4) {
    vector[J] logit_s1;
    vector[J] logit_s0;
    if (reference == 3) {
      logit_s1 = mu1[1] + profiles * gamma1;
      logit_s0 = mu0[1] + profiles * gamma0;
    } else {
      // logit Sp_t = m0 + tau0 w_t, w_t standard normal truncated to
      // w_t > l_t = (-logit Se_t - m0) / tau0, by inversion from the upper
      // tail: P(W > w_t) = (1 - u_t) Phi(-l_t), on the log scale, finite for
      // any l_t; logit s0 = logit(1 - Sp_t) = -logit Sp_t
      logit_s1 = m1[1] + tau1[1] * z;
      for (j in 1:J) {
        real l = (-logit_s1[j] - m0[1]) / tau0[1];
        real w = -std_normal_log_qf(log1m(u_sp[j]) + std_normal_lcdf(-l));
        logit_s0[j] = -(m0[1] + tau0[1] * w);
      }
    }
    s1 = inv_logit(logit_s1);
    s0 = inv_logit(logit_s0);
    for (j in 1:J) {
      log_s1[j] = log_inv_logit(logit_s1[j]);
      log1m_s1[j] = log1m_inv_logit(logit_s1[j]);
      log_s0[j] = log_inv_logit(logit_s0[j]);
      log1m_s0[j] = log1m_inv_logit(logit_s0[j]);
      log_width[j] = log_diff_exp(logit_s1[j], logit_s0[j]) - log1p_exp(logit_s1[j])
                     - log1p_exp(logit_s0[j]);
    }
  } else {
    if (reference == 2) {
      s1 = rep_vector(se_ref[1], J);
      s0 = rep_vector(1 - sp_ref[1], J);
    } else {
      s1 = rep_vector(sens_value, J);
      s0 = rep_vector(1 - spec_value, J);
    }
    log_s1 = log(s1);
    log1m_s1 = log1m(s1);
    log_s0 = log(s0);
    log1m_s0 = log1m(s0);
    log_width = log(s1 - s0);
  }
