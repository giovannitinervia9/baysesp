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
      vector[K] g1 = n_gamma ? gamma1 : rep_vector(dependence_params[1], K);
      vector[K] g0 = n_gamma ? gamma0 : rep_vector(dependence_params[1], K);
      logit_s1 = estimated_or(mu1, logit(sens_value)) + profiles * g1;
      logit_s0 = estimated_or(mu0, logit(1 - spec_value)) + profiles * g0;
    } else {
      // logit Sp_t = mc_t + sc w_t, w_t standard normal truncated to
      // w_t > l_t = (-logit Se_t - mc_t) / sc, by inversion from the upper
      // tail: P(W > w_t) = (1 - u_t) Phi(-l_t), on the log scale, finite for
      // any l_t; logit s0 = logit(1 - Sp_t) = -logit Sp_t
      real m1_t = estimated_or(m1, logit(sens_value));
      real m0_t = estimated_or(m0, logit(spec_value));
      real tau1_t = estimated_or(tau1, heterogeneity_params[1]);
      real tau0_t = estimated_or(tau0, heterogeneity_params[1]);
      logit_s1 = m1_t + tau1_t * z;
      if (n_cor == 0 && correlation_params[1] == 0) {
        // r fixed at 0: mc_t = m0 and sc = tau0, written without them so that
        // the gradient is computed exactly as with the independent prior
        for (j in 1:J) {
          real l = (-logit_s1[j] - m0_t) / tau0_t;
          real w = -std_normal_log_qf(log1m(u_sp[j]) + std_normal_lcdf(-l));
          logit_s0[j] = -(m0_t + tau0_t * w);
        }
      } else {
        real r = n_cor ? 2 * inv_logit(logit_r[1]) - 1 : correlation_params[1];
        real sc = tau0_t * sqrt(1 - square(r));
        for (j in 1:J) {
          real mc = m0_t + r * tau0_t * z[j];
          real l = (-logit_s1[j] - mc) / sc;
          real w = -std_normal_log_qf(log1m(u_sp[j]) + std_normal_lcdf(-l));
          logit_s0[j] = -(mc + sc * w);
        }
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
    // levels 0 to 2: fixed values (placeholders 1 for a perfect reference) or
    // the parameters of level A
    s1 = rep_vector(estimated_or(se_ref, sens_value), J);
    s0 = rep_vector(1 - estimated_or(sp_ref, spec_value), J);
    log_s1 = log(s1);
    log1m_s1 = log1m(s1);
    log_s0 = log(s0);
    log1m_s0 = log1m(s0);
    log_width = log(s1 - s0);
  }
