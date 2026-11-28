  vector[J] s1;                                  // P(R = 1 | D = 1, T = t)
  vector[J] s0;                                  // P(R = 1 | D = 0, T = t)
  if (reference == 2) {
    s1 = rep_vector(se_ref[1], J);
    s0 = rep_vector(1 - sp_ref[1], J);
  } else if (reference == 3) {
    s1 = inv_logit(mu1[1] + profiles * gamma1);
    s0 = inv_logit(mu0[1] + profiles * gamma0);
  } else if (reference == 4) {
    vector[J] logit_se = m1[1] + tau1[1] * z;
    vector[J] lower_cdf = Phi((-logit_se - m0[1]) / tau0[1]);
    s1 = inv_logit(logit_se);
    s0 = 1 - inv_logit(m0[1] + tau0[1] * inv_Phi(lower_cdf + u_sp .* (1 - lower_cdf)));
  } else {
    s1 = rep_vector(sens_value, J);
    s0 = rep_vector(1 - spec_value, J);
  }
