  if (reference == 2) {
    se_ref[1] ~ beta(sens_params[1], sens_params[2]);
    sp_ref[1] ~ beta(spec_params[1], spec_params[2]);
  } else if (reference == 3) {
    // beta priors on expit(mu1) and on 1 - expit(mu0) = expit(-mu0), with the
    // logistic Jacobian (family 3 of prior_lpdf)
    target += prior_lpdf(mu1[1] | 3, sens_params) + prior_lpdf(-mu0[1] | 3, spec_params);
    gamma0 ~ prior_vector(dependence_family, dependence_params);
    gamma1 ~ prior_vector(dependence_family, dependence_params);
  } else if (reference == 4) {
    target += prior_lpdf(m1[1] | 3, sens_params) + prior_lpdf(m0[1] | 3, spec_params);
    tau1[1] ~ prior(heterogeneity_family, heterogeneity_params);
    tau0[1] ~ prior(heterogeneity_family, heterogeneity_params);
    z ~ std_normal();
    // u_sp uniform on (0, 1): nothing to add
  }
