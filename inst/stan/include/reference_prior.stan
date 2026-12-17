  // the sums are written as one term so that the target is the same as with
  // the earlier programs, where every parameter had a prior
  if (reference == 2) {
    if (n_se_ref) se_ref[1] ~ beta(sens_params[1], sens_params[2]);
    if (n_sp_ref) sp_ref[1] ~ beta(spec_params[1], spec_params[2]);
  } else if (reference == 3) {
    // beta priors on expit(mu1) and on 1 - expit(mu0) = expit(-mu0), with the
    // logistic Jacobian (family 3 of prior_lpdf)
    target += (n_mu1 ? prior_lpdf(mu1[1] | 3, sens_params) : 0.0)
              + (n_mu0 ? prior_lpdf(-mu0[1] | 3, spec_params) : 0.0);
    if (n_gamma) {
      gamma0 ~ prior_vector(dependence_family, dependence_params);
      gamma1 ~ prior_vector(dependence_family, dependence_params);
    }
  } else if (reference == 4) {
    target += (n_m1 ? prior_lpdf(m1[1] | 3, sens_params) : 0.0)
              + (n_m0 ? prior_lpdf(m0[1] | 3, spec_params) : 0.0);
    if (n_tau) {
      tau1[1] ~ prior(heterogeneity_family, heterogeneity_params);
      tau0[1] ~ prior(heterogeneity_family, heterogeneity_params);
    }
    z ~ std_normal();
    // u_sp uniform on (0, 1): nothing to add
    // beta prior on (r + 1) / 2 = expit(logit_r), with the logistic Jacobian
    if (n_cor) target += prior_lpdf(logit_r[1] | correlation_family, correlation_params);
  }
