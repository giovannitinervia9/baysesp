  // marginal accuracy of the reference (specification, §7.4 and §7.7)
  real reference_sensitivity = dot_product(theta_diseased, s1);
  real reference_specificity = 1 - dot_product(theta_healthy, s0);
  // s_{d,t} by profile, row 1 healthy (d = 0), row 2 diseased; saved in R for
  // levels B and C. The matrices always have their full size: rstan's
  // optimizing() cannot return matrices with 0 rows
  matrix[2, J] reference_positive = append_row(s0', s1');
  // fixed values in place of the parameters that are not estimated
  vector[2 * n_dep] reference_intercepts;
  matrix[2, K] reference_dependence = rep_matrix(0, 2, K);
  vector[2 * n_prof] reference_location;
  vector[2 * n_prof] reference_heterogeneity;
  vector[n_prof] reference_correlation;
  if (n_dep) {
    reference_intercepts = [estimated_or(mu0, logit(1 - spec_value)),
                            estimated_or(mu1, logit(sens_value))]';
    reference_dependence[1] = n_gamma ? gamma0' : rep_row_vector(dependence_params[1], K);
    reference_dependence[2] = n_gamma ? gamma1' : rep_row_vector(dependence_params[1], K);
  }
  if (n_prof) {
    reference_location = [estimated_or(m0, logit(spec_value)),
                          estimated_or(m1, logit(sens_value))]';
    reference_heterogeneity = [estimated_or(tau0, heterogeneity_params[1]),
                               estimated_or(tau1, heterogeneity_params[1])]';
    reference_correlation[1] = n_cor ? 2 * inv_logit(logit_r[1]) - 1 : correlation_params[1];
  }
