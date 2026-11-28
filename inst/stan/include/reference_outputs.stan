  // marginal accuracy of the reference (specification, §7.4 and §7.7)
  real reference_sensitivity = dot_product(theta_diseased, s1);
  real reference_specificity = 1 - dot_product(theta_healthy, s0);
  // s_{d,t} by profile, row 1 healthy (d = 0), row 2 diseased; saved in R for
  // levels B and C. The matrices always have their full size: rstan's
  // optimizing() cannot return matrices with 0 rows
  matrix[2, J] reference_positive = append_row(s0', s1');
  vector[2 * n_dep] reference_intercepts = append_row(mu0, mu1);
  matrix[2, K] reference_dependence = rep_matrix(0, 2, K);
  vector[2 * n_prof] reference_location = append_row(m0, m1);
  vector[2 * n_prof] reference_heterogeneity = append_row(tau0, tau1);
  if (n_dep) {
    reference_dependence[1] = gamma0';
    reference_dependence[2] = gamma1';
  }
