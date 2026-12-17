  // Reference standard (specification, sections 7.6 and 13.4), shared by the
  // three programs, which declare K and profiles themselves: 0 = perfect,
  // 1 = fixed sensitivity and specificity, 2 = the same accuracy in every
  // profile (level A), 3 = dependence on each test (level B), 4 = one pair per
  // profile with a hierarchical prior (level C)
  int<lower=0, upper=4> reference;
  // the sensitivity and the specificity: Se_R and Sp_R (levels A and
  // reference == 1), expit(mu1) and 1 - expit(mu0) (level B), expit(m1) and
  // expit(m0) (level C). Each is fixed at sens_value or spec_value, or has a
  // beta prior with parameters sens_params or spec_params
  int<lower=0, upper=1> sens_fixed;
  int<lower=0, upper=1> spec_fixed;
  real<lower=0, upper=1> sens_value;
  real<lower=0, upper=1> spec_value;
  vector[3] sens_params;
  vector[3] spec_params;
  // priors on gamma (level B), on tau, truncated at 0 (level C), and on
  // logit((r + 1) / 2) (level C); family 0 = fixed at params[1]
  int dependence_family;
  vector[3] dependence_params;
  int heterogeneity_family;
  vector[3] heterogeneity_params;
  int correlation_family;
  vector[3] correlation_params;
