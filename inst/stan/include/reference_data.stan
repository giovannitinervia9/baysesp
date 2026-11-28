  // Reference standard (specification, sections 7.6 and 13.4), shared by the
  // three programs, which declare K and profiles themselves: 0 = perfect,
  // 1 = fixed sensitivity and specificity, 2 = priors on them, the same in
  // every profile (level A), 3 = dependence on each test (level B), 4 = one
  // pair per profile with a hierarchical prior (level C)
  int<lower=0, upper=4> reference;
  real<lower=0, upper=1> sens_value;             // fixed Se_R (reference == 1)
  real<lower=0, upper=1> spec_value;             // fixed Sp_R (reference == 1)
  // beta priors: on Se_R and Sp_R (level A); on expit(mu1) and 1 - expit(mu0)
  // (level B); on expit(m1) and expit(m0) (level C)
  vector[3] sens_params;
  vector[3] spec_params;
  int dependence_family;                         // prior on gamma (level B)
  vector[3] dependence_params;
  int heterogeneity_family;                      // prior on tau, truncated at 0 (level C)
  vector[3] heterogeneity_params;
