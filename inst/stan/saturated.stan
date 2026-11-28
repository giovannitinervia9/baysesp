// baysesp, road 1: saturated model in the transparent parametrization
// (specification, sections 7.2 and 11.4).
//
// Identified parameters, informed by the data:
//   omega  profile frequencies, P(T = t);
//   v      verified fraction of each verified profile, P(V = 1 | T = t);
//   phi1   proportion of diseased among the verified, P(D = 1 | T = t, V = 1);
//          with an imperfect reference the identified quantity is the proportion
//          of positive reference results rho = s0 + (s1 - s0) * phi1, with
//          s1 = P(R = 1 | D = 1) and s0 = P(R = 1 | D = 0) (specification, §9).
// Sensitivity parameters, absent from the likelihood (posterior = prior):
//   q      proportion of diseased in the never-verified profiles;
//   beta   log odds ratio of verification, diseased vs healthy (MNAR only).
// Scalar parameters are declared on the unconstrained (logit) scale and their
// priors are added by prior_lpdf(), see include/priors.stan.

functions {
#include include/priors.stan
#include include/reference.stan
}

data {
  int<lower=0, upper=1> prior_only;             // 1 = sample from the prior only
  int<lower=1> J;                                // number of profiles, 2^K
  array[J] int<lower=0> n1;                      // verified diseased
  array[J] int<lower=0> n0;                      // verified healthy
  array[J] int<lower=0> u;                       // unverified

  vector<lower=0>[J] frequency_concentration;    // Dirichlet prior on omega
  int verified_family;                           // prior on v
  vector[3] verified_params;
  int prevalence_family;                         // prior on phi1
  vector[3] prevalence_params;
  int<lower=0> J0;                               // number of never-verified profiles
  array[J0] int q_family;                        // prior on q, one per never-verified profile
  array[J0] vector[3] q_params;

  int<lower=0> n_beta;                           // 0 = MAR; MNAR: 1 beta, or one per verified profile
  int beta_family;                               // prior on beta (used only if n_beta > 0)
  vector[3] beta_params;

  // reference standard (specification, sections 7.6 and 13.4): 0 = perfect,
  // 1 = fixed sensitivity and specificity, 2 = priors on them, the same in every
  // profile (level A), 3 = dependence on each test (level B), 4 = one pair per
  // profile with a hierarchical prior (level C)
  int<lower=0, upper=4> reference;
  real<lower=0, upper=1> sens_value;             // fixed Se_R (reference == 1)
  real<lower=0, upper=1> spec_value;             // fixed Sp_R (reference == 1)
  // beta priors: on Se_R and Sp_R (level A); on expit(mu1) and 1 - expit(mu0)
  // (level B); on expit(m1) and expit(m0) (level C)
  vector[3] sens_params;
  vector[3] spec_params;
  int<lower=1> K;                                // number of tests
  matrix[J, K] profiles;                         // 0/1 profiles, binary order
  int dependence_family;                         // prior on gamma (level B)
  vector[3] dependence_params;
  int heterogeneity_family;                      // prior on tau, truncated at 0 (level C)
  vector[3] heterogeneity_params;

  int<lower=0, upper=1> complete;                // 1 = every subject verified: v = 1, no logit_v
}

transformed data {
  int J1 = J - J0;
  int n_ref = reference == 2 ? 1 : 0;           // Se_R and Sp_R are parameters
  int n_dep = reference == 3 ? 1 : 0;           // level B
  int n_prof = reference == 4 ? 1 : 0;          // level C
  array[J1] int verified_idx;                    // profiles with at least one verified subject
  array[J0] int never_idx;                       // never-verified profiles
  array[J] int N_profile;
  {
    int a = 0;
    int b = 0;
    for (j in 1:J) {
      N_profile[j] = n1[j] + n0[j] + u[j];
      if (n1[j] + n0[j] > 0) {
        a += 1;
        verified_idx[a] = j;
      } else {
        b += 1;
        never_idx[b] = j;
      }
    }
    if (b != J0) reject("J0 does not match the number of never-verified profiles");
  }
  if (n_beta > 1 && n_beta != J1) reject("n_beta must be 0, 1 or the number of verified profiles");
  if (complete && (sum(u) > 0 || n_beta > 0)) reject("complete = 1 needs u = 0 and MAR");
  if (reference == 1 && sens_value + spec_value <= 1) reject("Se_R + Sp_R must be greater than 1");
}

parameters {
  simplex[J] omega;
  vector[complete ? 0 : J1] logit_v;
  vector[J1] logit_phi1;
  vector[J0] logit_q;
  vector[n_beta] beta;
  // (R4) Se_R + Sp_R > 1 through the bounds; Stan adds the Jacobian of the
  // transformation from the unconstrained scale (specification, §13.4)
  vector<lower=0, upper=1>[n_ref] se_ref;
  vector<lower=1 - se_ref, upper=1>[n_ref] sp_ref;
  // level B: logit s_{d,t} = mu_d + sum_k gamma_{d,k} t_k, with the sufficient
  // conditions mu1 > mu0 and gamma1 >= gamma0 for s1 > s0 in every profile (D3)
  vector[n_dep] mu0;
  vector<lower=mu0>[n_dep] mu1;
  vector[n_dep * K] gamma0;
  vector<lower=gamma0>[n_dep * K] gamma1;
  // level C: logit Se_{R,t} = m1 + tau1 z_t, logit Sp_{R,t} ~ N(m0, tau0^2)
  // truncated to Sp_{R,t} > 1 - Se_{R,t} (D4). Both non-centred:
  // logit Sp_{R,t} = m0 + tau0 w_t, with w_t standard normal truncated to
  // w_t > l_t = (-logit Se_{R,t} - m0) / tau0, written by inversion as
  // w_t = Phi^-1(Phi(l_t) + u_t (1 - Phi(l_t))), u_t uniform on (0, 1). This is
  // the truncated normal exactly, with no truncation constant and no bound
  // that depends on parameters (both gave divergent transitions)
  vector[n_prof] m1;
  vector[n_prof] m0;
  vector<lower=0>[n_prof] tau1;
  vector<lower=0>[n_prof] tau0;
  vector[n_prof * J] z;
  vector<lower=0, upper=1>[n_prof * J] u_sp;
}

transformed parameters {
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
}

model {
  omega ~ dirichlet(frequency_concentration);
  for (a in 1:J1) {
    if (!complete) logit_v[a] ~ prior(verified_family, verified_params);
    if (reference == 0) {
      logit_phi1[a] ~ prior(prevalence_family, prevalence_params);
    } else {
      // the prior is on rho (parametrization (a)): change of variables to phi1
      logit_phi1[a] ~ rho_prior(s0[verified_idx[a]], s1[verified_idx[a]],
                                prevalence_family, prevalence_params);
    }
  }
  for (b in 1:J0) logit_q[b] ~ prior(q_family[b], q_params[b]);
  for (i in 1:n_beta) beta[i] ~ prior(beta_family, beta_params);
  // priors on the reference; with the prior on rho, rho_prior() adds the term
  // sum_t log(s1_t - s0_t) of parametrization (a) (specification, Proposition 13.1)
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

  // likelihood: multinomial over profiles and independent binomials
  if (!prior_only) {
    N_profile ~ multinomial(omega);
    for (a in 1:J1) {
      int j = verified_idx[a];
      if (!complete) n1[j] + n0[j] ~ binomial_logit(N_profile[j], logit_v[a]);
      if (reference == 0) {
        n1[j] ~ binomial_logit(n1[j] + n0[j], logit_phi1[a]);
      } else {
        n1[j] ~ binomial(n1[j] + n0[j], s0[j] + (s1[j] - s0[j]) * inv_logit(logit_phi1[a]));
      }
    }
  }
}

generated quantities {
  // identified parameters by profile, 0 for the never-verified profiles: used
  // in R for the sensitivity analyses, which need no new fit
  vector[J] v = rep_vector(0, J);
  vector[J] phi1 = rep_vector(0, J);
  vector[J] rho = rep_vector(0, J);              // P(R = 1 | T = t, V = 1)
  // marginal accuracy of the reference (specification, §7.4 and §7.7)
  real reference_sensitivity;
  real reference_specificity;
  // levels B and C: s_{d,t} by profile, row 1 healthy (d = 0), row 2 diseased
  matrix[n_dep + n_prof > 0 ? 2 : 0, J] reference_positive;
  vector[2 * n_dep] reference_intercepts = append_row(mu0, mu1);
  matrix[2 * n_dep, K] reference_dependence;
  vector[2 * n_prof] reference_location = append_row(m0, m1);
  vector[2 * n_prof] reference_heterogeneity = append_row(tau0, tau1);
  vector[J0] q = inv_logit(logit_q);
  real prevalence;
  vector[J] theta_healthy;
  vector[J] theta_diseased;
  {
    vector[J] psi;                               // P(D = 1 | T = t)
    for (a in 1:J1) {
      int j = verified_idx[a];
      // proportion of diseased among the unverified (specification, Proposition 7.2)
      real logit_phi0 = logit_phi1[a];
      if (n_beta > 0) logit_phi0 -= beta[n_beta == 1 ? 1 : a];
      v[j] = complete ? 1.0 : inv_logit(logit_v[a]);
      phi1[j] = inv_logit(logit_phi1[a]);
      rho[j] = reference == 0 ? phi1[j] : s0[j] + (s1[j] - s0[j]) * phi1[j];
      psi[j] = v[j] * phi1[j] + (1 - v[j]) * inv_logit(logit_phi0);
    }
    for (b in 1:J0) psi[never_idx[b]] = q[b];
    prevalence = dot_product(omega, psi);
    theta_diseased = omega .* psi / prevalence;
    theta_healthy = omega .* (1 - psi) / (1 - prevalence);
  }
  reference_sensitivity = dot_product(theta_diseased, s1);
  reference_specificity = 1 - dot_product(theta_healthy, s0);
  if (n_dep + n_prof > 0) {
    reference_positive[1] = s0';
    reference_positive[2] = s1';
  }
  if (n_dep) {
    reference_dependence[1] = gamma0';
    reference_dependence[2] = gamma1';
  }
}
