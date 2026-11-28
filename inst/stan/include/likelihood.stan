  // Log-likelihood of the aggregated table for the structured models
  // (specification, section 3.4), from the prevalence on the logit scale and
  // the log distributions of the profiles in the healthy and in the diseased.
  // Verification: ignorable under MAR (mnar = 0); under MNAR
  // logit(lambda_{t,d}) = alpha_t + beta d, with beta fixed (n_beta = 0), one
  // beta (n_beta = 1) or one per verified profile. Never-verified profiles
  // (verified_pos = 0) have lambda = 0.

  real cells_lp(real logit_prevalence, vector log_theta0, vector log_theta1,
                array[] int n1, array[] int n0, array[] int u,
                array[] int verified_pos, int mnar, int n_beta, real beta_value,
                vector alpha, vector beta) {
    real log_p1 = log_inv_logit(logit_prevalence);
    real log_p0 = log1m_inv_logit(logit_prevalence);
    real lp = 0;
    for (j in 1:num_elements(n1)) {
      real lp1 = log_p1 + log_theta1[j];         // log P(D = 1, T = t)
      real lp0 = log_p0 + log_theta0[j];         // log P(D = 0, T = t)
      int a = verified_pos[j];
      if (a == 0) {
        lp += u[j] * log_sum_exp(lp1, lp0);
      } else if (mnar == 0) {
        lp += n1[j] * lp1 + n0[j] * lp0 + u[j] * log_sum_exp(lp1, lp0);
      } else {
        real b = n_beta == 0 ? beta_value : beta[n_beta == 1 ? 1 : a];
        real v1 = alpha[a] + b;                  // logit lambda_{t,1}
        real v0 = alpha[a];                      // logit lambda_{t,0}
        lp += n1[j] * (lp1 + log_inv_logit(v1)) + n0[j] * (lp0 + log_inv_logit(v0));
        lp += u[j] * log_sum_exp(lp1 + log1m_inv_logit(v1), lp0 + log1m_inv_logit(v0));
      }
    }
    return lp;
  }

  // As cells_lp(), with an imperfect reference standard (specification, §7.7):
  // s1 = P(R = 1 | D = 1, T = t) and s0 = P(R = 1 | D = 0, T = t). The verified
  // cells are n1 (R = 1) and n0 (R = 0), with
  //   P(T = t, R = r, V = 1) = sum_d pi_d theta_{d,t} s_{d,t}^r (1 - s_{d,t})^(1 - r) lambda_{t,d};
  // verification depends on the disease D, not on R. The unverified cells are
  // unchanged.
  real cells_ref_lp(real logit_prevalence, vector log_theta0, vector log_theta1,
                    array[] int n1, array[] int n0, array[] int u,
                    array[] int verified_pos, int mnar, int n_beta, real beta_value,
                    vector alpha, vector beta, vector log_s0, vector log1m_s0,
                    vector log_s1, vector log1m_s1) {
    real log_p1 = log_inv_logit(logit_prevalence);
    real log_p0 = log1m_inv_logit(logit_prevalence);
    real lp = 0;
    for (j in 1:num_elements(n1)) {
      real lp1 = log_p1 + log_theta1[j];         // log P(D = 1, T = t)
      real lp0 = log_p0 + log_theta0[j];         // log P(D = 0, T = t)
      int a = verified_pos[j];
      if (a == 0) {
        if (u[j] > 0) lp += u[j] * log_sum_exp(lp1, lp0);
      } else {
        real l1 = 0;                             // log lambda_{t,1}
        real l0 = 0;                             // log lambda_{t,0}
        real m1 = 0;                             // log(1 - lambda_{t,1})
        real m0 = 0;                             // log(1 - lambda_{t,0})
        if (mnar) {
          real b = n_beta == 0 ? beta_value : beta[n_beta == 1 ? 1 : a];
          l1 = log_inv_logit(alpha[a] + b);
          l0 = log_inv_logit(alpha[a]);
          m1 = log1m_inv_logit(alpha[a] + b);
          m0 = log1m_inv_logit(alpha[a]);
        }
        // empty cells are skipped: 0 * log(0) would be NaN
        if (n1[j] > 0) lp += n1[j] * log_sum_exp(lp1 + l1 + log_s1[j], lp0 + l0 + log_s0[j]);
        if (n0[j] > 0) lp += n0[j] * log_sum_exp(lp1 + l1 + log1m_s1[j], lp0 + l0 + log1m_s0[j]);
        if (u[j] > 0) lp += u[j] * log_sum_exp(lp1 + m1, lp0 + m0);
      }
    }
    return lp;
  }

  // Position of each profile among those with verified subjects, 0 if never verified.
  array[] int verified_positions(array[] int n1, array[] int n0) {
    int J = num_elements(n1);
    array[J] int pos;
    int a = 0;
    for (j in 1:J) {
      if (n1[j] + n0[j] > 0) {
        a += 1;
        pos[j] = a;
      } else {
        pos[j] = 0;
      }
    }
    return pos;
  }
