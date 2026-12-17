  // level A: (R4) Se_R + Sp_R > 1 through the bounds, on the parameter that is
  // estimated when the other is fixed; Stan adds the Jacobian of the
  // transformation from the unconstrained scale (specification, §13.4)
  vector<lower=(n_sp_ref ? 0.0 : 1 - spec_value), upper=1>[n_se_ref] se_ref;
  vector<lower=(n_se_ref ? 1 - se_ref[1] : 1 - sens_value), upper=1>[n_sp_ref] sp_ref;
  // level B: logit s_{d,t} = mu_d + sum_k gamma_{d,k} t_k, with the sufficient
  // conditions mu1 > mu0 and gamma1 >= gamma0 for s1 > s0 in every profile (D3)
  vector<upper=(n_mu1 ? positive_infinity() : logit(sens_value))>[n_mu0] mu0;
  vector<lower=(n_mu0 ? mu0[1] : logit(1 - spec_value))>[n_mu1] mu1;
  vector[n_gamma * K] gamma0;
  vector<lower=gamma0>[n_gamma * K] gamma1;
  // level C: (logit Se_{R,t}, logit Sp_{R,t}) bivariate normal with means m1,
  // m0, standard deviations tau1, tau0 and correlation r, truncated to
  // Sp_{R,t} > 1 - Se_{R,t} (D4). Non-centred: logit Se_{R,t} = m1 + tau1 z_t
  // and, given it, logit Sp_{R,t} = mc_t + sc w_t with mc_t = m0 + r tau0 z_t,
  // sc = tau0 sqrt(1 - r^2), w_t standard normal truncated to
  // w_t > l_t = (-logit Se_{R,t} - mc_t) / sc, written by inversion as
  // w_t = Phi^-1(Phi(l_t) + u_t (1 - Phi(l_t))), u_t uniform on (0, 1). This is
  // the truncated normal exactly, with no truncation constant and no bound
  // that depends on parameters (both gave divergent transitions)
  vector[n_m1] m1;
  vector[n_m0] m0;
  vector<lower=0>[n_tau] tau1;
  vector<lower=0>[n_tau] tau0;
  vector[n_prof * J] z;
  vector<lower=0, upper=1>[n_prof * J] u_sp;
  vector[n_cor] logit_r;                         // logit((r + 1) / 2)
