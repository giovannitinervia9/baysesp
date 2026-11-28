  // level A: (R4) Se_R + Sp_R > 1 through the bounds; Stan adds the Jacobian
  // of the transformation from the unconstrained scale (specification, §13.4)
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
