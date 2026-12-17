  // sizes of the parameters of the reference: 0 when the reference standard
  // does not have them or when they are fixed
  int n_se_ref = reference == 2 && !sens_fixed;  // level A
  int n_sp_ref = reference == 2 && !spec_fixed;
  int n_dep = reference == 3;                     // level B
  int n_mu1 = n_dep && !sens_fixed;
  int n_mu0 = n_dep && !spec_fixed;
  int n_gamma = n_dep && dependence_family != 0;
  int n_prof = reference == 4;                    // level C
  int n_m1 = n_prof && !sens_fixed;
  int n_m0 = n_prof && !spec_fixed;
  int n_tau = n_prof && heterogeneity_family != 0;
  int n_cor = n_prof && correlation_family != 0;
  // (R4) with both values fixed at levels A and B
  if (reference >= 1 && reference <= 3 && sens_fixed && spec_fixed
      && sens_value + spec_value <= 1) {
    reject("Se_R + Sp_R must be greater than 1");
  }
