res_aipw = read.csv("interactions.csv")

true_value = c(0.2866881, 0.2784705, 0.0082176, 0.0095777)

interaction_aipw = res_aipw %>%
  group_by(analysis_gamma_1, analysis_gamma_2, eta_age_alc, eta_age_inc, eta_alc_inc) %>%
    summarise(E1 = mean(E1_hat), E0 = mean(E0_hat), ATE = mean(ATE_hat), TE = mean(TE_hat), 
              bias_1 = E1-true_value[1], bias_0 = E0-true_value[2], 
              bias_ATE = ATE-true_value[3], bias_TE = TE-true_value[4],
              se_E1 = sd(E1_hat), se_E0 = sd(E0_hat), se_ATE = sd(ATE_hat), se_TE = sd(TE_hat), 
              cr_E1 = mean(lcl_q_E1<=true_value[1] & true_value[1]<=ucl_q_E1),
              cr_E0 = mean(lcl_q_E0<=true_value[2] & true_value[2]<=ucl_q_E0),
              cr_ATE = mean(lcl_q_ATE<=true_value[3] & true_value[3]<=ucl_q_ATE),
              cr_TE = mean(lcl_q_TE<=true_value[4] & true_value[4]<=ucl_q_TE))

write.csv(interaction_aipw, "interaction_aipw.csv", row.names = F)

res_aipw_spline = read.csv("spline.csv")
spline_aipw = res_aipw_spline %>%
  group_by(analysis_gamma_1, analysis_gamma_2, eta_inc) %>%
    summarise(E1 = mean(E1_hat), E0 = mean(E0_hat), ATE = mean(ATE_hat), TE = mean(TE_hat), 
              bias_1 = E1-true_value[1], bias_0 = E0-true_value[2], 
              bias_ATE = ATE-true_value[3], bias_TE = TE-true_value[4],
              se_E1 = sd(E1_hat), se_E0 = sd(E0_hat), se_ATE = sd(ATE_hat), se_TE = sd(TE_hat), 
              cr_E1 = mean(lcl_q_E1<=true_value[1] & true_value[1]<=ucl_q_E1),
              cr_E0 = mean(lcl_q_E0<=true_value[2] & true_value[2]<=ucl_q_E0),
              cr_ATE = mean(lcl_q_ATE<=true_value[3] & true_value[3]<=ucl_q_ATE),
              cr_TE = mean(lcl_q_TE<=true_value[4] & true_value[4]<=ucl_q_TE))

write.csv(spline_aipw, "spline_aipw.csv", row.names = F)