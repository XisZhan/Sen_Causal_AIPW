# Help functions
# solve alphas
solve_alpha = function(data, gamma, init = rep(0, 9)) {
  # Indicator and missing covariate
  RL  = data$RL
  alc = data$alc
  income = data$income
  std_income = (income - min(income)) / (max(income) - min(income, na.rm = TRUE))
  
  idx_obs  = which(RL == 1)
  idx_miss = which(RL == 0)
  
  # Build design matrix 
  Z = model.matrix(~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
                   data = data)
  
  p = ncol(Z)
  if (is.null(init)) init = rep(0, p)
  
  # Define g(alpha): length p
  g = function(alpha) {
    # linear predictor for observed only
    eta_obs = as.numeric(Z[idx_obs, , drop = FALSE] %*% alpha) + gamma[1] * std_income[idx_obs] + gamma[2] * alc[idx_obs]
    
    # Set weight
    w = exp(-eta_obs)
    
    # g(alpha) = sum_{obs} Z_i * w_i - sum_{miss} Z_i
    colSums(Z[idx_obs, , drop = FALSE] * w) - colSums(Z[idx_miss, , drop = FALSE])
  }
  
  sol = nleqslv(x = init, fn = g, method = "Newton")
  
  list(
    alpha = setNames(sol$x, colnames(Z)),
    g_at_solution = sol$fvec,
    termcd = sol$termcd,
    message = sol$message,
    iter = sol$iter
  )
}

# with imputation for E(g(L_M) | L_O)
compute_ICE_components = function(data, gamma, ntrees = 100, seed = 123) {
  # fit model for T0
  idx_obs = which(data$RL == 1)
  idx_miss = which(data$RL == 0)
  data$ET_1 = numeric(dim(data)[1])
  data$T0_hat_1 = numeric(dim(data)[1])
  data$ET_0 = numeric(dim(data)[1])
  data$T0_hat_0 = numeric(dim(data)[1])
  
  # a = 1
  a = 1
  model_T1 = glm(mort5y ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain + income + alc + opioid + alc:opioid + income:opioid, data = data[data$RA==1 & data$RL==1,], family = binomial())
  data$T0_hat_1[idx_obs] = predict(model_T1, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, income=data$income, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  std_income = (data$income - min(data$income)) / (max(data$income) - min(data$income, na.rm = TRUE))
  data$num = data$T0_hat_1*exp(-gamma[1]*std_income-gamma[2]*data$alc)
  data$den = exp(-gamma[1]*std_income-gamma[2]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  model_den = ranger(
    den ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  data$pred_num = predict(model_num, data = data)$predictions
  data$pred_den = predict(model_den, data = data)$predictions
  
  # estimate E(g(L_M) | L_O, RL=0) by the tilt function
  data$E_RL_0 = data$pred_num / data$pred_den
  data$ET_1 = data$E_RL_0
  data$T0_hat_1[idx_miss] = data$E_RL_0[idx_miss]
  
  # a = 0
  a = 0
  data$T0_hat_0[idx_obs] = predict(model_T1, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, income=data$income, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*std_income-gamma[2]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  data$pred_num = predict(model_num, data = data)$predictions
  
  # estimate E(g(L_M) | L_O, RL=0) by the tilt function
  data$E_RL_0 = data$pred_num / data$pred_den
  data$ET_0 = data$E_RL_0
  data$T0_hat_0[idx_miss] = data$E_RL_0[idx_miss]
  
  return(list(T_hat_1 = data$T0_hat_1, T_hat_0 = data$T0_hat_0,
              ET_1 = data$ET_1, ET_0 = data$ET_0))
}

# AIPW 
compute_AIPW_estimator = function(data, gamma, n_trees = n_trees) {
  # fit models for Ak and Rk_A
  model_A = glm(opioid ~ Gender + Age + insurance + Pain + income + alc, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + insurance + smoke + Pain + income + alc, data = data[data$RL==1,], family = binomial())

  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")
  # predict P(P_RL=1 | ...) by estimated alpha
  alpha_hat = solve_alpha(data, gamma = gamma)$alpha
  std_income = (data$income - min(data$income)) / (max(data$income) - min(data$income, na.rm = TRUE))
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + alpha_hat[8] * data$insurance + alpha_hat[9] * data$Pain 
                    + gamma[1] * std_income + gamma[2] * data$alc)
  
  # Compute inverse probability weights
  # For always treated
  data$W1 = 1 / (data$P_A*data$P_RA*data$P_RL)
  # For never treated
  data$W0 = 1 / ((1-data$P_A)*data$P_RA*data$P_RL)
  
  # load ICE components
  T_hat = compute_ICE_components(data, gamma, n_trees)
  T_hat_1 = T_hat$T_hat_1
  T_hat_0 = T_hat$T_hat_0
  ET_1 = T_hat$ET_1
  ET_0 = T_hat$ET_0
  
  N = dim(data)[1]
  # a = 1
  term1 = sum(
    data$opioid*data$RA*data$RL*data$W1*(data$mort5y-T_hat_1), na.rm = T
  ) / sum(
    data$opioid*data$RA*data$RL*data$W1, na.rm = T
  )
  term2 = sum(
    data$RL*(1-data$P_RL)/data$P_RL*(T_hat_1-ET_1), na.rm = T
  ) / N / (
    sum(data$RL*(1-data$P_RL)/data$P_RL, na.rm = T) / sum(1-data$RL)
  )
  term3 = sum(T_hat_1, na.rm = T) / N
  counterfactual_mean_1 = term1 + term2 + term3
  
  # a = 0
  term1 = sum(
    (1-data$opioid)*data$RA*data$RL*data$W0*(data$mort5y-T_hat_0), na.rm = T
  ) / sum(
    (1-data$opioid)*data$RA*data$RL*data$W0, na.rm = T
  )
  term2 = sum(
    data$RL*(1-data$P_RL)/data$P_RL*(T_hat_0-ET_0), na.rm = T
  ) / N / (
    sum(data$RL*(1-data$P_RL)/data$P_RL, na.rm = T) / sum(1-data$RL)
  )
  term3 = sum(T_hat_0, na.rm = T) / N
  counterfactual_mean_0 = term1 + term2 + term3
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect))
}

compute_IPW_sensitivity_analysis = function(data, gamma) {
  # get alpha
  alpha_hat = solve_alpha(data, gamma = gamma)$alpha
  
  # fit models for A and RA
  model_A = glm(opioid ~ Gender + Age + insurance + Pain + alc + income, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + insurance + smoke + Pain + alc + income, data = data[data$RL==1,], family = binomial())
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")
  # predict P(P_RL=1 | ...) by estimated alpha
  std_income = (data$income - min(data$income)) / (max(data$income) - min(data$income, na.rm = TRUE))
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + alpha_hat[8] * data$insurance + alpha_hat[9] * data$Pain 
                    + gamma[1] * std_income + gamma[2] * data$alc )
  
  # Compute inverse probability weights
  # For always treated
  data$W1 = 1 / (data$P_A*data$P_RA*data$P_RL)
  # For never treated
  data$W0 = 1 / ((1-data$P_A)*data$P_RA*data$P_RL)
  
  # hajek IPW estimator
  counterfactual_mean_1 = mean(data$opioid*data$RA*data$RL*data$W1*data$mort5y) / mean(data$opioid*data$RA*data$RL*data$W1)
  counterfactual_mean_0 = mean((1-data$opioid)*data$RA*data$RL*data$W0*data$mort5y) / mean((1-data$opioid)*data$RA*data$RL*data$W0)
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect))
}

compute_ICE_estimator = function(data, gamma, ntrees = 100, seed = 123) {
  # fit model for P(RL=1 | L_O)
  model_RL = glm(RL ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain, data = data, family = binomial())
  data$P_RL = predict(model_RL, newdata = data, type = "response")
  # fit model for T0
  idx_obs = which(data$RL == 1)
  idx_miss = which(data$RL == 0)
  data$T0_hat_1 = numeric(dim(data)[1])
  data$T0_hat_0 = numeric(dim(data)[1])
  
  # a = 1
  a = 1
  model_T0 = glm(mort5y ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain + income + alc + opioid + alc:opioid + income:opioid, data = data[data$RA==1 & data$RL==1,], family = binomial())
  data$T0_hat_1[idx_obs] = predict(model_T0, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, income = data$income, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  # estimate E(g(L_M) | L_O, RL=1)
  model_E_RL_1 = lm(T0_hat_1 ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain, data = data[data$RL==1,])
  data$E_RL_1 = predict(model_E_RL_1, newdata = data, type = "response")
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  std_income = (data$income - min(data$income)) / (max(data$income) - min(data$income, na.rm = TRUE))
  data$num = data$T0_hat_1*exp(-gamma[1]*std_income-gamma[2]*data$alc)
  data$den = exp(-gamma[1]*std_income-gamma[2]*data$alc)

  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  model_den = ranger(
    den ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  data$pred_num = predict(model_num, data = data)$predictions
  data$pred_den = predict(model_den, data = data)$predictions
  # estimate E(g(L_M) | L_O, RL=0) by the tilt function
  data$E_RL_0 = data$pred_num / data$pred_den
  
  # estimate E(g(L_M) | L_O) by law of total expectation over RL
  data$E_g = data$E_RL_1 * data$P_RL + data$E_RL_0 * (1-data$P_RL)
  
  counterfactual_mean_1 = mean(data$E_g)
  
  # a = 0
  a = 0
  data$T0_hat_0[idx_obs] = predict(model_T0, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, income=data$income, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  
  # estimate E(g(L_M) | L_O, RL=1)
  model_E_RL_1 = lm(T0_hat_0 ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain, data = data[data$RL==1,])
  data$E_RL_1 = predict(model_E_RL_1, newdata = data, type = "response")
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*std_income-gamma[2]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  data$pred_num = predict(model_num, data = data)$predictions
  
  # estimate E(g(L_M) | L_O, RL=0) by the tilt function
  data$E_RL_0 = data$pred_num / data$pred_den
  
  # estimate E(g(L_M) | L_O) by law of total expectation over RL
  data$E_g = data$E_RL_1 * data$P_RL + data$E_RL_0 * (1-data$P_RL)
  
  counterfactual_mean_0 = mean(data$E_g)
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect))
}

# run simulation
run_simulation = function(n = 3000, nsim = 1000, B = 500, 
                          true_gammas_1, true_gammas_2, analysis_gammas_1, analysis_gammas_2,
                          theta_income = -0.2, theta_alc = 0.4, theta_opioid = 1, 
                          theta_inter_opi_alc = 0, theta_inter_opi_income = 0,
                          ncores = NULL, ntrees = 100, estimator = compute_AIPW_estimator,
                          data = df_real) {
  # Parallel setup
  if (is.null(ncores)) {
    plan(multicore, workers = availableCores() - 1)
  } else {
    plan(multicore, workers = ncores)
  }
  
  handlers(global = TRUE)
  handlers("txtprogressbar")
  
  # Create all jobs
  jobs = expand.grid(
    true_gamma_1 = true_gammas_1,
    true_gamma_2 = true_gammas_2,
    analysis_gamma_1 = analysis_gammas_1,
    analysis_gamma_2 = analysis_gammas_2,
    sim = seq_len(nsim)
  )
  
  # Order by true_gamma_1, true_gamma_2, analysis_gamma_1, analysis_gamma_2, sim
  jobs = jobs[
    order(jobs$true_gamma_1,
          jobs$true_gamma_2,
          jobs$analysis_gamma_1,
          jobs$analysis_gamma_2,
          jobs$sim),
  ]
  row.names(jobs) = NULL
  
  # Parallel simulation
  suppressWarnings({
    with_progress({
      p = progressor(steps = nrow(jobs))
      
      point_est_list = future_lapply(seq_len(nrow(jobs)), function(j) {
        true_gamma = c(jobs$true_gamma_1[j], jobs$true_gamma_2[j])
        analysis_gamma = c(jobs$analysis_gamma_1[j], jobs$analysis_gamma_2[j])
        i = jobs$sim[j]
        
        if (i %% 50 == 0) {
          cat(sprintf(
            "processing: true_gamma=(%s,%s) | analysis_gamma=(%s,%s) | sim=%s\n",
            true_gamma[1], true_gamma[2], analysis_gamma[1], analysis_gamma[2], i
          ))
        }
        
        # Generate one dataset under the true gamma
        df = get_data(n = n, data = data, gamma = true_gamma, 
                      theta_income = theta_income, theta_alc = theta_alc, 
                      theta_inter_opi_alc = theta_inter_opi_alc, 
                      theta_inter_opi_income = theta_inter_opi_income)
        
        # Point estimate: c(E1, E0, ATE)
        point_estimates = suppressWarnings(
          estimator(df, gamma = analysis_gamma, ntrees)
        )
        
        # Run bootstrp if B>1
        if (B>1) {
          bootstrap_results = replicate(B, {
            df_boot = df[sample(seq_len(nrow(df)), replace = TRUE), , drop = FALSE]
            suppressWarnings(
              estimator(df_boot, gamma = analysis_gamma, ntrees)
            )
          })
          
          bootstrap_results = as.matrix(bootstrap_results)
          
          # Bootstrap SE
          boot_se = apply(bootstrap_results, 1, sd, na.rm = TRUE)
          
          # Wald CI
          lcl_wald = point_estimates - 1.96 * boot_se
          ucl_wald = point_estimates + 1.96 * boot_se
          
          # Quantile CI
          lcl_quantile = apply(
            bootstrap_results, 1, quantile,
            probs = 0.025, na.rm = TRUE
          )
          ucl_quantile = apply(
            bootstrap_results, 1, quantile,
            probs = 0.975, na.rm = TRUE
          )
          
          # Progress update
          p()
          
          # Return one row
          data.frame(
            true_gamma_1 = true_gamma[1],
            true_gamma_2 = true_gamma[2],
            analysis_gamma_1 = analysis_gamma[1],
            analysis_gamma_2 = analysis_gamma[2],
            sim = i,
            
            E1_hat = point_estimates[1],
            E0_hat = point_estimates[2],
            ATE_hat = point_estimates[3],
            
            se_E1 = boot_se[1],
            se_E0 = boot_se[2],
            se_ATE = boot_se[3],
            
            lcl_wald_E1 = lcl_wald[1],
            ucl_wald_E1 = ucl_wald[1],
            lcl_wald_E0 = lcl_wald[2],
            ucl_wald_E0 = ucl_wald[2],
            lcl_wald_ATE = lcl_wald[3],
            ucl_wald_ATE = ucl_wald[3],
            
            lcl_q_E1 = lcl_quantile[1],
            ucl_q_E1 = ucl_quantile[1],
            lcl_q_E0 = lcl_quantile[2],
            ucl_q_E0 = ucl_quantile[2],
            lcl_q_ATE = lcl_quantile[3],
            ucl_q_ATE = ucl_quantile[3]
          )
        } else {
          # Return one row
          data.frame(
            true_gamma_1 = true_gamma[1],
            true_gamma_2 = true_gamma[2],
            analysis_gamma_1 = analysis_gamma[1],
            analysis_gamma_2 = analysis_gamma[2],
            sim = i,
            E1_hat = point_estimates[1],
            E0_hat = point_estimates[2],
            ATE_hat = point_estimates[3]
          )
        }
        
      }, future.seed = TRUE)
    })
  })
  
  # Combine results
  point_est = do.call(rbind, point_est_list)
  row.names(point_est) = NULL
  
  # sort 
  point_est = point_est[
    order(point_est$true_gamma_1,
          point_est$true_gamma_2,
          point_est$analysis_gamma_1,
          point_est$analysis_gamma_2,
          point_est$sim),
  ]
  row.names(point_est) = NULL
  
  return(point_est)
}

# Generate hypothetical data
get_true_value = function(theta_income, theta_alc, theta_opioid, theta_inter_opi_alc, theta_inter_opi_income, seed = 1000) { 
  set.seed(seed)
  df1 = get_counterfactual_data(a = 1, theta_income = theta_income, theta_alc = theta_alc,
                                theta_inter_opi_alc = theta_inter_opi_alc, 
                                theta_inter_opi_income = theta_inter_opi_income)
  df0 = get_counterfactual_data(a = 0, theta_income = theta_income, theta_alc = theta_alc,
                                theta_inter_opi_alc = theta_inter_opi_alc, 
                                theta_inter_opi_income = theta_inter_opi_income)
  true_mean_1 = mean(df1$mort5y)
  true_mean_0 = mean(df0$mort5y)
  true_ate = true_mean_1 - true_mean_0
  true_value = c(true_mean_1, true_mean_0, true_ate)
  return(true_value)
}

# output table
get_output = function(true_value, res) {
  output = res %>%
  group_by(true_gamma_1, true_gamma_2, analysis_gamma_1, analysis_gamma_2) %>%
  summarise(est_1 = mean(E1_hat), est_0 = mean(E0_hat), est_ate = mean(ATE_hat),
            se_1 = sd(E1_hat), se_0 = sd(E0_hat), se_ate = sd(ATE_hat),
            cr_1 = mean(true_value[1] > lcl_q_E1 & true_value[1] < ucl_q_E1) * 100, 
            cr_0 = mean(true_value[2] > lcl_q_E0 & true_value[2] < ucl_q_E0) * 100,
            cr_ate = mean(true_value[3] > lcl_q_ATE & true_value[3] < ucl_q_ATE) * 100)

  output$bias_1 = output$est_1 - true_value[1]
  output$bias_0 = output$est_0 - true_value[2]
  output$bias_ate = output$est_ate - true_value[3]
  return(output)
}

get_output_by_estimator_estimand = function(true_value, res_ipw, res_ice, res_aipw, by_estimator = T) {
  # Input: true value of E1,E0 and ATE; raw simulation results
  # Output: simulation results by estimator, or by estimand
  output_ipw = get_output(true_value = true_value, res = res_ipw)
  output_ice = get_output(true_value = true_value, res = res_ice)
  output_aipw = get_output(true_value = true_value, res = res_aipw)
  temp_ipw = output_ipw %>%
    summarise(true_gamma_1, true_gamma_2, analysis_gamma_1, analysis_gamma_2, bias_1*100, bias_0*100, bias_ate*100, se_1, se_0, se_ate, cr_1, cr_0, cr_ate)
  temp_ice = output_ice %>%
    summarise(true_gamma_1, true_gamma_2, analysis_gamma_1, analysis_gamma_2, bias_1*100, bias_0*100, bias_ate*100, se_1, se_0, se_ate, cr_1, cr_0, cr_ate)
  temp_aipw = output_aipw %>%
    summarise(true_gamma_1, true_gamma_2, analysis_gamma_1, analysis_gamma_2, bias_1*100, bias_0*100, bias_ate*100, se_1, se_0, se_ate, cr_1, cr_0, cr_ate)
  output = temp_ipw %>%
      left_join(temp_ice, by = c('true_gamma_1', 'true_gamma_2', 'analysis_gamma_1', 'analysis_gamma_2')) 
      %>%
      left_join(temp_aipw, by = c('true_gamma_1', 'true_gamma_2', 'analysis_gamma_1', 'analysis_gamma_2'))
  if (by_estimator == T) {
    return(list(temp_ipw, temp_ice, temp_aipw))
  } else {
    temp_E1 = output[, c(1,2,3,4,5,8,11,14,17,20,23,26,29)]
    temp_E0 = output[, c(1,2,3,4,6,9,12,15,18,21,24,27,30)]
    temp_ATE = output[, c(1,2,3,4,7,10,13,16,19,22,25,28,31)]
    return(list(temp_E1, temp_E0, temp_ATE))
  }
}