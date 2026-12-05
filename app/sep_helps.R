# Help functions
expit = function(x) 1 / (1 + exp(-x))
# solve alphas
solve_alpha = function(data, gamma, init = rep(0, 4)) {
  # Indicator and missing covariate
  RL  = data$RL
  alc = data$alc
  income = data$Family.poverty.income.ratio
  std_income = (income - min(income, na.rm = TRUE)) / (max(income, na.rm = TRUE) - min(income, na.rm = TRUE))
  Education = data$Education
  Marital.Status = data$Marital.Status
  smoke = data$smoke
  insurance = data$insurance
  Pain = data$Pain
  
  idx_obs  = which(RL == 1)
  idx_miss = which(RL == 0)
  
  # Build design matrix 
  Z = model.matrix(~ Gender + Age + Race, data = data)
  
  p = ncol(Z)
  if (is.null(init)) init = rep(0, p)
  
  # Define g(alpha): length p
  g = function(alpha) {
    # linear predictor for observed only
    eta_obs = as.numeric(Z[idx_obs, , drop = FALSE] %*% alpha) + gamma[1] * std_income[idx_obs] + gamma[2] * alc[idx_obs] + gamma[3] * Education[idx_obs] + gamma[4] * Marital.Status[idx_obs] + gamma[5] * smoke[idx_obs] + gamma[6] * insurance[idx_obs] + gamma[7] * Pain[idx_obs]
    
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
  data$income = data$Family.poverty.income.ratio
  # fit model for T0
  idx_obs = which(data$RL == 1)
  idx_miss = which(data$RL == 0)
  data$ET_1 = numeric(dim(data)[1])
  data$T0_hat_1 = numeric(dim(data)[1])
  data$ET_0 = numeric(dim(data)[1])
  data$T0_hat_0 = numeric(dim(data)[1])
  
  # a = 1
  a = 1
  model_T1 = ranger(
    mort5y ~ Gender + Age + Race + Education + Marital.Status + smoke + insurance + Pain + income + alc + opioid,
    data = data[data$RA==1 & data$RL==1, ],
    num.trees = ntrees, seed = seed
  )
  data$T0_hat_1[idx_obs] = predict(model_T1, data = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital.Status=data$Marital.Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, income = data$income, alc=data$alc, opioid=a))$predictions[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  std_income = (data$income - min(data$income, na.rm = T)) / (max(data$income, na.rm = T) - min(data$income, na.rm = TRUE))
  data$num = data$T0_hat_1*exp(-gamma[1]*std_income-gamma[2]*data$alc-gamma[3]*data$Education-gamma[4]*data$Marital.Status-gamma[5]*data$smoke-gamma[6]*data$insurance-gamma[7]*data$Pain)
  data$den = exp(-gamma[1]*std_income-gamma[2]*data$alc-gamma[3]*data$Education-gamma[4]*data$Marital.Status
                 -gamma[5]*data$smoke-gamma[6]*data$insurance-gamma[7]*data$Pain)
  model_num = ranger(
    num ~ Gender + Age + Race,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
  )
  model_den = ranger(
    den ~ Gender + Age + Race,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
  )
  data$pred_num = predict(model_num, data = data)$predictions
  data$pred_den = predict(model_den, data = data)$predictions
  # estimate E(g(L_M) | L_O, RL=0) by the tilt function
  data$E_RL_0 = data$pred_num / data$pred_den
  data$ET_1 = data$E_RL_0
  data$T0_hat_1[idx_miss] = data$E_RL_0[idx_miss]
  
  # a = 0
  a = 0
  data$T0_hat_0[idx_obs] = predict(model_T1, data = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital.Status=data$Marital.Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, income = data$income, alc=data$alc, opioid=a))$predictions[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*std_income-gamma[2]*data$alc-gamma[3]*data$Education-gamma[4]*data$Marital.Status-gamma[5]*data$smoke-gamma[6]*data$insurance-gamma[7]*data$Pain)
  model_num = ranger(
    num ~ Gender + Age + Race,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
  )
  data$pred_num = predict(model_num, data = data)$predictions
  
  # estimate E(g(L_M) | L_O, RL=0) by the tilt function
  data$E_RL_0 = data$pred_num / data$pred_den
  data$ET_0 = data$E_RL_0
  data$T0_hat_0[idx_miss] = data$E_RL_0[idx_miss]
  
  return(list(T_hat_1 = data$T0_hat_1, T_hat_0 = data$T0_hat_0,
              ET_1 = data$ET_1, ET_0 = data$ET_0))
}

# aipw estimator
compute_AIPW_estimator = function(data, gamma, ntrees=100, seed = 123) {
  data$income = data$Family.poverty.income.ratio
  # fit models for A and RA
  model_A = ranger(
    opioid ~ Gender + Age + Race + Education + Marital.Status + insurance + smoke + Pain + alc + income,
    data = data[data$RL==1 & data$RA==1, ],
    num.trees = ntrees, seed = seed
  )
  model_RA = ranger(
    RA ~ Gender + Age + Race + Education + Marital.Status + insurance + smoke + Pain + alc + income,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
  )
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, data = data)$predictions
  data$P_RA = predict(model_RA, data = data)$predictions
  # predict P(P_RL=1 | ...) by estimated alpha
  alpha_hat = solve_alpha(data, gamma = gamma)$alpha
  std_income = (data$income - min(data$income, na.rm = T)) / (max(data$income, na.rm = T) - min(data$income, na.rm = TRUE))
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race 
                    + gamma[3] * data$Education 
                    + gamma[4] * data$Marital.Status + gamma[5] * data$smoke
                    + gamma[6] * data$insurance + gamma[7] * data$Pain 
                    + gamma[1] * std_income + gamma[2] * data$alc)
  
  # Compute inverse probability weights
  # For always treated
  data$W1 = 1 / (data$P_A*data$P_RA*data$P_RL)
  # For never treated
  data$W0 = 1 / ((1-data$P_A)*data$P_RA*data$P_RL)
  
  # load ICE components
  T_hat = compute_ICE_components(data, gamma, ntrees = ntrees)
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
  EY = mean(data$mort5y, na.rm = TRUE)
  causal_effect2 = EY - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect, causal_effect2))
}

# run simulation
run_simulation = function(data, nsim = 1, B = 500, 
                          analysis_gammas_1, analysis_gammas_2,analysis_gammas_3, analysis_gammas_4,
                          analysis_gammas_5, analysis_gammas_6,analysis_gammas_7, 
                          n_tress = 100,
                          ncores = NULL) {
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
    analysis_gamma_1 = analysis_gammas_1,
    analysis_gamma_2 = analysis_gammas_2,
    analysis_gamma_3 = analysis_gammas_3, 
    analysis_gamma_4 = analysis_gammas_4,
    analysis_gamma_5 = analysis_gammas_5, 
    analysis_gamma_6 = analysis_gammas_6,
    analysis_gamma_7 = analysis_gammas_7,
    sim = seq_len(nsim)
  )
  
  # Order by analysis_gamma_1, analysis_gamma_2, sim
  jobs = jobs[
    order(jobs$analysis_gamma_1,
          jobs$analysis_gamma_2,
          jobs$analysis_gamma_3,
          jobs$analysis_gamma_4,
          jobs$analysis_gamma_5,
          jobs$analysis_gamma_6,
          jobs$analysis_gamma_7,
          jobs$sim),
  ]
  row.names(jobs) = NULL
  
  # Parallel simulation
  suppressWarnings({
    with_progress({
      p = progressor(steps = nrow(jobs))
      
      point_est_list = future_lapply(seq_len(nrow(jobs)), function(j) {
        analysis_gamma = c(jobs$analysis_gamma_1[j], jobs$analysis_gamma_2[j],
                           jobs$analysis_gamma_3[j], jobs$analysis_gamma_4[j],
                           jobs$analysis_gamma_5[j], jobs$analysis_gamma_6[j],
                           jobs$analysis_gamma_7[j])
        i = jobs$sim[j]
        cat("Running sim", i, "with analysis_gamma:", jobs$analysis_gamma_1[j], jobs$analysis_gamma_2[j], jobs$analysis_gamma_3[j], "\n")
        
        # Point estimate: c(E1, E0, ATE)
        point_estimates = suppressWarnings(
          compute_AIPW_estimator(data, gamma = analysis_gamma, ntrees = n_tress)
        )
        
        bootstrap_results = replicate(B, {
          df_boot = data[sample(seq_len(nrow(data)), replace = TRUE), , drop = FALSE]
          suppressWarnings(
            compute_AIPW_estimator(df_boot, gamma = analysis_gamma, ntrees = n_tress)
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
          analysis_gamma_1 = analysis_gamma[1],
          analysis_gamma_2 = analysis_gamma[2],
          sim = i,
          
          E1_hat = point_estimates[1],
          E0_hat = point_estimates[2],
          ATE_hat = point_estimates[3],
          TE_hat = point_estimates[4],
          
          se_E1 = boot_se[1],
          se_E0 = boot_se[2],
          se_ATE = boot_se[3],
          se_TE = boot_se[4],
          
          lcl_wald_E1 = lcl_wald[1],
          ucl_wald_E1 = ucl_wald[1],
          lcl_wald_E0 = lcl_wald[2],
          ucl_wald_E0 = ucl_wald[2],
          lcl_wald_ATE = lcl_wald[3],
          ucl_wald_ATE = ucl_wald[3],
          lcl_wald_TE = lcl_wald[4],
          ucl_wald_TE = ucl_wald[4],
          
          lcl_q_E1 = lcl_quantile[1],
          ucl_q_E1 = ucl_quantile[1],
          lcl_q_E0 = lcl_quantile[2],
          ucl_q_E0 = ucl_quantile[2],
          lcl_q_ATE = lcl_quantile[3],
          ucl_q_ATE = ucl_quantile[3],
          lcl_q_TE = lcl_quantile[4],
          ucl_q_TE = ucl_quantile[4]
        )
      }, future.seed = TRUE)
    })
  })
  
  # Combine results
  point_est = do.call(rbind, point_est_list)
  row.names(point_est) = NULL
  
  # sort
  point_est = point_est[
    order(point_est$analysis_gamma_1,
          point_est$analysis_gamma_2,
          point_est$sim),
  ]
  row.names(point_est) = NULL
  
  return(point_est)
}
