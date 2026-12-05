# Help functions
# get nonlinear basis function
get_non_linear_basis = function(LM, knots, std = TRUE) {
  k1 = knots[1]
  k2 = knots[2]
  k3 = knots[3]
  positive_cube = function(z) {
    pmax(z, 0)^3
  }
  H = positive_cube(LM - k1) -
    ((k3 - k1) / (k3 - k2)) * positive_cube(LM - k2) +
    ((k2 - k1) / (k3 - k2)) * positive_cube(LM - k3)
  
  if (std) {
    H = H / (k3 - k1)^2
  }
  return(H)
}

# Use numerical method to solve alphas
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

# AIPW estimator from Lan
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
  
  # a = 1
  counterfactual_mean_1 = mean(data$opioid*data$RA*data$RL*data$W1*(data$mort5y-T_hat_1) 
                               + data$RL*(1-data$P_RL)/data$P_RL*(T_hat_1-ET_1)
                               + T_hat_1)
  
  # a = 0
  counterfactual_mean_0 = mean((1-data$opioid)*data$RA*data$RL*data$W0*(data$mort5y-T_hat_0) 
                               + data$RL*(1-data$P_RL)/data$P_RL*(T_hat_0-ET_0)
                               + T_hat_0)
  
#   N = dim(data)[1]
#   # a = 1
#   term1 = sum(
#     data$opioid*data$RA*data$RL*data$W1*(data$mort5y-T_hat_1), na.rm = T
#   ) / sum(
#     data$opioid*data$RA*data$RL*data$W1, na.rm = T
#   )
#   term2 = sum(
#     data$RL*(1-data$P_RL)/data$P_RL*(T_hat_1-ET_1), na.rm = T
#   ) / N / (
#     sum(data$RL*(1-data$P_RL)/data$P_RL, na.rm = T) / sum(1-data$RL)
#   )
#   term3 = sum(T_hat_1, na.rm = T) / N
#   counterfactual_mean_1 = term1 + term2 + term3
  
#   # a = 0
#   term1 = sum(
#     (1-data$opioid)*data$RA*data$RL*data$W0*(data$mort5y-T_hat_0), na.rm = T
#   ) / sum(
#     (1-data$opioid)*data$RA*data$RL*data$W0, na.rm = T
#   )
#   term2 = sum(
#     data$RL*(1-data$P_RL)/data$P_RL*(T_hat_0-ET_0), na.rm = T
#   ) / N / (
#     sum(data$RL*(1-data$P_RL)/data$P_RL, na.rm = T) / sum(1-data$RL)
#   )
#   term3 = sum(T_hat_0, na.rm = T) / N
#   counterfactual_mean_0 = term1 + term2 + term3
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  EY = mean(data$mort5y, na.rm = TRUE)
  causal_effect2 = EY - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect, causal_effect2, EY))
}

# run simulation
run_simulation = function(n = 3000, nsim = 1000, B = 500, 
                          true_gammas_1, true_gammas_2, analysis_gammas_1, analysis_gammas_2,
                          theta_income = -0.2, theta_alc = 0.4, theta_opioid = 1, 
                          theta_inter_opi_alc = 0, theta_inter_opi_income = 0,
                          true_eta_age_alc = NULL, true_eta_age_income = NULL, true_eta_alc_income = NULL,
                          true_eta_inc = NULL, knots_ref = NULL,
                          ncores = NULL, ntrees = 100) {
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
    true_eta_age_alc = true_eta_age_alc,
    true_eta_age_income = true_eta_age_income,
    true_eta_alc_income = true_eta_alc_income,
    true_eta_inc = true_eta_inc,
    sim = seq_len(nsim)
  )
  
  # Order by true_gamma_1, true_gamma_2, analysis_gamma_1, analysis_gamma_2, sim...
  jobs = jobs[
    order(jobs$true_gamma_1,
          jobs$true_gamma_2,
          jobs$analysis_gamma_1,
          jobs$analysis_gamma_2,
          jobs$true_eta_age_alc,
          jobs$true_eta_age_income,
          jobs$true_eta_alc_income,
          jobs$true_eta_inc,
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
        true_eta_age_alc = jobs$true_eta_age_alc[j]
        true_eta_age_income = jobs$true_eta_age_income[j]
        true_eta_alc_income = jobs$true_eta_alc_income[j]
        true_eta_inc = jobs$true_eta_inc[j]
        i = jobs$sim[j]
        
        if (i %% 50 == 0) {
          cat(sprintf(
            "processing: true_gamma=(%s,%s) | analysis_gamma=(%s,%s) | sim=%s\n",
            true_gamma[1], true_gamma[2], analysis_gamma[1], analysis_gamma[2], 
            true_eta_age_alc, true_eta_age_income, true_eta_alc_income, true_eta_inc, i
          ))
        }
        
        # Generate one dataset under the true gamma
        df = get_data(n = n, gamma = true_gamma, 
                      theta_income = theta_income, theta_alc = theta_alc, 
                      theta_inter_opi_alc = theta_inter_opi_alc, 
                      theta_inter_opi_income = theta_inter_opi_income,
                      eta_age_alc = true_eta_age_alc, eta_age_income = true_eta_age_income, 
                      eta_alc_income = true_eta_alc_income,
                      eta_inc = true_eta_inc, knots_ref = knots_ref)
        
        # Point estimate: c(E1, E0, ATE)
        point_estimates = suppressWarnings(
          compute_AIPW_estimator(df, gamma = analysis_gamma, ntrees)
        )
        
        # Run bootstrp if B>1
        if (B>1) {
          bootstrap_results = replicate(B, {
            df_boot = df[sample(seq_len(nrow(df)), replace = TRUE), , drop = FALSE]
            suppressWarnings(
              compute_AIPW_estimator(df_boot, gamma = analysis_gamma, ntrees)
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
            eta_age_alc = true_eta_age_alc,
            eta_age_inc = true_eta_age_income,
            eta_alc_inc = true_eta_alc_income,
            eta_inc = true_eta_inc,
            sim = i,
            obs = mean(df$RL),
            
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
        } else {
          # Update progress bar
          p()
          
          # Return one row
          data.frame(
            true_gamma_1 = true_gamma[1],
            true_gamma_2 = true_gamma[2],
            analysis_gamma_1 = analysis_gamma[1],
            analysis_gamma_2 = analysis_gamma[2],
            eta_age_alc = true_eta_age_alc,
            eta_age_inc = true_eta_age_income,
            eta_alc_inc = true_eta_alc_income,
            eta_inc = true_eta_inc,
            sim = i,
            obs = mean(df$RL),
            E1_hat = point_estimates[1],
            E0_hat = point_estimates[2],
            EY_hat = mean(df$mort5y),
            ATE_hat = point_estimates[3],
            TE_hat = point_estimates[4]
          )
        }
        
      }, future.seed = TRUE)
    })
  })
  
  # Combine results
  point_est = do.call(rbind, point_est_list)
  row.names(point_est) = NULL
  
  # Explicitly sort again
  point_est = point_est[
    order(point_est$true_gamma_1,
          point_est$true_gamma_2,
          point_est$analysis_gamma_1,
          point_est$analysis_gamma_2,
          point_est$eta_age_alc,
          point_est$eta_age_inc,
          point_est$eta_alc_inc,
          point_est$eta_inc,
          point_est$sim),
  ]
  row.names(point_est) = NULL
  
  return(point_est)
}

# Generate hypothetical data
get_true_value = function(theta_income, theta_alc, theta_opioid, theta_inter_opi_alc, theta_inter_opi_income, seed = 1000) { 
  # [1] 0.2866881 0.2784705 0.0082176 0.0095777
  # 5%       50%       95% 
  # 0.3539557 0.5202251 0.6853660
  set.seed(seed)
  # E(Y1) and E(Y0)
  df1 = get_counterfactual_data(a = 1, theta_income = theta_income, theta_alc = theta_alc, theta_opioid = theta_opioid, theta_inter_opi_alc = theta_inter_opi_alc, theta_inter_opi_income = theta_inter_opi_income)
  df0 = get_counterfactual_data(a = 0, theta_income = theta_income, theta_alc = theta_alc, theta_opioid = theta_opioid, theta_inter_opi_alc = theta_inter_opi_alc, theta_inter_opi_income = theta_inter_opi_income)
  true_mean_1 = mean(df1$mort5y)
  true_mean_0 = mean(df0$mort5y)
  true_ate = true_mean_1 - true_mean_0
  # E(Y) and knots
  df = get_data(n = 10000000, theta_income = theta_income, theta_alc = theta_alc, 
                theta_opioid = theta_opioid, theta_inter_opi_alc = theta_inter_opi_alc,
                theta_inter_opi_income = theta_inter_opi_income)
  # knots from reference data
  std_income = (df$income - min(df$income)) / (max(df$income) - min(df$income, na.rm = TRUE))
  knots_ref = quantile(std_income, probs = c(0.05, 0.50, 0.95))
  
  true_EY = mean(df$mort5y)
  true_te = true_EY - true_mean_0
  true_value = c(true_mean_1, true_mean_0, true_ate, true_te, true_EY)
  return(c(true_value, knots_ref))
}