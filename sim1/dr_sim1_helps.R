################
# Help functions
################

get_true_value = function(theta_alc, theta_opioid, theta_inter_opi_alc, seed = 1605) { 
    set.seed(seed)
    df1 = get_counterfactual_data(a = 1, theta_alc = theta_alc, theta_inter_opi_alc = theta_inter_opi_alc)
    df0 = get_counterfactual_data(a = 0, theta_alc = theta_alc, theta_inter_opi_alc = theta_inter_opi_alc)
    true_mean_1 = mean(df1$mort5y)
    true_mean_0 = mean(df0$mort5y)
    true_ate = true_mean_1 - true_mean_0
    true_value = c(true_mean_1, true_mean_0, true_ate)
    print(true_value)
    return(true_value)
}

# Use numerical method to solve alphas
solve_alpha = function(data, gamma) {
  # Indicator and missing covariate
  RL  = data$RL
  alc = data$alc
  
  idx_obs  = which(RL == 1)
  idx_miss = which(RL == 0)
  
  # Build design matrix
  Z = model.matrix(~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
                   data = data)
  
  p = ncol(Z)
  start = rep(0, p)
  
  # Define g(alpha): length p
  g = function(alpha) {
    # linear predictor for observed only
    eta_obs = as.numeric(Z[idx_obs, , drop = FALSE] %*% alpha) + gamma[1] * alc[idx_obs]
    
    # Set weight
    w = exp(-eta_obs)
    
    # g(alpha) = sum_{obs} Z_i * w_i - sum_{miss} Z_i
    colSums(Z[idx_obs, , drop = FALSE] * w) - colSums(Z[idx_miss, , drop = FALSE])
  }
  
  sol = nleqslv(x = as.numeric(start), fn = g, method = "Newton")
  
  list(
    alpha = setNames(sol$x, colnames(Z)),
    g_at_solution = sol$fvec,
    termcd = sol$termcd,
    message = sol$message,
    iter = sol$iter
  )
}

# RL mis, by removing insurance and pain
solve_alpha_RL_mis = function(data, gamma) {
  # Indicator and missing covariate
  RL  = data$RL
  alc = data$alc
  
  idx_obs  = which(RL == 1)
  idx_miss = which(RL == 0)
  
  # Build design matrix 
  Z = model.matrix(~ Gender + Age + Race + Education + Marital_Status + smoke, data = data)
  
  p = ncol(Z)
  start = rep(0, p)
  
  # Define g(alpha): length p
  g = function(alpha) {
    # linear predictor for observed only
    eta_obs = as.numeric(Z[idx_obs, , drop = FALSE] %*% alpha) + gamma[1] * alc[idx_obs]
    
    # Set weight
    w = exp(-eta_obs)
    
    # g(alpha) = sum_{obs} Z_i * w_i - sum_{miss} Z_i
    colSums(Z[idx_obs, , drop = FALSE] * w) - colSums(Z[idx_miss, , drop = FALSE])
  }
  
  sol = nleqslv(x = as.numeric(start), fn = g, method = "Newton")
  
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
  model_T1 = glm(mort5y ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain + alc + opioid + alc:opioid, data = data[data$RA==1 & data$RL==1,], family = binomial())
  data$T0_hat_1[idx_obs] = predict(model_T1, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_1*exp(-gamma[1]*data$alc)
  data$den = exp(-gamma[1]*data$alc)
  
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
    Pain=data$Pain, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*data$alc)
  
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

# with imputation for E(g(L_M) | L_O)
compute_ICE_components_misspecified = function(data, gamma, ntrees = 100, seed = 123) {
  # fit model for T0
  idx_obs = which(data$RL == 1)
  idx_miss = which(data$RL == 0)
  data$ET_1 = numeric(dim(data)[1])
  data$T0_hat_1 = numeric(dim(data)[1])
  data$ET_0 = numeric(dim(data)[1])
  data$T0_hat_0 = numeric(dim(data)[1])
  
  # a = 1
  a = 1
  # misspecify the mode by removing alc, pain and insurance
  model_T1 = glm(mort5y ~ Gender + Age + Race + Education + Marital_Status + smoke + opioid, data = data[data$RA==1 & data$RL==1,], family = binomial())
  data$T0_hat_1[idx_obs] = predict(model_T1, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, opioid=a), 
    type = "response")[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_1*exp(-gamma[1]*data$alc)
  data$den = exp(-gamma[1]*data$alc)
  
  # misspecify the mode by removing alc, pain and insurance
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed, num.threads = 0
  )
  model_den = ranger(
    den ~ Gender + Age + Race + Education + Marital_Status + smoke,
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
    Marital_Status=data$Marital_Status, smoke=data$smoke, opioid=a), 
    type = "response")[idx_obs]
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*data$alc)
  
  # misspecify the mode by removing alc, pain and insurance
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke,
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

# AIPW estimator
compute_AIPW_estimator = function(data, gamma, ntrees = ntrees) {
  model_A = glm(opioid ~ Gender + Age + insurance + Pain + alc, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + insurance + smoke + Pain + alc, data = data[data$RL==1,], family = binomial())
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")
  # predict P(P_RL=1 | ...) by estimated alpha
  alpha_hat = solve_alpha(data, gamma = gamma)$alpha
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + alpha_hat[8] * data$insurance + alpha_hat[9] * data$Pain 
                    + gamma[1] * data$alc)
  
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
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect))
}

compute_AIPW_estimator_ipw_mis = function(data, gamma, ntrees = ntrees) {
  # misspecify models for A, RA and RL by removing alc, pain and insurance
  model_A = glm(opioid ~ Gender + Age, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + smoke, data = data[data$RL==1,], family = binomial())
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")
  # predict P(P_RL=1 | ...) by estimated alpha
  alpha_hat = solve_alpha_RL_mis(data, gamma = gamma)$alpha
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + gamma[1] * data$alc)
  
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
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect))
}

compute_AIPW_estimator_ice_mis = function(data, gamma, ntrees = ntrees) {
  # fit models for Ak and Rk_A
  model_A = glm(opioid ~ Gender + Age + insurance + Pain + alc, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + insurance + smoke + Pain + alc, data = data[data$RL==1,], family = binomial())
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")
  # predict P(P_R0L=1 | ...) by estimated alpha
  alpha_hat = solve_alpha(data, gamma = gamma)$alpha
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + alpha_hat[8] * data$insurance + alpha_hat[9] * data$Pain 
                    + gamma[1] * data$alc)
  
  # Compute inverse probability weights
  # For always treated
  data$W1 = 1 / (data$P_A*data$P_RA*data$P_RL)
  # For never treated
  data$W0 = 1 / ((1-data$P_A)*data$P_RA*data$P_RL)
  
  # load ICE components
  T_hat = compute_ICE_components_misspecified(data, gamma, ntrees = ntrees)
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
  model_A = glm(opioid ~ Gender + Age + insurance + Pain + alc, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + insurance + smoke + Pain + alc, data = data[data$RL==1,], family = binomial())
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")
  # predict P(P_RL=1 | ...) by estimated alpha
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + alpha_hat[8] * data$insurance + alpha_hat[9] * data$Pain 
                    + gamma[1] * data$alc)
  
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

compute_IPW_sensitivity_analysis_misspecified = function(data, gamma) {
  # get alpha
  alpha_hat = solve_alpha_RL_mis(data, gamma = gamma)$alpha
  
  # fit misspecifeid models for A and RA
  model_A = glm(opioid ~ Gender + Age, data = data[data$RL==1 & data$RA==1,], family = binomial())
  model_RA = glm(RA ~ Gender + Age + Race + Education + Marital_Status + smoke, data = data[data$RL==1,], family = binomial())
  
  # Predict propensity score of exposure and observation indicator
  data$P_A = predict(model_A, newdata = data, type = "response")
  data$P_RA = predict(model_RA, newdata = data, type = "response")

  # misspecify the model for RL
  data$P_RL = expit(alpha_hat[1] + alpha_hat[2] * data$Gender + alpha_hat[3] * data$Age 
                    + alpha_hat[4] * data$Race + alpha_hat[5] * data$Education 
                    + alpha_hat[6] * data$Marital_Status + alpha_hat[7] * data$smoke
                    + gamma[1] * data$alc)
  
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
  model_T0 = glm(mort5y ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain + alc + opioid + alc:opioid, data = data[data$RA==1 & data$RL==1,], family = binomial())
  data$T0_hat_1[idx_obs] = predict(model_T0, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, insurance=data$insurance, 
    Pain=data$Pain, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  # estimate E(g(L_M) | L_O, RL=1)
  model_E_RL_1 = lm(T0_hat_1 ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain, data = data[data$RL==1,])
  data$E_RL_1 = predict(model_E_RL_1, newdata = data, type = "response")
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_1*exp(-gamma[1]*data$alc)
  data$den = exp(-gamma[1]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
  )
  model_den = ranger(
    den ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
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
    Pain=data$Pain, alc=data$alc, opioid=a), 
    type = "response")[idx_obs]
  
  # estimate E(g(L_M) | L_O, RL=1)
  model_E_RL_1 = lm(T0_hat_0 ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain, data = data[data$RL==1,])
  data$E_RL_1 = predict(model_E_RL_1, newdata = data, type = "response")
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke + insurance + Pain,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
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

compute_ICE_estimator_misspecified = function(data, gamma, ntrees = 100, seed = 123) {
  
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
  # misspecify the mode by removing alc, pain and insurance
  model_T0 = glm(mort5y ~ Gender + Age + Race + Education + Marital_Status + smoke + opioid, data = data[data$RA==1 & data$RL==1,], family = binomial())
  data$T0_hat_1[idx_obs] = predict(model_T0, newdata = data.frame(
    Gender=data$Gender, Age=data$Age, Race=data$Race, Education=data$Education,
    Marital_Status=data$Marital_Status, smoke=data$smoke, opioid=a), 
    type = "response")[idx_obs]
  # estimate E(g(L_M) | L_O, RL=1)
  model_E_RL_1 = lm(T0_hat_1 ~ Gender + Age + Race + Education + Marital_Status + smoke, data = data[data$RL==1,])
  data$E_RL_1 = predict(model_E_RL_1, newdata = data, type = "response")
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_1*exp(-gamma[1]*data$alc)
  data$den = exp(-gamma[1]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
  )
  model_den = ranger(
    den ~ Gender + Age + Race + Education + Marital_Status + smoke,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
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
    Marital_Status=data$Marital_Status, smoke=data$smoke, opioid=a), 
    type = "response")[idx_obs]
  
  # estimate E(g(L_M) | L_O, RL=1)
  model_E_RL_1 = lm(T0_hat_0 ~ Gender + Age + Race + Education + Marital_Status + smoke, data = data[data$RL==1,])
  data$E_RL_1 = predict(model_E_RL_1, newdata = data, type = "response")
  
  # compute E(g(L_M) exp(-q(L_M)) | L_O, RL=1) and E(exp(-q(L_M)) | L_O, RL=1)
  data$num = data$T0_hat_0*exp(-gamma[1]*data$alc)
  
  model_num = ranger(
    num ~ Gender + Age + Race + Education + Marital_Status + smoke,
    data = data[data$RL == 1, ],
    num.trees = ntrees, seed = seed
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
run_simulation = function(true_gammas, analysis_gammas, n = 5000, nsim = 1000, B = 500, 
                          theta_alc = 0.4, theta_opioid = 1, theta_inter_opi_alc = 0,
                          ntrees = 100, ncores = NULL, estimator = compute_AIPW_estimator, data = df_real) {
  # Storage
  point_est_list = list()
  
  # Parallel setup
  if (is.null(ncores)) {
    plan(multisession, workers = availableCores() - 1)
  } else {
    plan(multisession, workers = ncores)
  }
  
  handlers(global = TRUE)
  handlers("txtprogressbar")
  
  # Create all jobs
  jobs = expand.grid(
    true_gamma = true_gammas,
    analysis_gamma = analysis_gammas,
    sim = seq_len(nsim)
  )
  
  # Order by true_gamma, analysis_gamma, sim
  jobs = jobs[order(jobs$true_gamma, jobs$analysis_gamma, jobs$sim), ]
  row.names(jobs) = NULL
  
  # Parallel simulation
  suppressWarnings({
    with_progress({
      p = progressor(steps = nrow(jobs))
      
      point_est_list = future_lapply(seq_len(nrow(jobs)), function(j) {
        true_gamma = jobs$true_gamma[j]
        analysis_gamma = jobs$analysis_gamma[j]
        i = jobs$sim[j]
        
        if (i %% 50 == 0) {
          cat(sprintf("processing: true_gamma=%s | analysis_gamma=%s | sim=%s\n",
                      true_gamma, analysis_gamma, i))
        }
        
        # Generate one dataset under the true gamma
        df = get_data(n = n, data = data, gamma = true_gamma, 
          theta_alc = theta_alc, theta_inter_opi_alc = theta_inter_opi_alc)
        
        # Point estimate
        point_estimates = suppressWarnings(
          estimator(df, gamma = analysis_gamma, ntrees = ntrees)
        )
        
        # Run bootstrp if B>1
        if (B > 1) {
          bootstrap_results = replicate(B, {
            df_boot = df[sample(1:nrow(df), replace = TRUE), ]
            suppressWarnings(
              estimator(df_boot, gamma = analysis_gamma, ntrees = ntrees)
            )
          })
          
          bootstrap_results = as.matrix(bootstrap_results)
          
          # Bootstrap SE
          boot_se = apply(bootstrap_results, 1, sd, na.rm = TRUE)
          
          # Wald CI
          lcl_wald = point_estimates - 1.96 * boot_se
          ucl_wald = point_estimates + 1.96 * boot_se
          
          # Quantile CI
          lcl_quantile = apply(bootstrap_results, 1, quantile, probs = 0.025, na.rm = TRUE)
          ucl_quantile = apply(bootstrap_results, 1, quantile, probs = 0.975, na.rm = TRUE)
          
          # Result
          data.frame(
            true_gamma = true_gamma,
            analysis_gamma = analysis_gamma,
            sim = i,
            E1_hat = point_estimates[1],
            E0_hat = point_estimates[2],
            ATE_hat = point_estimates[3],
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
          # Update progress bar
          p(sprintf("true_gamma=%s, analysis_gamma=%s, sim=%s",
                    true_gamma, analysis_gamma, i))
          
          data.frame(
            true_gamma = true_gamma,
            analysis_gamma = analysis_gamma,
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
  
  return(point_est)
}

# summarized result
get_output = function(true_value, res) {
  output = res %>%
  group_by(true_gamma, analysis_gamma) %>%
  summarise(est_1 = mean(E1_hat), est_0 = mean(E0_hat), est_ate = mean(ATE_hat),
            se_1 = sd(E1_hat), se_0 = sd(E0_hat), se_ate = sd(ATE_hat),
            cr_1 = mean(true_value[1] > lcl_q_E1 & true_value[1] < ucl_q_E1) * 100, 
            cr_0 = mean(true_value[2] > lcl_q_E0 & true_value[2] < ucl_q_E0) * 100,
            cr_ate = mean(true_value[3] > lcl_q_ATE & true_value[3] < ucl_q_ATE) * 100,
            bias_1 = mean(E1_hat)-true_value[1], bias_0 = mean(E0_hat)-true_value[2], 
            bias_ate = mean(ATE_hat)-true_value[3],
            rmse_1 = sqrt(mean((E1_hat-true_value[1])^2)), rmse_0 = sqrt(mean((E0_hat-true_value[2])^2)),
            rmse_ate = sqrt(mean((ATE_hat-true_value[3])^2)))
  return(output)
}
