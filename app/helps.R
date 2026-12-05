# help functions
# IPW
IPW_estimator = function(data, ntrees=100, seed = 123) {
  data$income = data$Family.poverty.income.ratio
  # fit models for A
  model_A = ranger(
    opioid ~ Gender + Age + Race + Education + Marital.Status + insurance + smoke + Pain + alc + income,
    data = data,
    num.trees = ntrees, seed = seed
  )
  data$P_A = predict(model_A, data = data)$predictions
  
  # Compute inverse probability weights
  # truncate P_A to avoid 0 or 1
  data$P_A = pmax(pmin(data$P_A, 0.999), 0.001)
  # For always treated
  data$W1 = 1 / data$P_A
  # For never treated
  data$W0 = 1 / ((1-data$P_A))
  
  # hajek IPW estimator
  counterfactual_mean_1 = mean(data$opioid*data$W1*data$mort5y) / mean(data$opioid*data$W1)
  counterfactual_mean_0 = mean((1-data$opioid)*data$W0*data$mort5y) / mean((1-data$opioid)*data$W0)
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  EY = mean(data$mort5y, na.rm = TRUE)
  causal_effect2 = EY - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect, causal_effect2))
}

# ICE
ICE_estimator = function(data, ntrees = 100, seed = 123) {
  data$income = data$Family.poverty.income.ratio
  data_1 = data; data_0 = data
  data_1$opioid = 1
  data_0$opioid = 0
  
  # fit model for E(Y|L,A)
  model_T = ranger(
    mort5y ~ Gender + Age + Race + Education + Marital.Status + insurance + smoke + Pain + alc + income + opioid,
    data = data,
    num.trees = ntrees, seed = seed
  )
  
  # a = 1
  a = 1
  data$T_pred_1 = predict(model_T, data = data_1)$predictions
  counterfactual_mean_1 = mean(data$T_pred_1)
  
  # a = 0
  a = 0
  data$T_pred_0 = predict(model_T, data = data_0)$predictions
  counterfactual_mean_0 = mean(data$T_pred_0)
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  EY = mean(data$mort5y, na.rm = TRUE)
  causal_effect2 = EY - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect, causal_effect2))
}

# AIPW
AIPW_estimator = function(data, ntrees = 100, seed = 123) {
  data$income = data$Family.poverty.income.ratio
  
  # IPW components
  # fit models for A
  model_A = ranger(
    opioid ~ Gender + Age + Race + Education + Marital.Status + insurance + smoke + Pain + alc + income,
    data = data,
    num.trees = ntrees, seed = seed
  )
  data$P_A = predict(model_A, data = data)$predictions
  
  # Compute inverse probability weights
  # For always treated
  # truncate P_A to avoid 0 or 1
  data$P_A = pmax(pmin(data$P_A, 0.999), 0.001)
  data$W1 = 1 / data$P_A
  # For never treated
  data$W0 = 1 / ((1-data$P_A))
  
  # ICE components
  data_1 = data; data_0 = data
  data_1$opioid = 1
  data_0$opioid = 0
  
  # fit model for E(Y|L,A)
  model_T = ranger(
    mort5y ~ Gender + Age + Race + Education + Marital.Status + insurance + smoke + Pain + alc + income + opioid,
    data = data,
    num.trees = ntrees, seed = seed
  )
  
  # a = 1
  a = 1
  data$T_pred_1 = predict(model_T, data = data_1)$predictions
  # a = 0
  a = 0
  data$T_pred_0 = predict(model_T, data = data_0)$predictions
  
  counterfactual_mean_1 = mean(data$opioid*data$W1*(data$mort5y-data$T_pred_1) + data$T_pred_1)
  counterfactual_mean_0 = mean((1-data$opioid)*data$W0*(data$mort5y-data$T_pred_0) + data$T_pred_0)
  
  causal_effect = counterfactual_mean_1 - counterfactual_mean_0
  EY = mean(data$mort5y, na.rm = TRUE)
  causal_effect2 = EY - counterfactual_mean_0
  
  return(c(counterfactual_mean_1, counterfactual_mean_0, causal_effect, causal_effect2))
}

# run simulation parallel
run_parallel_bootstrap = function(data, estimator_name, B = 1000, ntrees = 100, num_workers = availableCores() - 1, seed = 123) {
  # parallel setup
  plan(multicore, workers = num_workers)
  
  n_rows = nrow(data)
  
  # parallel loop
  boot_results_list = future_lapply(1:B, function(b) {
    # Resample rows with replacement
    boot_indices = sample(1:n_rows, size = n_rows, replace = TRUE)
    boot_data = data[boot_indices, ]
    
    estimator_name(data = boot_data, ntrees = ntrees, seed = b)
  }, future.seed = seed) 
  
  # process the results
  boot_results = as.data.frame(do.call(rbind, boot_results_list))
  colnames(boot_results) = c("mu_1", "mu_0", "effect_1", "effect_2")
  
  return(boot_results)
}
