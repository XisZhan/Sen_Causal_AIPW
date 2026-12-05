# Load packages
library(dplyr) # for data process
library(nleqslv) # for estimating equation for alphas
library(nnet) # for multinom
library(future) # for parallel computing
library(future.apply) # for parallel computing
library(progressr) # out progress
library(ranger) # for random forest

# Load helper functions
source("dr_sim1_helps.R")

###### 
# Main
######

df_real = read.csv('user/NHANES_opioid_data.csv')

# Process data
Age_new = ifelse(df_real$Age == "[65,75]", 0, 1)
df_real$Age = Age_new

run = function(est = compute_AIPW_estimator) {
  # Simulation setup
  gamma = -0.2
  true_gammas = c(gamma)
  analysis_gammas = c(gamma)
  n = 5000; nsim = 1000; B = 500; theta_alc = 0.4; theta_opioid = 1; theta_inter_opi_alc = 1; n_trees = 100; n_cores = 20; 
  print(paste("Simulation setup: n =", n, "| nsim =", nsim, "| B =", B, "| theta_alc =", theta_alc, "| theta_opioid =", theta_opioid, "| theta_inter_opi_alc =", theta_inter_opi_alc))

  message("Generate true values")
  # Generate hypothetical data, get true value
  true_value = get_true_value(theta_alc = theta_alc, theta_opioid = theta_opioid, theta_inter_opi_alc = theta_inter_opi_alc)
  #true_value = c(0.5945771, 0.2657884, 0.3287887) # true values using the seed
  print(true_value)
  
  message("Running simulation...")
  set.seed(1813)
  point_est = run_simulation(true_gammas = true_gammas, analysis_gammas = analysis_gammas,
                             n = n, nsim = nsim, B = B,
                             ncores = n_cores,
                             theta_alc = theta_alc, theta_inter_opi_alc = theta_inter_opi_alc,
                             estimator = est,
                             data = df_real)

  point_est
}

estimators = list(
  AIPW = compute_AIPW_estimator,
  AIPW_ipw_mis = compute_AIPW_estimator_ipw_mis,
  AIPW_ice_mis = compute_AIPW_estimator_ice_mis,
  IPW = compute_IPW_sensitivity_analysis,
  IPW_mis = compute_IPW_sensitivity_analysis_misspecified,
  ICE = compute_ICE_estimator,
  ICE_mis = compute_ICE_estimator_misspecified
)

timing = system.time({
    for (est_name in names(estimators)) {
        point_est = run(est = estimators[[est_name]])

    write.csv(point_est, paste0("dr_res_",est_name,".csv"), row.names = FALSE)
    }
})

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
message("Done")
