# Load packages
library(dplyr) # for data process
library(nleqslv) # for estimating equation for alphas
library(nnet) # for multinom
library(future) # for parallel computing
library(future.apply) # for parallel computing
library(progressr) # out progress
library(ranger) # for random forest

# Load helper functions
source("data_gen.R")
source("sim2_helps.R")

###### 
# Main
######

df_real = read.csv('user/NHANES_opioid_data.csv')

# Process data
Age_new = ifelse(df_real$Age == "[65,75]", 0, 1)
df_real$Age = Age_new

run = function(est = compute_AIPW_estimator) {
  # Simulation setup
  true_gammas_1 = c(1.5)
  true_gammas_2 = c(-1.5)
  analysis_gammas_1 = c(-1.5,1.5)
  analysis_gammas_2 = c(-1.5,1.5)
  n = 5000; nsim = 1000; B = 500; theta_alc = 0.4; theta_income = -0.4; theta_opioid = 1; theta_inter_opi_alc = 1; theta_inter_opi_income = -0.8; n_tress = 100; n_cores = NULL; 
  print(paste("Simulation setup: n =", n, "| nsim =", nsim, "| B =", B, "| theta_alc =", theta_alc, "| theta_income =", theta_income, "| theta_opioid =", theta_opioid, "| theta_inter_opi_alc =", theta_inter_opi_alc, "| theta_inter_opi_income =", theta_inter_opi_income))
  
  message("Generate true values")
  # Generate hypothetical data, get true value
  true_value = get_true_value(theta_income = theta_income, theta_alc = theta_alc, theta_opioid = theta_opioid, theta_inter_opi_alc = theta_inter_opi_alc, theta_inter_opi_income = theta_inter_opi_income)
  #true_value = c(0.2866881, 0.2784705, 0.0082176)
  print(true_value)
  
  message("Running simulation...")
  set.seed(1004)
  point_est = run_simulation(true_gammas_1=true_gammas_1, true_gammas_2=true_gammas_2,
                             analysis_gammas_1=analysis_gammas_1, analysis_gammas_2=analysis_gammas_2,
                             n = n, nsim = nsim, B = B,
                             ncores = n_cores,
                             theta_income = theta_income, theta_alc = theta_alc,
                             theta_inter_opi_alc = theta_inter_opi_alc, 
                             theta_inter_opi_income = theta_inter_opi_income,
                             estimator = est, data = df_real)

  point_est
}

estimators = list(
  AIPW = compute_AIPW_estimator,
  IPW = compute_IPW_sensitivity_analysis,
  ICE = compute_ICE_estimator
)

timing = system.time({
    for (est_name in names(estimators)) {
        point_est = run(est = estimators[[est_name]])

    write.csv(point_est, paste0("sim2_res_",est_name,".csv"), row.names = FALSE)
    }
})

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
message("Done")
