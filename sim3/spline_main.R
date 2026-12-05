library(dplyr) # for data process
library(nleqslv) # numerically solve estimating equation for alphas
library(nnet) # for multinom
library(future) # for parallel computing
library(future.apply)
library(progressr) # out progress
library(ranger) # for random forest

# Load help functions
source("data_gen_spline.R")
source("spline_helps.R")

message("Read data")

df_real = read.csv('NHANES_opioid_data.csv')

# Process data
Age_new = ifelse(df_real$Age == "[65,75]", 0, 1)
df_real$Age = Age_new

###### 
# Main
######

run = function() {
  # Simulation setup
  true_gammas_1 = c(1)
  true_gammas_2 = c(-1)
  analysis_gammas_1 = c(-1,1)
  analysis_gammas_2 = c(-1,1)
  true_eta_age_alc = c(0)
  true_eta_age_income = c(0)
  true_eta_alc_income = c(0)
  true_eta_inc = c(-1,-0.5,0,0.5,1)
  n = 5000; nsim = 500; B = 500; theta_alc = 0.4; theta_income = -0.4; theta_opioid = 1; theta_inter_opi_alc = 1; theta_inter_opi_income = -0.8; n_tress = 100; n_cores = 20; 
  print(paste("Simulation setup: n =", n, "| nsim =", nsim, "| B =", B, "| theta_alc =", theta_alc, "| theta_income =", theta_income, "| theta_opioid =", theta_opioid, "| theta_inter_opi_alc =", theta_inter_opi_alc, "| theta_inter_opi_income =", theta_inter_opi_income))
  
  message("Generate true value")
  # Generate hypothetical data, get true value
  true_value_knots_ref = get_true_value(theta_income = theta_income, theta_alc = theta_alc, theta_opioid = theta_opioid, theta_inter_opi_alc = theta_inter_opi_alc, theta_inter_opi_income = theta_inter_opi_income)
  true_value = true_value_knots_ref[1]; knots_ref = true_value_knots_ref[2]
#   true_value = c(0.2866881, 0.2784705, 0.0082176, 0.0095777, 0.2880482)
#   knots_ref = c(0.3539557, 0.5202251, 0.6853660)
  cat('true values:', true_value)
  cat('knots_ref:', knots_ref)
  
  message("Running simulation...")
  set.seed(1004)
  point_est = run_simulation(true_gammas_1=true_gammas_1, true_gammas_2=true_gammas_2,
                             analysis_gammas_1=analysis_gammas_1, analysis_gammas_2=analysis_gammas_2,
                             n = n, nsim = nsim, B = B,
                             ncores = n_cores,
                             theta_income = theta_income, theta_alc = theta_alc,
                             theta_inter_opi_alc = theta_inter_opi_alc, 
                             theta_inter_opi_income = theta_inter_opi_income,
                             true_eta_age_alc = true_eta_age_alc, 
                             true_eta_age_income = true_eta_age_income,
                             true_eta_alc_income = true_eta_alc_income,
                             true_eta_inc = true_eta_inc, knots_ref = knots_ref)

  point_est
}

timing = system.time({
    point_est = run()
})

write.csv(point_est, "spline.csv", row.names = FALSE)

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
message("Done")