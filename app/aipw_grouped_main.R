library(dplyr) # for data process
library(nleqslv) # numerically solve estimating equation for alphas
library(nnet) # for multinom
library(future) # for parallel computing
library(future.apply)
library(progressr) # out progress
library(ranger) # for random forest

# Load help functions
source("grouped_helps.R")

###### 
# Main
######

message("Read data")

# comlete case
df = read.csv('df_complete.csv')

run = function() {
  # Simulation setup
  points = seq(-6, 6, by = 1)
  analysis_gammas_1 = points
  analysis_gammas_2 = points
  analysis_gammas_3 = c(0)
  cat("analysis_gammas_1:", analysis_gammas_1, "analysis_gammas_2:", analysis_gammas_2, "analysis_gammas_3:", analysis_gammas_3, '\n')
  n = 5000; nsim = 1000; B = 500; theta_alc = 0.4; theta_income = -0.2; theta_opioid = 1; theta_inter_opi_alc = 1; theta_inter_opi_income = -1; n_tress = 100; n_cores = 64; 
  cat("nsim:", nsim, "B:", B, "n_tress:", n_tress, "n_cores:", n_cores, '\n')
  
  message("Running simulation...")
  set.seed(1004)
  point_est = run_simulation(df, 
                             analysis_gammas_1=analysis_gammas_1, 
                             analysis_gammas_2=analysis_gammas_2,
                             analysis_gammas_3=analysis_gammas_3, 
                             nsim = nsim, B = B,
                             n_tress = n_tress,
                             ncores = n_cores)
  
  point_est
}

timing <- system.time({
  point_est = run()
})

write.csv(point_est, "aipw_grouped.csv", row.names = FALSE)

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
message("Done")