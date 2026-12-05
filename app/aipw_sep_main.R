library(dplyr) # for data process
library(nleqslv) # numerically solve estimating equation for alphas
library(nnet) # for multinom
library(future) # for parallel computing
library(future.apply)
library(progressr) # out progress
library(ranger) # for random forest

# Load help functions
source("sep_helps.R")

###### 
# Main
######

message("Read data")

df_real = read.csv('NHANES_opioid_data.csv')

# Process data
Age_new = ifelse(df_real$Age == "[65,75]", 0, 1)
df_real$Age = Age_new
# Create observation indicator R_L for all the missing confounders, R_L=0 if at least one of the confounders are missing.
df = df_real
df = df %>%
  mutate(RL = if_else(if_any(c(Family.poverty.income.ratio, alc, Education, Marital.Status, smoke, insurance, Pain), is.na), 0, 1))
# R_A
df$RA = ifelse(is.na(df$opioid), 0, 1)

run = function() {
  # Simulation setup
  points = seq(-6, 6, by = 1)
  analysis_gammas_1 = points
  analysis_gammas_2 = points
  analysis_gammas_3 = c(0)
  analysis_gammas_4 = c(0)
  analysis_gammas_5 = c(0)
  analysis_gammas_6 = c(0)
  analysis_gammas_7 = c(0)
  cat("analysis_gammas_1:", analysis_gammas_1, "analysis_gammas_2:", analysis_gammas_2, "analysis_gammas_3:", analysis_gammas_3, "analysis_gammas_4:", analysis_gammas_4, "analysis_gammas_5:", analysis_gammas_5, "analysis_gammas_6:", analysis_gammas_6, "analysis_gammas_7:", analysis_gammas_7, '\n')
  n = 5000; nsim = 1000; B = 500; theta_alc = 0.4; theta_income = -0.2; theta_opioid = 1; theta_inter_opi_alc = 1; theta_inter_opi_income = -1; n_tress = 100; n_cores = 64; 
  cat("nsim:", nsim, "B:", B, "n_tress:", n_tress, "n_cores:", n_cores, '\n')
  
  message("Running simulation...")
  set.seed(1004)
  point_est = run_simulation(df, 
                             analysis_gammas_1=analysis_gammas_1, 
                             analysis_gammas_2=analysis_gammas_2,
                             analysis_gammas_3=analysis_gammas_3, 
                             analysis_gammas_4=analysis_gammas_4,
                             analysis_gammas_5=analysis_gammas_5,
                             analysis_gammas_6=analysis_gammas_6,
                             analysis_gammas_7=analysis_gammas_7,
                             nsim = nsim, B = B,
                             n_tress = n_tress,
                             ncores = n_cores)
  
  point_est
}

timing <- system.time({
  point_est = run()
})

write.csv(point_est, "aipw_sep.csv", row.names = FALSE)

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
message("Done")