# packages
library(dplyr) # for data process
library(nleqslv) # numerically solve estimating equation for alphas
library(nnet) # for multinom
library(future) # for parallel computing
library(future.apply)
library(progressr) # out progress
library(ranger) # for random forest

# Load help functions
source('helps.R')

###### 
# Main
######

# load real data
df_real = read.csv('NHANES_opioid_data.csv')
df = na.omit(df_real)
# Process data
Age_new = ifelse(df$Age == "[65,75]", 0, 1)
df$Age = Age_new

estimators = list(
  AIPW = AIPW_estimator,
  IPW = IPW_estimator,
  ICE = ICE_estimator
)

timing = system.time({
  for (est_name in names(estimators)) {
      point_est = run_parallel_bootstrap(df, estimators[[est_name]])

  write.csv(point_est, paste0(est_name,".csv"), row.names = FALSE)
  }
})

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
message("Done")

