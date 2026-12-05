library(dplyr)
library(tidyr)
library(openxlsx)

source("pseudo_R2_sep_helps.R")

######
# Main
######

# Load data
df_real = read.csv('NHANES_opioid_data.csv')
# Process data
Age_new = ifelse(df_real$Age == "[65,75]", 0, 1)
df_real$Age = Age_new
df = df_real
df = df %>%
  mutate(RL = if_else(if_any(c(Family.poverty.income.ratio, alc,
                               Education, Marital.Status, smoke, insurance, Pain), is.na), 0, 1))

# R_A
df$RA = ifelse(is.na(df$opioid), 0, 1)

# Prepare data
data = df
data$income = data$Family.poverty.income.ratio
data$std_income = (data$income - min(data$income, na.rm = T)) / (max(data$income, na.rm = T) - min(data$income, na.rm = TRUE))
cc = subset(data, RL == 1)

# Fit models for imputation
fit_income = lm(std_income ~ factor(Age) + factor(Gender) + factor(Race),
                 data = cc)
fit_alc = glm(alc ~ factor(Age) + factor(Gender) + factor(Race) + std_income,
               family = binomial(), data = cc)

gamma1_values = seq(-6, 6, by = 1)
gamma2_values = seq(-6, 6, by = 1)
K = 3000
M = 10
seed = 123

cat("gammas in gamma1_values", gamma1_values, "\n")

timing = system.time({
  pseudo_r2_results = pm_pseudo_r2_parallel(
    data = data,
    draw_income = draw_income,
    fit_alc = fit_alc,
    fit_income = fit_income,
    gamma_grid = expand.grid(gamma1 = gamma1_values, gamma2 = gamma2_values),
    K = K,
    M = M,
    seed = seed,
  )
})
print(summary(pseudo_r2_results))

cat("Writing pseudo R2 results to Excel file...\n")

openxlsx::write.xlsx(pseudo_r2_results, file = file.path(file_path, "pseudo_r2.xlsx"), overwrite = TRUE)

cat("\nElapsed time:", timing[["elapsed"]], "seconds\n")
cat("Elapsed time:", timing[["elapsed"]] / 60, "minutes\n")
