library(dplyr) # for data process

# Load helper functions
source("sim2_helps.R")

true_value = c(0.2866881, 0.2784705, 0.0082176)
res_ipw = read.csv("ipw.csv")
res_ice = read.csv("ice.csv")
res_aipw = read.csv("aipw.csv")

# get output by estimator, or by estimand
res = get_output_by_estimator_estimand(true_value, res_ipw, res_ice, res_aipw, by_estimator = F)

write.xlsx(res, file = "output_table.xlsx")