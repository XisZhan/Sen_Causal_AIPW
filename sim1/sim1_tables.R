# Load helper functions
source("dr_sim1_helps.R")

res_ipw = read.csv("ipw.csv")
res_ice = read.csv("ice.csv")
res_aipw = read.csv("aipw.csv")

true_value = c(0.5945771, 0.2657884, 0.3287887)
output_ipw = get_output(true_value = true_value, res = res_ipw)
output_ice = get_output(true_value = true_value, res = res_ice)
output_aipw = get_output(true_value = true_value, res = res_aipw)

# save result tables
write.csv(output_ipw, "sim1_ipw.csv", row.names = FALSE)
write.csv(output_ice, "sim1_ice.csv", row.names = FALSE)
write.csv(output_aipw, "sim1_aipw.csv", row.names = FALSE)