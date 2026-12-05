library(dplyr) # for data process

# Load helper functions
source("dr_sim1_helps.R")

# true values used in simulation
true_value = c(0.5945771, 0.2657884, 0.3287887) 
res_ipw = read.csv("ipw.csv")
res_ipw_mis = read.csv("ipw_mis.csv")
res_ice = read.csv("ice.csv")
res_ice_mis = read.csv("ice_mis.csv")
res_aipw = read.csv("aipw.csv")
res_aipw_ipw_mis = read.csv("aipw_ps_mis.csv")
res_aipw_ice_mis = read.csv("aipw_om_mis.csv")

output_ipw = get_output(true_value = true_value, res = res_ipw)
output_ipw_mis = get_output(true_value = true_value, res = res_ipw_mis)
output_ice = get_output(true_value = true_value, res = res_ice)
output_ice_mis = get_output(true_value = true_value, res = res_ice_mis)
output_aipw = get_output(true_value = true_value, res = res_aipw)
output_aipw_ipw_mis = get_output(true_value = true_value, res = res_aipw_ipw_mis)
output_aipw_ice_mis = get_output(true_value = true_value, res = res_aipw_ice_mis)

# combine res
output = rbind(output_aipw, 
             output_aipw_ice_mis, output_ice_mis, output_ipw,
             output_aipw_ipw_mis, output_ice, output_ipw_mis)

output = output %>%
  select(true_gamma,est_1,est_0,est_ate,se_1,se_0,se_ate,cr_1,cr_0,cr_ate)

output = output %>%
  summarise(true_gamma, bias_1=true_value[1]-est_1,bias_0=true_value[2]-est_0,bias_ate=true_value[3]-est_ate,se_1,se_0,se_ate,cr_1,cr_0,cr_ate)

write.csv(output, "dr_output.csv", row.names = FALSE)