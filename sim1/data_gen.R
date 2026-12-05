expit = function(x) 1 / (1 + exp(-x))

# Generate data
get_data = function(n = 4000, data = df_real, gamma = -0.2,
                    theta_alc = 0.4, theta_opioid = 1, theta_inter_opi_alc = 0) {
  # Generate variables based on the time order
  Age = rbinom(n, 1, 0.4462832)
  Gender = rbinom(n, 1, 0.4961912)
  prop = c(0.61518256, 0.14946152, 0.18439716, 0.05095876)
  Race = sample(c(1, 2, 3, 4), size = n, replace = TRUE, prob = prop)
  # Generate Education
  fit = multinom(Education ~ Age + Race, data = data, trace = FALSE)
  p_hat = predict(fit, newdata = data.frame(Age=Age, Race=Race), type = "probs")
  Education = sapply(1:nrow(p_hat), function(i) {
    sample(c(1, 2, 3), size = 1, prob = p_hat[i, ])
  })
  # Marital.Status
  Marital_Status = rbinom(n, 1, expit(-0.584341 + 1.446739*Gender - 0.842225*Age + 0.008764*Race + 0.249979*Education))
  # insurance
  insurance = rbinom(n, 1, expit(3.3713 - 0.1190*Gender + 0.8259*Age - 0.7574*Race + 1.1108*Education + 0.4003*Marital_Status))
  # smoke
  smoke = rbinom(n, 1, expit(-0.21055 + 1.27511*Gender - 0.37218*Age - 0.11625*Race - 0.07407*Education - 0.27849*Marital_Status + 0.29150*insurance))
  # Pain
  Pain = rbinom(n, 1, expit(-1.6965 - 0.2947*Gender - 0.2302*Age - 0.1577*Race + 0.29150*insurance + 0.1685*smoke))
  # alc
  #alc = rbinom(n, 1, expit(-1.031301 + 1.270772*Gender - 0.149015*Age + 0.204505*Education + 0.025576*Marital_Status + 0.032598*insurance + 0.909814*smoke - 0.006601*Pain))
  alc = rbinom(n, 1, expit(0.4 + 0.05*Gender - 0.04*Age + 0.03*Education + 0.025576*Marital_Status + 0.032598*insurance + 0.03*smoke - 0.006601*Pain))
  # RL
  #RL = rbinom(n, 1, expit(2.5 + 0.15816*Gender - 0.25482*Age - 0.22279*Race + 0.24189*Education + 0.29330*Marital_Status - 0.18550*insurance + 0.21492*smoke + 0.07558*Pain + gamma*alc))
  RL = rbinom(n, 1, expit(0.5 + 0.15816*Gender - 0.25482*Age - 0.22279*Race + 0.24189*Education + 0.29330*Marital_Status - 0.18550*insurance + 0.21492*smoke + 0.07558*Pain + gamma*alc))
  # opioid
  opioid = rbinom(n, 1, expit(-2.5 - 0.41178*Gender - 0.5*Age + 1.65622*insurance + 1.73577*Pain + 0.5*alc))
  
  # RA
  RA = rbinom(n, 1, expit(5 - 0.9425*Gender - 0.3784*Age - 0.2621*Race + 0.2157*Education + 1.5035*Marital_Status + 0.6323*insurance + 0.3735*smoke + 0.6690*Pain - 0.3243*alc - 3.5*opioid))
  # mort5y
  mort5y = rbinom(n, 1, expit(-2.3 + 0.78899*Gender + 1.22844*Age - 0.09788*Race - 0.10023*Education - 0.39183*Marital_Status + 0.70542*insurance + 0.50191*smoke + 0.41463*Pain - theta_alc*alc + theta_opioid*opioid + theta_inter_opi_alc*(opioid*alc)))
  
  # Return as data frame
  data.frame(
    Age, Gender, Race, Education, Marital_Status, insurance, smoke, Pain, alc, opioid, mort5y, RL, RA
  )
}

# Get hypothetical data
get_counterfactual_data = function(n = 10000000, data = df_real, a = 1, 
                                   theta_alc = 0.4, theta_opioid = 1, theta_inter_opi_alc = 0) {
  # Generate variables based on the time order
  Age = rbinom(n, 1, 0.4462832)
  Gender = rbinom(n, 1, 0.4961912)
  prop = c(0.61518256, 0.14946152, 0.18439716, 0.05095876)
  Race = sample(c(1, 2, 3, 4), size = n, replace = TRUE, prob = prop)
  # Generate Education
  fit = multinom(Education ~ Age + Race, data = data, trace = FALSE)
  p_hat = predict(fit, newdata = data.frame(Age=Age, Race=Race), type = "probs")
  Education = sapply(1:nrow(p_hat), function(i) {
    sample(c(1, 2, 3), size = 1, prob = p_hat[i, ])
  })
  # Marital.Status
  Marital_Status = rbinom(n, 1, expit(-0.584341 + 1.446739*Gender - 0.842225*Age + 0.008764*Race + 0.249979*Education))
  # insurance
  insurance = rbinom(n, 1, expit(3.3713 - 0.1190*Gender + 0.8259*Age - 0.7574*Race + 1.1108*Education + 0.4003*Marital_Status))
  # smoke
  smoke = rbinom(n, 1, expit(-0.21055 + 1.27511*Gender - 0.37218*Age - 0.11625*Race - 0.07407*Education - 0.27849*Marital_Status + 0.29150*insurance))
  # Pain
  Pain = rbinom(n, 1, expit(-1.6965 - 0.2947*Gender - 0.2302*Age - 0.1577*Race + 0.29150*insurance + 0.1685*smoke))
  # alc
  alc = rbinom(n, 1, expit(0.4 + 0.05*Gender - 0.04*Age + 0.03*Education + 0.025576*Marital_Status + 0.032598*insurance + 0.03*smoke - 0.006601*Pain))
  # opioid
  opioid = a
  # mort5y
  mort5y = rbinom(n, 1, expit(-2.3 + 0.78899*Gender + 1.22844*Age - 0.09788*Race - 0.10023*Education - 0.39183*Marital_Status + 0.70542*insurance + 0.50191*smoke + 0.41463*Pain - theta_alc*alc + theta_opioid*opioid + theta_inter_opi_alc*(opioid*alc)))
  
  # Return as data frame
  data.frame(
    Age, Gender, Race, Education, Marital_Status, insurance, smoke, Pain, alc, opioid, mort5y
  )
}