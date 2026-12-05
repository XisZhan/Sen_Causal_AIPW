# Generate data
expit = function(x) 1 / (1 + exp(-x))
get_data = function(n = 4000, data = df_real, gamma = c(1, -0.5), 
                    theta_income = -0.2, theta_alc = 0.4, theta_opioid = 1, theta_inter_opi_alc = 0, 
                    theta_inter_opi_income = 0,
                    eta_age_alc = 0, eta_age_income = 0, eta_alc_income = 0, eta_spline = 0,
                    eta_inc = 0, knots_ref = c(-1.645, 0, 1.645)) {
  # Generate variables based on the time order
  Age = rbinom(n, 1, 0.4462832)
  Gender = rbinom(n, 1, 0.4961912)
  prop = c(0.61518256, 0.14946152, 0.18439716, 0.05095876)
  Race = sample(c(1, 2, 3, 4), size = n, replace = TRUE, prob = prop)
  # Generate Education
  fit = multinom(Education ~ Age + Race, data = df_real, trace = FALSE)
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
  # Family.poverty.income.ratio
  income = rnorm(n, mean = 0.79979 + 0.09261*Gender - 0.21851*Age - 0.19639*Race + 0.57767*Education + 0.37246*Marital_Status - 0.01669*smoke + 0.51185*insurance - 0.09060*Pain)
  # alc
  alc = rbinom(n, 1, expit(-1.61214 + 1.10700*Gender - 0.10374*Age - 0.02677*Education - 0.16452*Marital_Status + 0.06149*insurance + 0.75837*smoke + 0.08980*Pain + 0.37888*income))
  # RL
  std_income = (income - min(income)) / (max(income) - min(income, na.rm = TRUE))
  # get nonlinear term of spline function
  nonlinear_spline_income = get_non_linear_basis(std_income, knots_ref)
  RL = rbinom(n, 1, expit(1.37311 + 0.16545*Gender - 0.02888*Age - 0.01150*Race - 0.04818*Education - 0.11971*Marital_Status - 0.07468*insurance + 0.06681*smoke + 0.12433*Pain 
                          + gamma[1]*std_income + gamma[2]*alc
                          + eta_age_alc*Age*alc + eta_age_income*Age*std_income 
                          + eta_alc_income*alc*std_income
                          + eta_inc*nonlinear_spline_income)
              )
  # opioid
  opioid = rbinom(n, 1, expit(-2.5 - 0.34943*Gender - 0.10614*Age + 1.90932*insurance + 1.69983*Pain + 0.5*alc - 0.3*income))
  # RA
  RA = rbinom(n, 1, expit(3.62563 - 1.05845*Gender - 0.12334*Age + 0.02593*Race + 0.61335*Education + 1.32360*Marital_Status + 0.80532*insurance + 0.85233*smoke + 1.02481*Pain + 0.01970*alc - 0.05337*income - 3.5*opioid))
  # mort5y
  mort5y = rbinom(n, 1, expit(-2 + 0.79583*Gender + 1.17563*Age - 0.13318*Race - 0.06275*Education - 0.38770*Marital_Status + 0.86995*insurance + 0.49687*smoke + 0.37576*Pain + theta_income*income + theta_alc*alc + theta_opioid*opioid + theta_inter_opi_alc*(opioid*alc) + theta_inter_opi_income*(opioid*income)))
  
  # Return as data frame
  data.frame(
    Age, Gender, Race, Education, Marital_Status, insurance, smoke, Pain, income, alc, opioid, mort5y, RL, RA
  )
}

# Get hypothetical data
get_counterfactual_data = function(n = 10000000, data = df_real, a = 1, 
                                   theta_income = -0.2, theta_alc = 0.4, theta_opioid = 1, 
                                   theta_inter_opi_alc = 0, theta_inter_opi_income = 0) {
  # Generate variables based on the time order
  Age = rbinom(n, 1, 0.4462832)
  Gender = rbinom(n, 1, 0.4961912)
  prop = c(0.61518256, 0.14946152, 0.18439716, 0.05095876)
  Race = sample(c(1, 2, 3, 4), size = n, replace = TRUE, prob = prop)
  # Generate Education
  fit = multinom(Education ~ Age + Race, data = df_real, trace = FALSE)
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
  # Family.poverty.income.ratio
  income = rnorm(n, mean = 0.79979 + 0.09261*Gender - 0.21851*Age - 0.19639*Race + 0.57767*Education + 0.37246*Marital_Status - 0.01669*smoke + 0.51185*insurance - 0.09060*Pain)
  # alc
  alc = rbinom(n, 1, expit(-1.61214 + 1.10700*Gender - 0.10374*Age - 0.02677*Education - 0.16452*Marital_Status + 0.06149*insurance + 0.75837*smoke + 0.08980*Pain + 0.37888*income))
  # opioid
  opioid = a
  # mort5y
  mort5y = rbinom(n, 1, expit(-2 + 0.79583*Gender + 1.17563*Age - 0.13318*Race - 0.06275*Education - 0.38770*Marital_Status + 0.86995*insurance + 0.49687*smoke + 0.37576*Pain + theta_income*income + theta_alc*alc + theta_opioid*opioid + theta_inter_opi_alc*(opioid*alc) + theta_inter_opi_income*(opioid*income)))
  
  # Return as data frame
  data.frame(
    Age, Gender, Race, Education, Marital_Status, insurance, smoke, Pain, income, alc, opioid, mort5y
  )
}