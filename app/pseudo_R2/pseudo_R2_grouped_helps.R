# Helper functions
impute_pm = function(data, draw_income, fit_alc, fit_income, fit_insurance,
                      gamma1 = 1, gamma2 = -1,
                      K = 1000, M = 1, seed = 123) {
  set.seed(seed)
  triplet = c("std_income", "alc", "insurance")
  rows = which(data$RL == 0)
  
  log_add = function(x, y) {
    z = pmax(x, y)
    z + log(exp(x - z) + exp(y - z))
  }
  completed = vector("list", M)
  
  for (m in seq_len(M)) {
    out = data
    for (i in rows) {    
      person = data[i, , drop = FALSE]
      person$std_income = NA_real_
      person$alc = NA_real_
      person$insurance = NA_real_
      
      # draw income
      candidates = draw_income(person, K, fit_income = fit_income)
      nd = person[rep(1L, K), , drop = FALSE]
      nd$std_income = candidates
      
      eta = as.numeric(predict(fit_alc, newdata = nd, type = "link"))
      log_p0 = plogis(eta, lower.tail = FALSE, log.p = TRUE)
      log_p1 = plogis(eta, log.p = TRUE)
      
      insurance_link = function(alcohol) {
        nd$alc = alcohol
        link = as.numeric(predict(fit_insurance, newdata = nd, type = "link"))
        link
      }
      insurance_mix = function(link) {
        log_add(plogis(-link, log.p = TRUE), plogis(link, log.p = TRUE) - gamma1)
      }
      link0 = insurance_link(0)
      link1 = insurance_link(1)
      mass0 = log_p0 + insurance_mix(link0)
      mass1 = log_p1 - gamma2 + insurance_mix(link1)
      log_weights = -gamma1 * candidates + log_add(mass0, mass1)
      
      weights = exp(log_weights - max(log_weights))
      selected = sample.int(K, size = 1L, prob = weights)
      income_draw = candidates[selected]
      # draw alc
      alcohol_draw = rbinom(1L, 1L, plogis(mass1[selected] - mass0[selected]))
      link = if (alcohol_draw == 1L) link1[selected] else link0[selected]
      out$std_income[i] = income_draw
      out$alc[i] = alcohol_draw
      # draw ins
      out$insurance[i] = rbinom(1L, 1L, plogis(link - gamma1))
    }
    completed[[m]] = out
  }
  completed
}

draw_income = function(person, K, fit_income) {
  mu = as.numeric(predict(fit_income, newdata = person))
  s = sigma(fit_income)
  lower = pnorm(0, mean = mu, sd = s)
  upper = pnorm(1, mean = mu, sd = s)
  qnorm(runif(K, min = lower, max = upper), mean = mu, sd = s)
}

pm_pseudo_r2 = function(data, draw_income, fit_alc, fit_income, fit_insurance,
    gamma_grid = expand.grid(gamma1 = -4:4, gamma2 = -4:4),
    K = 1000, M = 10, seed = 123) {

  benchmark_formula = RL ~ factor(Age) + factor(Gender) + factor(Race)
  full_formula = RL ~ factor(Age) + factor(Gender) + factor(Race) +
    std_income + factor(alc) + factor(insurance)

  # Efron's pseudo R2
  null_sse = sum((data$RL - mean(data$RL))^2)
  r2_from_glm = function(formula, d) {
    fit = glm(formula, data = d, family = binomial(), na.action = na.fail)
    r2 = 1 - sum((d$RL - fitted(fit))^2) / null_sse
    r2
  }
  benchmark_r2 = r2_from_glm(benchmark_formula, data)

  values = lapply(seq_len(nrow(gamma_grid)), function(g) {
    message(sprintf(
      "Processing %d/%d: gamma1=%s, gamma2=%s",
      g, nrow(gamma_grid), gamma_grid$gamma1[g], gamma_grid$gamma2[g]
    ))

    draws = impute_pm(data, draw_income, fit_alc, fit_insurance, fit_income = fit_income,
      gamma1 = gamma_grid$gamma1[g], gamma2 = gamma_grid$gamma2[g],
      K = K, M = M, seed = seed
    )

    r2_temp = vapply(draws, function(d) r2_from_glm(full_formula, d), numeric(1))
    mean(r2_temp)
  })
  # combine
  full_r2 = unlist(values, use.names = FALSE)
  k = full_r2 / benchmark_r2

  data.frame(
    gamma1 = gamma_grid$gamma1, gamma2 = gamma_grid$gamma2, M = M,
    R2_L_E = full_r2, R2_LB_E = benchmark_r2, k_E = k,
    L_B = "All", row.names = NULL
  )
}