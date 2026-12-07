# Sen_Causal_AIPW
R code for the paper "Sensitivity Analysis for Causal Effect Estimation with Missing Not at Random Exposure and Confounders".

## R version
R version 4.3.3 (2024-02-29)

## Code for the simulations
- Run `sim1/dr_main.R` to demonstrate the double robustness of the estimators.
- Run `sim1/sim1_main.R` for sensitivity analysis with one partially observed confounder.
- Run `sim2/sim2_main.R` for sensitivity analysis with two partially observed confounders.
- Run `sim3/interactions_main.R` for sensitivity analysis with interaction terms in the selection bias function.
- Run `sim3/spline_main.R` for sensitivity analysis with a spline-based selection bias function.

## Code for the application
- Run `app/est/complete_case_main.R` for the complete case analysis.
- Run `app/est/aipw_sep_main.R` for causal estimation in the separate analysis.
- Run `app/est/aipw_grouped_main.R` for causal estimation in the grouped analysis.
- Run `app/pseudo_R2/pseudo_R2_sep_main.R` for computing pseudo $R^2$ in the separate analysis.
- Run `app/pseudo_R2/pseudo_R2_grouped_main.R` for computing pseudo $R^2$ in the grouped analysis.
