#_______________________________________________________________________________
## scripts/06_linear_arm.R
## Linear-outcome arm: the same 1,800 datasets (same L, U, A), a continuous
## outcome, and the four methods as linear regressions with OVB corrections.
## No MCMC, so it runs in minutes and can run alongside the full run.
#_______________________________________________________________________________


## STEP 1: Load ________________________________________________________________

library(dplyr)

source("R/config.R")
source("R/config_linear.R")
source("R/dgp.R")
source("R/design.R")
source("R/linear_arm.R")


## STEP 2: Quick test on one dataset ___________________________________________
## Expect: lin_m1 far below 1 (c = 2 flips the sign), lin_m2 near 1,
## lin_m3 with delta = 0 near 1.

df <- get_dataset(design, 2, 500, 1)
df <- add_linear_outcome(df, 2, linear, seed = 1)
fit_linear_methods(df, 2, design, linear)


## STEP 3: Run all 1,800 datasets (a few minutes) ______________________________

res_lin <- run_linear_arm(design, linear)


## STEP 4: Summary, with the OVB formula's predicted coverage ___________________
## For lin_m1 to lin_m3, predicted_coverage should track coverage closely:
## in a linear model the coverage formula is (nearly) exact.

summ_lin <- summarize_linear(res_lin)
print(summ_lin, n = Inf, width = Inf)
saveRDS(summ_lin, "results/linear_v1_summary.rds")


## STEP 5: Does a wider prior reduce M4's bias here? ___________________________
## In the linear arm the prior on xi is never updated by the data, so M4's
## bias should NOT shrink as prior_sd grows (it did in the logistic pilot).

summ_lin |>
  filter(method == "lin_m4", c == 2, n == 8000) |>
  select(delta, prior_sd, bias, coverage, mean_width)


## STEP 6: Factor regression: which design factors drive coverage? _____________
## One logistic regression per method, on the per-dataset coverage indicator.
## The same code works on the main (logistic) results from load_results().

fit_cov_m3 <- glm(covered ~ factor(c) + factor(delta) + factor(n),
                  family = binomial, data = filter(res_lin, method == "lin_m3"))
summary(fit_cov_m3)
anova(fit_cov_m3, test = "Chisq")   # deviance explained by each factor

