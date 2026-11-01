#_______________________________________________________________________________
## scripts/03_check_marginal.R
## Checks that the marginalized M3/M4 (U integrated out) give the same answers
## as the latent-U versions, while mixing better and running faster.
## Run step by step.
#_______________________________________________________________________________


## STEP 1: Setup (same scenario and dataset as 02_test_methods.R) ______________

library(cmdstanr)
library(posterior)
source("R/dgp.R")
source("R/truth.R")
source("R/fit_methods.R")

p_L <- 0.5; alpha <- c(1, 1); beta <- c(1, 1, 1); gamma_A <- 2; gamma_Y <- -2
psi_true <- true_psi(p_L, beta, gamma_Y)

set.seed(1)
df <- simulate_data(n = 500, p_L = p_L, alpha = alpha, beta = beta,
                    gamma_A = gamma_A, gamma_Y = gamma_Y)

models <- compile_models()   # now compiles six models


## STEP 2: Latent vs marginalized, wrong guess (the case that warned) __________
## Expect: m3 and m3_marg nearly identical; m4 and m4_marg similar estimates
## and intervals, but m4_marg with much higher ess_bulk and min_ebfmi > 0.3.

cmp <- rbind(
  fit_one("m3",      models, df, guess_A = 1, guess_Y = -1),
  fit_one("m3_marg", models, df, guess_A = 1, guess_Y = -1),
  fit_one("m4",      models, df, guess_A = 1, guess_Y = -1, prior_sd = 1),
  fit_one("m4_marg", models, df, guess_A = 1, guess_Y = -1, prior_sd = 1)
)
print(cmp, digits = 3)


## STEP 3: Same comparison with the correct guess _______________________________

cmp_true <- rbind(
  fit_one("m3",      models, df, guess_A = gamma_A, guess_Y = gamma_Y),
  fit_one("m3_marg", models, df, guess_A = gamma_A, guess_Y = gamma_Y),
  fit_one("m4",      models, df, guess_A = gamma_A, guess_Y = gamma_Y, prior_sd = 0.5),
  fit_one("m4_marg", models, df, guess_A = gamma_A, guess_Y = gamma_Y, prior_sd = 0.5)
)
cmp_true$truth <- psi_true
print(cmp_true, digits = 3)


## STEP 4: Does runtime still grow with n? ______________________________________
## The marginalized model only ever sees 8 cell counts, so n = 5000 should take
## about as long as n = 500.

set.seed(2)
df_big <- simulate_data(n = 5000, p_L = p_L, alpha = alpha, beta = beta,
                        gamma_A = gamma_A, gamma_Y = gamma_Y)
print(rbind(
  fit_one("m4_marg", models, df,     guess_A = 1, guess_Y = -1, prior_sd = 1),
  fit_one("m4_marg", models, df_big, guess_A = 1, guess_Y = -1, prior_sd = 1)
), digits = 3)
