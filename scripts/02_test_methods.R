#_______________________________________________________________________________
## scripts/02_test_methods.R
## Week 2 check: the true psi is computed correctly, and all four methods run
## on one simulated dataset. Run step by step (highlight + Cmd+Enter).
#_______________________________________________________________________________


## STEP 1: Load packages and our functions _____________________________________

library(cmdstanr)
library(posterior)

source("R/dgp.R")
source("R/truth.R")
source("R/fit_methods.R")


## STEP 2: Choose one scenario __________________________________________________
## Same confounding as Oganisian's example, but now the treatment HAS an effect
## (beta1 = 1), so the true psi is not 0 and we need true_psi().

p_L     <- 0.5
alpha   <- c(1, 1)       # alpha0, alpha1
beta    <- c(1, 1, 1)    # beta0, beta1 (treatment effect), beta2
gamma_A <-  2            # true effect of U on A
gamma_Y <- -2            # true effect of U on Y


## STEP 3: True psi, and a brute-force check ___________________________________

psi_true <- true_psi(p_L, beta, gamma_Y)
psi_true

set.seed(2026)
true_psi_mc(p_L, beta, gamma_Y)   # should agree with psi_true to ~3 decimals
# (takes a few seconds: 10 million people)


## STEP 4: Simulate one dataset __________________________________________________

set.seed(1)
df <- simulate_data(n = 500, p_L = p_L, alpha = alpha, beta = beta,
                    gamma_A = gamma_A, gamma_Y = gamma_Y)
head(df)
table(df$A)


## STEP 5: Compile all four models (once per session) ___________________________

models <- compile_models()


## STEP 6: Fit all four methods with a CORRECT guess ____________________________
## Sanity checks: M2 and M3 should cover psi_true; M1 should be biased.

results <- rbind(
  fit_one("m1", models, df),
  fit_one("m2", models, df),
  fit_one("m3", models, df, guess_A = gamma_A, guess_Y = gamma_Y),
  fit_one("m4", models, df, guess_A = gamma_A, guess_Y = gamma_Y, prior_sd = 0.5)
)
results$truth   <- psi_true
results$covered <- results$lower <= psi_true & psi_true <= results$upper
print(results, digits = 3)


## STEP 7: Fit M3 and M4 with a WRONG guess ______________________________________
## The analyst guesses half the true confounding strength.

wrong <- rbind(
  fit_one("m3", models, df, guess_A = 1, guess_Y = -1),
  fit_one("m4", models, df, guess_A = 1, guess_Y = -1, prior_sd = 1)
)
wrong$truth   <- psi_true
wrong$covered <- wrong$lower <= psi_true & psi_true <= wrong$upper
print(wrong, digits = 3)


## STEP 8: Check that M3 with a zero guess matches M1 ___________________________
## (a guess of no confounding should reproduce the naive answer)

print(rbind(fit_one("m1", models, df),
            fit_one("m3", models, df, guess_A = 0, guess_Y = 0)), digits = 3)

library(bayesplot)
library(ggplot2)

sd4  <- make_stan_data("m4", df, guess_A = 1, guess_Y = -1, prior_sd = 1)
fit4 <- models$m4$sample(data = sd4, seed = 1, chains = 4, parallel_chains = 4, refresh = 0)
fit4$summary(c("gamma_A", "gamma_Y", "psi"))
bayesplot::mcmc_trace(fit4$draws(c("gamma_A", "gamma_Y")))
bayesplot::mcmc_pairs(fit4$draws(c("gamma_A", "gamma_Y")))
