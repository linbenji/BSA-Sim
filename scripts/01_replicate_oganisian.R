#_______________________________________________________________________________
## 01_replicate_oganisian.R
## Reproduces Oganisian (2026) Example 2 (Section 3.2) using cmdstanr.
## Adapted from reference/unmeasured_confounding/ (originally written for rstan).
## Open BSA-Sim.Rproj first so the relative file paths below work.
## Run one step at a time: highlight a step's lines and press Cmd+Enter.
#_______________________________________________________________________________


## STEP 1: Load packages _______________________________________________________

library(cmdstanr)
library(posterior)
library(latex2exp)
library(ggplot2)
library(reshape2)


## STEP 2: Simulate data _______________________________________________________

set.seed(1)

n <- 300                                          # 300 subjects
u <- rnorm(n, 0, 1)                               # unmeasured confounder, higher u = sicker
l <- rbinom(n, 1, 0.5)                            # measured confounder
a <- rbinom(n, 1, plogis(1 + 1*l + 2*u))          # sicker patients more likely treated  (true xi2 =  2)
y <- rbinom(n, 1, plogis(1 + 1*l - 2*u + 0*a))    # sicker patients less likely recover  (true xi1 = -2)
# 0*a: treatment has NO effect, true ATE = 0

# quick look at the data
table(a)                       # how many treated vs untreated
mean(y[a == 1])                # recovery rate among treated
mean(y[a == 0])                # recovery rate among untreated (should be higher, due to confounding)


## STEP 3: Compile the Stan model ______________________________________________
## (the C++ step: takes ~30-60 seconds the first time, instant afterwards)

mod <- cmdstan_model("stan/uc_oganisian.stan")


## STEP 4: Naive frequentist g-computation (ignores u) _________________________

glm_res <- glm(y ~ a + l, family = binomial(link = "logit"))
summary(glm_res)

b <- coef(glm_res)   # (intercept, a, l)
naive_freq <-
  mean(l)       * (plogis(sum(b * c(1, 1, 1))) - plogis(sum(b * c(1, 0, 1)))) +
  (1 - mean(l)) * (plogis(sum(b * c(1, 1, 0))) - plogis(sum(b * c(1, 0, 0))))
naive_freq           # expect roughly -0.3: badly biased, since the truth is 0


## STEP 5: Naive Bayesian fit (xi1 = xi2 = 0, i.e. assume no unmeasured confounding)

stan_data <- list(n = n, a = a, l = l, y = y, xi1 = 0, xi2 = 0)

fit_naive <- mod$sample(data = stan_data, seed = 1, chains = 1,
                        iter_warmup = 1000, iter_sampling = 1000)

# posterior mean and 95% credible interval
# (cmdstanr's default summary gives a 90% interval, so we ask for 2.5% / 97.5%)
fit_naive$summary("causal_effect", mean, ~quantile(.x, probs = c(0.025, 0.975)))


## STEP 6: One fit at the TRUE sensitivity values (xi1 = -2, xi2 = 2) __________
## This is the "M3 with no prior error" sanity check: the 95% CrI should include 0.

stan_data_true <- list(n = n, a = a, l = l, y = y, xi1 = -2, xi2 = 2)

timing <- system.time(
  fit_true <- mod$sample(data = stan_data_true, seed = 1, chains = 1,
                         iter_warmup = 1000, iter_sampling = 1000)
)
timing["elapsed"]    # seconds for one fit: write this down, it's your first runtime estimate

fit_true$summary("causal_effect", mean, ~quantile(.x, probs = c(0.025, 0.975)))
fit_true$diagnostic_summary()   # divergences, treedepth hits, E-BFMI


## STEP 7: Sensitivity grid (refit for many xi1, xi2 guesses) __________________
## Start with grid_size = 3 (9 fits) to test. Then set it to 10 (100 fits, as in
## the paper) and rerun this step; that run can take a while (about 100 x the
## time from Step 6).

grid_size <- 3

xi1v <- seq(0, -3, length.out = grid_size)
xi2v <- seq(0,  3, length.out = grid_size)
res  <- matrix(NA, nrow = grid_size, ncol = grid_size)

for (j in 1:grid_size) {
  for (k in 1:grid_size) {
    cat("Fitting xi1 =", round(xi1v[j], 2), " xi2 =", round(xi2v[k], 2), "\n")
    
    stan_data_jk <- list(n = n, a = a, l = l, y = y, xi1 = xi1v[j], xi2 = xi2v[k])
    fit_jk <- mod$sample(data = stan_data_jk, seed = 1, chains = 1,
                         iter_warmup = 1000, iter_sampling = 1000,
                         refresh = 0, show_messages = FALSE)
    
    # keep the upper bound of the 95% credible interval
    res[j, k] <- fit_jk$summary("causal_effect", ~quantile(.x, probs = 0.975))[[2]]
  }
}

res
rownames(res) <- round(xi1v, 2)
colnames(res) <- round(xi2v, 2)
saveRDS(res, paste0("results/oganisian_grid_", grid_size, "x", grid_size, ".rds"))


## STEP 8: Plot ________________________________________________________________

rownames(res) <- round(xi1v, 2)
colnames(res) <- round(xi2v, 2)
df <- melt(res)                          # matrix -> long table: (row value, column value, result)
colnames(df) <- c("xi1", "xi2", "value")

threshold <- 0

ggplot(df, aes(x = factor(xi1), y = factor(xi2), fill = value)) +
  geom_tile() +
  geom_text(data = subset(df, value > threshold),
            aes(label = round(value, 2)), color = "black") +
  scale_fill_gradient2(low = "skyblue", mid = "white", high = "darkred",
                       midpoint = threshold) +
  theme_minimal() +
  labs(title = "Upper limit of 95% CrI for the ATE across sensitivity guesses",
       x = TeX("$\\xi_1$ (effect of U on Y)"),
       y = TeX("$\\xi_2$ (effect of U on A)"),
       fill = "Upper limit") +
  theme(axis.title = element_text(size = 16),
        axis.text  = element_text(size = 14))
