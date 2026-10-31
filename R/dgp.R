#_______________________________________________________________________________
## R/dgp.R
## Data-generating process (the "D" in ADEMP). Same structure as Oganisian's
## Example 2, written with our proposal's notation:
##   L ~ Bernoulli(p_L)
##   U ~ Normal(0, 1), independent of L
##   A ~ Bernoulli(expit(alpha0 + alpha1*L + gamma_A*U))
##   Y ~ Bernoulli(expit(beta0 + beta1*A + beta2*L + gamma_Y*U))
#_______________________________________________________________________________

# n:       sample size
# p_L:     P(L = 1)
# alpha:   c(alpha0, alpha1), treatment model
# beta:    c(beta0, beta1, beta2), outcome model (beta1 = effect of A)
# gamma_A: effect of U on treatment (Oganisian's xi2)
# gamma_Y: effect of U on outcome   (Oganisian's xi1)
#
# Returns a data frame with L, U, A, Y. U is kept so the oracle method (M2) can
# use it; the other methods never see it.

simulate_data <- function(n, p_L, alpha, beta, gamma_A, gamma_Y) {
  L <- rbinom(n, 1, p_L)
  U <- rnorm(n, 0, 1)
  A <- rbinom(n, 1, plogis(alpha[1] + alpha[2] * L + gamma_A * U))
  Y <- rbinom(n, 1, plogis(beta[1] + beta[2] * A + beta[3] * L + gamma_Y * U))
  data.frame(L = L, U = U, A = A, Y = Y)
}