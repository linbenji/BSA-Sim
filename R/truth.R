#_______________________________________________________________________________
## R/truth.R
## The true estimand (the "E" in ADEMP): the ATE
##   psi = E[ P(Y=1 | A=1, L, U) - P(Y=1 | A=0, L, U) ]
## averaged over L ~ Bernoulli(p_L) and U ~ Normal(0, 1)  (Oganisian eq. 4).
## Note: psi depends on beta and gamma_Y, but NOT on alpha or gamma_A.
#_______________________________________________________________________________

# Exact version: L is binary, so its integral is a two-term sum; the integral
# over U is done numerically with integrate().
# (Nothing is passed through integrate()'s "..." on purpose: an argument named
#  l = 1 would be silently partial-matched to integrate()'s "lower" argument.)
true_psi <- function(p_L, beta, gamma_Y) {
  psi_given_l <- function(lval) {
    f <- function(u) {
      (plogis(beta[1] + beta[2] + beta[3] * lval + gamma_Y * u) -
         plogis(beta[1]            + beta[3] * lval + gamma_Y * u)) * dnorm(u)
    }
    integrate(f, lower = -Inf, upper = Inf)$value
  }
  p_L * psi_given_l(1) + (1 - p_L) * psi_given_l(0)
}

# Brute-force check: simulate a huge population, compute both potential
# outcome probabilities for everyone, and average. Should match true_psi()
# to about 3 decimal places.
true_psi_mc <- function(p_L, beta, gamma_Y, n_big = 1e7) {
  L <- rbinom(n_big, 1, p_L)
  U <- rnorm(n_big)
  p1 <- plogis(beta[1] + beta[2] + beta[3] * L + gamma_Y * U)
  p0 <- plogis(beta[1]            + beta[3] * L + gamma_Y * U)
  mean(p1 - p0)
}