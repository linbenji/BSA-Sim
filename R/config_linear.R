#_______________________________________________________________________________
## R/config_linear.R
## Settings for the linear-outcome arm. Kept separate from R/config.R so the
## frozen main design (v1) is untouched.
#_______________________________________________________________________________

linear <- list(
  version     = "linear_v1",
  eta         = c(0, 1, 1),    # eta0, eta1 (true ATE = 1), eta2
  sigma       = 3.5,           # outcome noise SD; chosen so that at c = 2,
  # delta = -0.5, n = 500 the bias is ~2.4 SEs,
  # similar to the logistic pilot
  K           = 200,           # normal-quantile nodes for integrals over U
  prior_draws = 4000,          # Monte Carlo draws for M4
  grid        = seq(-3, 7, by = 0.05)   # xi2 grid for the implied imbalance
)