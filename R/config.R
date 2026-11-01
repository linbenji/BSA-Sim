#_______________________________________________________________________________
## R/config.R
## Every number that defines the simulation design lives here, and only here.
## To change the design: edit a value, bump `version`, and rerun. Datasets,
## analyses, and summaries all follow automatically.
#_______________________________________________________________________________

design <- list(
  version = "v1",            # bump this whenever you change anything in this
  # file (design OR sampler settings); results are
  # saved in results/raw/<version>/
  
  # Fixed data-generating coefficients (the same in every scenario)
  p_L   = 0.5,               # P(L = 1)
  alpha = c(0, 1),           # alpha0, alpha1: treatment model
  beta  = c(1, 1, 1),        # beta0, beta1 (treatment effect), beta2: outcome model
  
  # Factor 1: true confounding strength c   ->  gamma_A = c, gamma_Y = -c
  conf_levels = c(0, 1, 2),
  
  # Factor 2: prior error delta   ->  analyst's guessed magnitude = c + delta
  #           (guess_A = c + delta, guess_Y = -(c + delta)); used by M3 and M4
  delta_levels = c(-0.5, 0, 0.5),
  
  # Factor 3: prior confidence, the SD of M4's prior on gamma_A and gamma_Y
  prior_sd_levels = c(0.25, 0.5, 1),
  
  # Factor 4: sample size
  n_levels = c(500, 2000, 8000),
  
  n_reps    = 200,           # datasets per (c, n) data scenario
  base_seed = 7200           # all dataset seeds are derived from this
)

sampler <- list(
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 1000,
  iter_sampling   = 1000,
  metric          = "dense_e",   # pilot: "dense_e" is ~4x faster for M4
  adapt_delta     = 0.99,        # Stan's default; raise (e.g. 0.95) if divergences appear
  K               = 200         # nodes for integrating over U ~ N(0, 1)
)