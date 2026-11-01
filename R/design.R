#_______________________________________________________________________________
## R/design.R
## Turns the config into concrete work: which datasets to simulate, and which
## analyses to run on each one. Nothing here contains design numbers.
#_______________________________________________________________________________

# Data scenarios: one row per (c, n). The simulated data depend only on these,
# so every analysis of a given (c, n, rep) uses the SAME dataset
# (common random numbers).
data_scenarios <- function(design) {
  expand.grid(c = design$conf_levels, n = design$n_levels)
}

# Analyses run on every dataset: one row per (method, delta, prior_sd).
# M1 and M2 don't use a guess; M3 varies delta; M4 varies delta and prior_sd.
analysis_grid <- function(design) {
  rbind(
    data.frame(method = "m1", delta = NA_real_, prior_sd = NA_real_),
    data.frame(method = "m2", delta = NA_real_, prior_sd = NA_real_),
    data.frame(method = "m3_marg", delta = design$delta_levels, prior_sd = NA_real_),
    expand.grid(method = "m4_marg", delta = design$delta_levels,
                prior_sd = design$prior_sd_levels, stringsAsFactors = FALSE)
  )
}

# A reproducible seed for each dataset, computed from its (c, n, rep) values
# rather than its position in the grid, so adding or removing a level later
# never changes the other datasets.
dataset_seed <- function(design, c, n, rep) {
  key  <- sprintf("%s|%s|%s|%s", design$base_seed, c, n, rep)
  hash <- 0
  for (code in utf8ToInt(key)) hash <- (hash * 131 + code) %% 2147483647
  as.integer(hash)
}

# Regenerate any dataset exactly, e.g. to re-examine one fit later.
get_dataset <- function(design, c, n, rep) {
  set.seed(dataset_seed(design, c, n, rep))
  simulate_data(n, p_L = design$p_L, alpha = design$alpha, beta = design$beta,
                gamma_A = c, gamma_Y = -c)
}