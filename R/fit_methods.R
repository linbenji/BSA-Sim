#_______________________________________________________________________________
## R/fit_methods.R
## Fitting the four methods (the "M" in ADEMP) and extracting the performance
## inputs we record for each fit (feeds the "P" in ADEMP).
## Requires: library(cmdstanr), library(posterior)
#_______________________________________________________________________________

# Compile all four models once per session; returns a named list.
compile_models <- function(stan_dir = "stan") {
  list(
    m1 = cmdstan_model(file.path(stan_dir, "m1_naive.stan")),
    m2 = cmdstan_model(file.path(stan_dir, "m2_oracle.stan")),
    m3 = cmdstan_model(file.path(stan_dir, "m3_fixed.stan")),
    m4 = cmdstan_model(file.path(stan_dir, "m4_prior.stan")),
    m3_marg = cmdstan_model(file.path(stan_dir, "m3_marg.stan")),   # U integrated out
    m4_marg = cmdstan_model(file.path(stan_dir, "m4_marg.stan"))    # U integrated out
  )
}

# Equally weighted nodes for averaging over U ~ N(0,1): the K quantiles at
# (1:K - 0.5)/K. Deterministic, so unlike Oganisian's random draws it adds no
# Monte Carlo noise to psi.
u_nodes <- function(K = 200) qnorm((1:K - 0.5) / K)

# Build the data list each Stan model expects.
# df:          output of simulate_data()
# guess_A/_Y:  analyst's guess for gamma_A / gamma_Y (used by m3 and m4)
# prior_sd:    analyst's uncertainty (used by m4)
make_stan_data <- function(method, df, guess_A = 0, guess_Y = 0,
                           prior_sd = 1, K = 200, z = NULL) {
  base <- list(n = nrow(df), a = df$A, l = df$L, y = df$Y)
  if (is.null(z)) z <- u_nodes(K)   # default: U ~ N(0, 1); pass z to override
  K <- length(z)
  switch(method,
         m1 = base,
         m2 = c(base, list(u = df$U, K = K, z = z)),
         m3 = ,
         m3_marg = c(base, list(gamma_A = guess_A, gamma_Y = guess_Y, K = K, z = z)),
         m4 = ,
         m4_marg = c(base, list(prior_mean_A = guess_A, prior_mean_Y = guess_Y,
                                prior_sd = prior_sd, K = K, z = z)),
         stop("unknown method: ", method)
  )
}

# Fit one method to one dataset; returns a one-row data frame.
fit_one <- function(method, models, df, guess_A = 0, guess_Y = 0, prior_sd = 1,
                    chains = 4, parallel_chains = 4,
                    iter_warmup = 1000, iter_sampling = 1000, seed = 1,
                    metric = "diag_e", adapt_delta = 0.8, K = 200, z = NULL) {
  stan_data <- make_stan_data(method, df, guess_A, guess_Y, prior_sd, K = K, z = z)
  
  fit <- models[[method]]$sample(
    data = stan_data, seed = seed,
    chains = chains, parallel_chains = parallel_chains,
    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
    metric = metric, adapt_delta = adapt_delta,
    refresh = 0, show_messages = FALSE
  )
  
  psi_mat <- posterior::extract_variable_matrix(fit$draws("psi"), "psi")   # iterations x chains
  diag    <- fit$diagnostic_summary(quiet = TRUE)
  
  data.frame(
    method      = method,
    estimate    = mean(psi_mat),
    lower       = unname(quantile(psi_mat, 0.025)),
    upper       = unname(quantile(psi_mat, 0.975)),
    rhat        = posterior::rhat(psi_mat),
    ess_bulk    = posterior::ess_bulk(psi_mat),
    divergences = sum(diag$num_divergent),
    min_ebfmi   = min(diag$ebfmi),
    leapfrog    = mean(fit$sampler_diagnostics(format = "draws_df")$n_leapfrog__),  # gradient evaluations per draw
    seconds     = fit$time()$total
  )
}