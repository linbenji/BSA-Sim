#_______________________________________________________________________________
## R/extra_runs.R
## A general, resumable runner for runs with their own list of analyses
## (the prior-error sweep and the misspecified-U scenario), plus the
## misspecified-U data generator and true ATE.
## Requires R/dgp.R, R/truth.R, R/fit_methods.R, R/design.R, R/run.R.
#_______________________________________________________________________________

## Misspecified U: two groups instead of a bell curve __________________________

# Same structure as simulate_data(), but U = -1 or +1 with probability 1/2
# (mean 0, SD 1, so U's strength means the same thing as in the main study).
get_dataset_misU <- function(design, c, n, rep) {
  set.seed(dataset_seed(design, c, n, rep) %% 1e8 + 11)   # its own random stream
  L <- rbinom(n, 1, design$p_L)
  U <- sample(c(-1, 1), n, replace = TRUE)
  A <- rbinom(n, 1, plogis(design$alpha[1] + design$alpha[2] * L + c * U))
  Y <- rbinom(n, 1, plogis(design$beta[1] + design$beta[2] * A + design$beta[3] * L - c * U))
  data.frame(L = L, U = U, A = A, Y = Y)
}

# True ATE when U is -1 or +1 with probability 1/2 (an exact average, no integral)
true_psi_binU <- function(p_L, beta, gamma_Y) {
  diff_l <- function(l) {
    mean(plogis(beta[1] + beta[2] + beta[3] * l + gamma_Y * c(-1, 1)) -
           plogis(beta[1]            + beta[3] * l + gamma_Y * c(-1, 1)))
  }
  p_L * diff_l(1) + (1 - p_L) * diff_l(0)
}


## General runner ______________________________________________________________

# Run a given list of analyses on one dataset; save and return the results.
# analyses: data frame with columns method, delta, prior_sd
# data_fun: function(design, c, n, rep) returning a dataset
# truth_fun: function(c) returning the true ATE
# oracle_z: optional integration nodes for M2 (the true U distribution)
run_custom_dataset <- function(c, n, rep, design, sampler, models, out_dir,
                               analyses, data_fun, truth_fun, oracle_z = NULL) {
  file <- file.path(out_dir, sprintf("c%s_n%d_rep%03d.rds", c, n, rep))
  if (file.exists(file)) return(invisible(readRDS(file)))   # already done
  
  df       <- data_fun(design, c, n, rep)
  psi_true <- truth_fun(c)
  seed     <- dataset_seed(design, c, n, rep) %% 1e8 + 500
  
  rows <- vector("list", nrow(analyses))
  for (i in seq_len(nrow(analyses))) {
    a     <- analyses[i, ]
    guess <- if (is.na(a$delta)) 0 else c + a$delta
    z     <- if (a$method == "m2") oracle_z else NULL
    
    rows[[i]] <- tryCatch(
      fit_one(a$method, models, df,
              guess_A  = guess,
              guess_Y  = -guess,
              prior_sd = if (is.na(a$prior_sd)) 1 else a$prior_sd,
              chains = sampler$chains, parallel_chains = sampler$parallel_chains,
              iter_warmup = sampler$iter_warmup, iter_sampling = sampler$iter_sampling,
              metric = sampler$metric, adapt_delta = sampler$adapt_delta,
              K = sampler$K, z = z, seed = seed + i),
      error = function(e) data.frame(method = a$method, error = conditionMessage(e))
    )
    rows[[i]]$delta    <- a$delta
    rows[[i]]$prior_sd <- a$prior_sd
  }
  
  res <- dplyr::bind_rows(rows)
  if (!"error" %in% names(res)) res$error <- NA_character_
  res$c       <- c
  res$n       <- n
  res$rep     <- rep
  res$truth   <- psi_true
  res$covered <- res$lower <= psi_true & psi_true <= res$upper
  saveRDS(res, file)
  invisible(res)
}

# Run every (c, n, rep) in the design with the given analyses.
run_custom <- function(design, sampler, models, analyses, data_fun, truth_fun,
                       oracle_z = NULL,
                       out_dir = file.path("results", "raw", design$version)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(design = design, sampler = sampler, analyses = analyses),
          file.path(out_dir, sprintf("_settings_n%s.rds", paste(design$n_levels, collapse = "-"))))
  
  scen  <- data_scenarios(design)
  total <- nrow(scen) * design$n_reps
  done  <- 0
  for (s in seq_len(nrow(scen))) {
    for (r in seq_len(design$n_reps)) {
      t0 <- Sys.time()
      run_custom_dataset(scen$c[s], scen$n[s], r, design, sampler, models, out_dir,
                         analyses, data_fun, truth_fun, oracle_z)
      done <- done + 1
      cat(sprintf("[%d/%d] c = %s, n = %d, rep %d  (%.0f s)\n", done, total,
                  scen$c[s], scen$n[s], r,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  invisible(out_dir)
}


## Linear-arm versions (no MCMC; minutes) ______________________________________

# Same as run_linear_arm() but for any data generator (e.g. get_dataset_misU).
# Uses design$delta_levels and design$prior_sd_levels for M3 and M4.
run_linear_custom <- function(design, lin, data_fun, out_file) {
  scen <- data_scenarios(design)
  rows <- vector("list", nrow(scen) * design$n_reps)
  k <- 0
  for (s in seq_len(nrow(scen))) {
    cc <- scen$c[s]
    n  <- scen$n[s]
    for (r in seq_len(design$n_reps)) {
      df  <- data_fun(design, cc, n, r)
      df  <- add_linear_outcome(df, cc, lin, seed = dataset_seed(design, cc, n, r) %% 1e8 + 7)
      res <- fit_linear_methods(df, cc, design, lin)
      res$c   <- cc
      res$n   <- n
      res$rep <- r
      k <- k + 1
      rows[[k]] <- res
    }
    cat(sprintf("linear: c = %s, n = %d done\n", cc, n))
  }
  res <- do.call(rbind, rows)
  res$truth   <- lin$eta[2]
  res$covered <- res$lower <= res$truth & res$truth <= res$upper
  saveRDS(res, out_file)
  invisible(res)
}