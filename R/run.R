#_______________________________________________________________________________
## R/run.R
## Runs the simulation. Each dataset's results are saved to their own file, so
## a run can be stopped at any time (or crash) and simply restarted: datasets
## that already have a file are skipped.
#_______________________________________________________________________________

# Run every analysis in the grid on one dataset; save and return the results.
run_dataset <- function(c, n, rep, design, sampler, models, out_dir,
                        seed_offset = 0) {   # seed_offset > 0 only when rerunning a crashed dataset
  file <- file.path(out_dir, sprintf("c%s_n%d_rep%03d.rds", c, n, rep))
  if (file.exists(file)) return(invisible(readRDS(file)))   # already done
  
  df       <- get_dataset(design, c, n, rep)
  psi_true <- true_psi(design$p_L, design$beta, gamma_Y = -c)
  grid     <- analysis_grid(design)
  seed     <- dataset_seed(design, c, n, rep) %% 1e8 + seed_offset
  
  rows <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    g     <- grid[i, ]
    guess <- if (is.na(g$delta)) 0 else c + g$delta
    
    rows[[i]] <- tryCatch(
      fit_one(g$method, models, df,
              guess_A  = guess,
              guess_Y  = -guess,
              prior_sd = if (is.na(g$prior_sd)) 1 else g$prior_sd,
              chains = sampler$chains, parallel_chains = sampler$parallel_chains,
              iter_warmup = sampler$iter_warmup, iter_sampling = sampler$iter_sampling,
              metric = sampler$metric, adapt_delta = sampler$adapt_delta,
              K = sampler$K, seed = seed + i),
      # a fit that errors is recorded, not fatal (failure rate is a result)
      error = function(e) data.frame(method = g$method, error = conditionMessage(e))
    )
    rows[[i]]$delta    <- g$delta
    rows[[i]]$prior_sd <- g$prior_sd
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

# Run every (c, n, rep) in the design.
run_design <- function(design, sampler, models,
                       out_dir = file.path("results", "raw", design$version)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(design = design, sampler = sampler),       # record the settings,
          file.path(out_dir, sprintf("_settings_n%s.rds",  # one file per session part
                                     paste(design$n_levels, collapse = "-"))))
  
  scen  <- data_scenarios(design)
  total <- nrow(scen) * design$n_reps
  done  <- 0
  for (s in seq_len(nrow(scen))) {
    for (r in seq_len(design$n_reps)) {
      t0 <- Sys.time()
      run_dataset(scen$c[s], scen$n[s], r, design, sampler, models, out_dir)
      done <- done + 1
      cat(sprintf("[%d/%d] c = %s, n = %d, rep %d  (%.0f s)\n", done, total,
                  scen$c[s], scen$n[s], r,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  invisible(out_dir)
}

# Read every saved dataset result in a folder into one data frame.
load_results <- function(out_dir) {
  files <- list.files(out_dir, pattern = "^c.*\\.rds$", full.names = TRUE)
  dplyr::bind_rows(lapply(files, readRDS))
}