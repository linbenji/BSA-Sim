#_______________________________________________________________________________
## R/progress.R
## Helpers for monitoring the full run and rerunning crashed datasets.
#_______________________________________________________________________________

# How many datasets are finished in each (c, n) scenario?
check_progress <- function(design,
                           out_dir = file.path("results", "raw", design$version)) {
  files <- list.files(out_dir, pattern = "^c.*\\.rds$")
  scen  <- data_scenarios(design)
  scen$done <- vapply(seq_len(nrow(scen)), function(i)
    sum(startsWith(files, sprintf("c%s_n%d_", scen$c[i], scen$n[i]))), numeric(1))
  scen$total <- design$n_reps
  scen$pct   <- round(100 * scen$done / scen$total)
  scen
}

# Rerun datasets where any fit errored (crashed). The dataset itself is
# identical; only the Stan seed changes. Divergences or high R-hat are NOT
# rerun: they are results, reported as convergence rates.
rerun_errors <- function(design, sampler, models,
                         out_dir = file.path("results", "raw", design$version)) {
  res <- load_results(out_dir)
  bad <- unique(res[!is.na(res$error), c("c", "n", "rep")])
  if (nrow(bad) == 0) { message("No crashed fits."); return(invisible(bad)) }
  for (i in seq_len(nrow(bad))) {
    file <- file.path(out_dir, sprintf("c%s_n%d_rep%03d.rds", bad$c[i], bad$n[i], bad$rep[i]))
    file.remove(file)
    run_dataset(bad$c[i], bad$n[i], bad$rep[i], design, sampler, models, out_dir,
                seed_offset = 1000)
  }
  message(nrow(bad), " dataset(s) rerun with a new Stan seed.")
  invisible(bad)
}