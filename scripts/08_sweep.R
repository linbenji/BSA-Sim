#_______________________________________________________________________________
## scripts/08_sweep.R
## Prior-error sweep: the fixed guess (M3) at 12 small prior errors, strongest
## confounding (c = 2), n = 500 / 2,000 / 8,000, 200 datasets each
## (7,200 fits). Same datasets as the main run. Resumable.
##
## Launch as RStudio background jobs with scripts/run_sweep_n500.R etc.,
## or from the Terminal with:  Rscript scripts/08_sweep.R 500
#_______________________________________________________________________________

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(dplyr)
})

source("R/config.R")
source("R/dgp.R")
source("R/truth.R")
source("R/fit_methods.R")
source("R/design.R")
source("R/run.R")
source("R/performance.R")
source("R/progress.R")
source("R/config_extra.R")
source("R/extra_runs.R")

models <- compile_models()

part <- sweep_design
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) part$n_levels <- as.numeric(args[1])
if (exists("n_part")) part$n_levels <- n_part

cat("Run:", part$version, "| sample size(s):", part$n_levels, "\n")
cat("Datasets:", nrow(data_scenarios(part)) * part$n_reps,
    "| fits per dataset:", nrow(sweep_analyses), "\n")
cat("Started:", format(Sys.time()), "\n\n")

run_custom(part, sampler, models,
           analyses  = sweep_analyses,
           data_fun  = get_dataset,
           truth_fun = function(c) true_psi(design$p_L, design$beta, gamma_Y = -c))

cat("\nFinished:", format(Sys.time()), "\n")
print(check_progress(sweep_design))