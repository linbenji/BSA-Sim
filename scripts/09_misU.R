#_______________________________________________________________________________
## scripts/09_misU.R
## Robustness scenario: the hidden confounder U is two groups (-1 or +1)
## instead of a bell curve, while M3 and M4 still assume a bell curve.
## c = 1 and 2, n = 500 / 2,000 / 8,000, 200 datasets each, 6 analyses per
## dataset (M1, M2, M3 and M4 at the correct guess and a guess 0.5 too weak).
## Resumable.
##
## Launch as RStudio background jobs with scripts/run_misU_n500.R etc.,
## or from the Terminal with:  Rscript scripts/09_misU.R 500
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

part <- misU_design
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) part$n_levels <- as.numeric(args[1])
if (exists("n_part")) part$n_levels <- n_part

cat("Run:", part$version, "| sample size(s):", part$n_levels, "\n")
cat("Datasets:", nrow(data_scenarios(part)) * part$n_reps,
    "| fits per dataset:", nrow(misU_analyses), "\n")
cat("Started:", format(Sys.time()), "\n\n")

run_custom(part, sampler, models,
           analyses  = misU_analyses,
           data_fun  = get_dataset_misU,
           truth_fun = function(c) true_psi_binU(design$p_L, design$beta, gamma_Y = -c),
           oracle_z  = misU_oracle_z)

cat("\nFinished:", format(Sys.time()), "\n")
print(check_progress(misU_design))