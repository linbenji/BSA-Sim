#_______________________________________________________________________________
## scripts/05_full_run.R
## Full simulation: 1,800 datasets x 14 analyses = 25,200 fits.
## Results go to results/raw/v1/ (one file per dataset; resumable).
##
## Run from the Terminal, one sample size per session, e.g.
##   caffeinate -i Rscript scripts/05_full_run.R 500  > logs/run_n500.log  2>&1
##   caffeinate -i Rscript scripts/05_full_run.R 2000 > logs/run_n2000.log 2>&1
##   caffeinate -i Rscript scripts/05_full_run.R 8000 > logs/run_n8000.log 2>&1
## With no argument it runs every sample size in one session.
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

models <- compile_models()

# Which sample size(s) this session runs
args <- commandArgs(trailingOnly = TRUE)
part <- design
if (length(args) > 0) part$n_levels <- as.numeric(args[1])
if (exists("n_part")) part$n_levels <- n_part   # set by scripts/run_n*.R (RStudio background jobs)

cat("Design version:", design$version, "\n")
cat("Sample size(s) in this session:", part$n_levels, "\n")
cat("Datasets in this session:", nrow(data_scenarios(part)) * part$n_reps, "\n")
cat("Started:", format(Sys.time()), "\n\n")

# part keeps design$version, so every session writes to the same folder and
# each dataset's seed is identical to what a single session would use.
run_design(part, sampler, models)

cat("\nFinished:", format(Sys.time()), "\n")
print(check_progress(design))