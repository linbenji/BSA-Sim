#_______________________________________________________________________________
## scripts/04_pilot.R
## Week 3 pilot: run the most demanding scenarios on a few datasets to check
## convergence, runtime, and whether the chosen levels are sensible, BEFORE
## committing to the full run. Run step by step.
#_______________________________________________________________________________


## STEP 1: Load everything ______________________________________________________

library(cmdstanr)
library(posterior)
library(dplyr)

source("R/config.R")       # design and sampler settings
source("R/dgp.R")
source("R/truth.R")
source("R/fit_methods.R")
source("R/design.R")
source("R/run.R")
source("R/performance.R")

models <- compile_models()


## STEP 2: Look at the full design _____________________________________________

data_scenarios(design)                      # 9 (c, n) data scenarios
analysis_grid(design)                       # 14 analyses per dataset
nrow(data_scenarios(design)) * design$n_reps   # total datasets in the full run


## STEP 3: Define the pilot as a smaller copy of the design ____________________
## Only the strongest confounding, at the smallest and largest n.
## Start with n_reps = 2 as a quick test (a few minutes). Then change it to 20
## and rerun Step 4: finished datasets are skipped, so nothing is redone.

pilot <- design
pilot$version     <- "pilot_v2"
pilot$conf_levels <- 2
pilot$n_levels    <- c(500, 8000)
pilot$n_reps      <- 20


## STEP 4: Run the pilot ________________________________________________________
## Prints one line per dataset with its runtime. You can stop it any time
## (red stop sign in the Console) and rerun this step to continue.

pilot_dir <- run_design(pilot, sampler, models)


## STEP 5: Summarize ____________________________________________________________

res  <- load_results(pilot_dir)
summ <- summarize_results(res)
print(summ, n = Inf, width = Inf)
saveRDS(summ, "results/pilot_summary.rds")

# Any fits that errored?
res |> filter(!is.na(error)) |> select(method, c, n, rep, delta, prior_sd, error)

# Convergence at a glance, by method and n
res |>
  group_by(method, n) |>
  summarise(worst_rhat   = max(rhat, na.rm = TRUE),
            min_ess      = min(ess_bulk, na.rm = TRUE),
            any_divergent = sum(divergences > 0, na.rm = TRUE),
            low_ebfmi    = sum(min_ebfmi < 0.3, na.rm = TRUE),
            mean_seconds = mean(seconds, na.rm = TRUE),
            .groups = "drop")


## STEP 6: Does the dense metric help? __________________________________________
## M4 at n = 8000 is the slowest fit. Compare both metrics on 3 datasets.
## If dense_e gives similar estimates and ESS in less time, set
## metric = "dense_e" in R/config.R.

metric_check <- bind_rows(lapply(1:3, function(r) {
  df <- get_dataset(pilot, c = 2, n = 8000, rep = r)
  bind_rows(
    cbind(metric = "diag_e",  fit_one("m4_marg", models, df, guess_A = 2.5, guess_Y = -2.5,
                                      prior_sd = 0.5, metric = "diag_e")),
    cbind(metric = "dense_e", fit_one("m4_marg", models, df, guess_A = 2.5, guess_Y = -2.5,
                                      prior_sd = 0.5, metric = "dense_e"))
  )
}))
print(metric_check, digits = 3)


## STEP 7: Estimate the full run's runtime _____________________________________
## Average seconds per dataset at each n, times the number of datasets.

per_dataset <- res |>
  group_by(n, rep) |>
  summarise(seconds = sum(seconds, na.rm = TRUE), .groups = "drop") |>
  group_by(n) |>
  summarise(mean_seconds_per_dataset = mean(seconds))
per_dataset
# Full run has length(design$conf_levels) * design$n_reps datasets at each n.
# n = 2000 isn't in the pilot; it should fall between the two.