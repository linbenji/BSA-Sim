#_______________________________________________________________________________
## scripts/10_extra_analysis.R
## Checks and results for the prior-error sweep and the misspecified-U
## scenario, plus their linear-arm versions. Run step by step.
## The linear-arm steps (4 and 7) need no MCMC and can run at any time,
## even while the background jobs are still going.
#_______________________________________________________________________________


## STEP 1: Load ________________________________________________________________

library(dplyr)
library(tidyr)
library(ggplot2)

source("R/config.R")
source("R/dgp.R")
source("R/truth.R")
source("R/design.R")
source("R/run.R")
source("R/performance.R")
source("R/progress.R")
source("R/config_extra.R")
source("R/extra_runs.R")
source("R/config_linear.R")
source("R/linear_arm.R")

summ_main <- readRDS("results/v1_summary.rds")   # from 07_check_and_analyze.R

# Interpolated prior error at which coverage first drops below `level`
crossing <- function(x, y, level = 0.90) {
  o <- order(x); x <- x[o]; y <- y[o]
  i <- which(y < level)[1]
  if (is.na(i)) return(NA_real_)          # never drops below the level
  if (i == 1) return(x[1])                # already below at the smallest error
  x[i - 1] + (y[i - 1] - level) * (x[i] - x[i - 1]) / (y[i - 1] - y[i])
}


#_______________________________________________________________________________
## PRIOR-ERROR SWEEP
#_______________________________________________________________________________

## STEP 2: Check the sweep ran correctly _______________________________________
## Expect 200 done per n, 7,200 rows, 0 errors, convergence rates near 0.

check_progress(sweep_design)
res_sw <- load_results(file.path("results", "raw", sweep_design$version))
nrow(res_sw)
sum(!is.na(res_sw$error))
c(rhat_gt_1.01  = mean(res_sw$rhat > 1.01, na.rm = TRUE),
  any_divergent = mean(res_sw$divergences > 0, na.rm = TRUE))


## STEP 3: How wrong is too wrong? _____________________________________________
## Coverage against prior error at each n, with delta = 0 taken from the main
## run (same datasets). Threshold = error where coverage drops below 90%.
## Prediction from the linear-model analysis: the threshold roughly HALVES
## each time n quadruples.

summ_sw <- summarize_results(res_sw) |>
  bind_rows(filter(summ_main, method == "m3_marg", c == 2, delta == 0)) |>
  arrange(n, delta)
saveRDS(summ_sw, "results/sweep_v1_summary.rds")

thresholds <- summ_sw |>
  mutate(side = case_when(delta < 0 ~ "guess too weak",
                          delta > 0 ~ "guess too strong",
                          TRUE      ~ "both")) |>
  group_by(n) |>
  group_modify(~ tibble(
    too_weak   = crossing(abs(.x$delta[.x$side != "guess too strong"]),
                          .x$coverage[.x$side != "guess too strong"]),
    too_strong = crossing(abs(.x$delta[.x$side != "guess too weak"]),
                          .x$coverage[.x$side != "guess too weak"]))) |>
  ungroup()
thresholds
# Ratio of thresholds between successive sample sizes (expect about 2)
thresholds |> mutate(ratio_weak = lag(too_weak) / too_weak,
                     ratio_strong = lag(too_strong) / too_strong)

ggplot(summ_sw, aes(delta, coverage, colour = factor(n))) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = 0.90, linetype = "dotted", colour = "grey50") +
  geom_errorbar(aes(ymin = pmax(0, coverage - 1.96 * coverage_mcse),
                    ymax = pmin(1, coverage + 1.96 * coverage_mcse)), width = 0.01) +
  geom_line() + geom_point() +
  scale_y_continuous(labels = scales::percent) +
  labs(x = expression("Prior error " * delta * " (negative = guess too weak)"), y = "Coverage of 95% interval",
       colour = "n", title = "Fixed guess (M3), strong confounding (c = 2)") +
  theme_minimal()
ggsave("results/figures/fig6_sweep.pdf", width = 8, height = 4.5)


## STEP 4: Linear-arm version of the sweep (minutes, no MCMC) __________________
## Same datasets, straight-line outcome. Compare its thresholds with Step 3.

res_lin_sw  <- run_linear_custom(sweep_design, linear, get_dataset,
                                 out_file = "results/linear_sweep_v1.rds")
summ_lin_main <- readRDS("results/linear_v1_summary.rds")
summ_lin_sw <- summarize_linear(res_lin_sw) |>
  filter(method == "lin_m3") |>
  bind_rows(filter(summ_lin_main, method == "lin_m3", c == 2, delta == 0)) |>
  arrange(n, delta)

summ_lin_sw |> select(n, delta, coverage, predicted_coverage) |> print(n = Inf)

summ_lin_sw |>
  group_by(n) |>
  summarise(too_weak   = crossing(abs(delta[delta <= 0]), coverage[delta <= 0]),
            too_strong = crossing(abs(delta[delta >= 0]), coverage[delta >= 0]))


#_______________________________________________________________________________
## MISSPECIFIED-U ROBUSTNESS SCENARIO
#_______________________________________________________________________________

## STEP 5: Check the run ________________________________________________________
## Expect 200 done in all 6 scenarios, 7,200 rows, 0 errors.

check_progress(misU_design)
res_mu <- load_results(file.path("results", "raw", misU_design$version))
nrow(res_mu)
sum(!is.na(res_mu$error))
c(rhat_gt_1.01  = mean(res_mu$rhat > 1.01, na.rm = TRUE),
  any_divergent = mean(res_mu$divergences > 0, na.rm = TRUE))


## STEP 6: Does a correct guess still work when U's shape is wrong? ____________
## Side by side with the main run (bell-shaped U) on the same settings.
## Sanity check: M2 (which knows U) should still be near 95%.

summ_mu <- summarize_results(res_mu)
saveRDS(summ_mu, "results/misU_v1_summary.rds")

compare_mu <- summ_mu |>
  select(method, c, n, delta, prior_sd,
         bias_twogroup = bias, coverage_twogroup = coverage, width_twogroup = mean_width) |>
  left_join(summ_main |>
              select(method, c, n, delta, prior_sd,
                     bias_bell = bias, coverage_bell = coverage, width_bell = mean_width),
            by = c("method", "c", "n", "delta", "prior_sd")) |>
  arrange(method, delta, prior_sd, c, n)
print(compare_mu, n = Inf, width = Inf)

compare_mu |>
  filter(method %in% c("m2", "m3_marg", "m4_marg")) |>
  mutate(label = case_when(method == "m2" ~ "M2 oracle",
                           method == "m3_marg" & delta == 0 ~ "M3, correct guess",
                           method == "m3_marg" ~ "M3, guess too weak",
                           delta == 0 ~ "M4 (SD 0.5), correct guess",
                           TRUE ~ "M4 (SD 0.5), guess too weak")) |>
  pivot_longer(c(coverage_twogroup, coverage_bell), names_to = "U_shape",
               values_to = "coverage", names_prefix = "coverage_") |>
  ggplot(aes(n, coverage, colour = label, linetype = U_shape)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey50") +
  geom_line() + geom_point() +
  scale_x_log10(breaks = design$n_levels) +
  scale_y_continuous(labels = scales::percent) +
  facet_wrap(~ c, labeller = label_both) +
  labs(x = "Sample size n (log scale)", y = "Coverage", colour = NULL,
       linetype = "True shape of U") +
  theme_minimal()
ggsave("results/figures/fig7_misU.pdf", width = 10, height = 4)


## STEP 7: Linear-arm version of the misspecified-U scenario (minutes) _________

res_lin_mu  <- run_linear_custom(misU_design, linear, get_dataset_misU,
                                 out_file = "results/linear_misU_v1.rds")
summ_lin_mu <- summarize_linear(res_lin_mu)
saveRDS(summ_lin_mu, "results/linear_misU_v1_summary.rds")

summ_lin_mu |>
  select(method, c, n, delta, prior_sd, bias_twogroup = bias, coverage_twogroup = coverage) |>
  left_join(summ_lin_main |>
              select(method, c, n, delta, prior_sd, bias_bell = bias, coverage_bell = coverage),
            by = c("method", "c", "n", "delta", "prior_sd")) |>
  print(n = Inf, width = Inf)

