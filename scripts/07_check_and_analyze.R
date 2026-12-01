#_______________________________________________________________________________
## scripts/07_check_and_analyze.R
## After the full run: (A) check everything ran correctly, then (B) build the
## tables, figures and factor regressions for the final report.
## Run step by step (highlight + Cmd+Enter).
#_______________________________________________________________________________


## STEP 1: Load ________________________________________________________________

library(dplyr)
library(tidyr)
library(ggplot2)

source("R/config.R")
source("R/design.R")
source("R/run.R")
source("R/performance.R")
source("R/progress.R")

out_dir <- file.path("results", "raw", design$version)
dir.create(file.path("results", "figures"), recursive = TRUE, showWarnings = FALSE)


#_______________________________________________________________________________
## PART A: DID EVERYTHING RUN CORRECTLY?
#_______________________________________________________________________________

## STEP 2: Completeness ________________________________________________________
## Expect done = 200 (100%) in all 9 scenarios, 25,200 rows, and per method:
## m1 1,800 | m2 1,800 | m3_marg 5,400 | m4_marg 16,200

check_progress(design)
res <- load_results(out_dir)
nrow(res)
count(res, method)


## STEP 3: Crashed fits ________________________________________________________
## Expect 0. If not, see which, then rerun them (uncomment the block).

errs <- filter(res, !is.na(error))
nrow(errs)
count(errs, method, c, n)

# library(cmdstanr); library(posterior)
# source("R/dgp.R"); source("R/truth.R"); source("R/fit_methods.R")
# models <- compile_models()
# rerun_errors(design, sampler, models)
# res <- load_results(out_dir)


## STEP 4: Convergence _________________________________________________________
## These rates go in the report. Small rates are fine; large ones in one
## method/setting mean those numbers should be read with care.

conv <- res |>
  group_by(method, n) |>
  summarise(fits           = dplyr::n(),
            rhat_gt_1.01   = mean(rhat > 1.01, na.rm = TRUE),
            any_divergent  = mean(divergences > 0, na.rm = TRUE),
            low_ebfmi      = mean(min_ebfmi < 0.3, na.rm = TRUE),
            min_ess        = min(ess_bulk, na.rm = TRUE),
            mean_seconds   = mean(seconds, na.rm = TRUE),
            .groups = "drop")
print(conv, n = Inf)

# One-line overall rates for the report
c(rhat_gt_1.01  = mean(res$rhat > 1.01, na.rm = TRUE),
  any_divergent = mean(res$divergences > 0, na.rm = TRUE),
  low_ebfmi     = mean(res$min_ebfmi < 0.3, na.rm = TRUE))


## STEP 5: Sanity checks _______________________________________________________
## Expect: true psi 0.111 / 0.117 / 0.111 for c = 0 / 1 / 2;
## M1 bias ~ 0 and coverage ~ 95% only at c = 0;
## M2 and M3 (delta = 0) coverage within about 92-98% everywhere.

summ <- summarize_results(res)
saveRDS(summ, "results/v1_summary.rds")

distinct(summ, c, truth)

summ |>
  filter(method %in% c("m1", "m2") | (method == "m3_marg" & delta == 0)) |>
  select(method, c, n, bias, bias_mcse, coverage, coverage_mcse, mean_width) |>
  print(n = Inf)


#_______________________________________________________________________________
## PART B: RESULTS
#_______________________________________________________________________________

## STEP 6: Main tables (coverage, %) ___________________________________________

# M3 (fixed guess): rows = c and delta, columns = n
summ |>
  filter(method == "m3_marg") |>
  mutate(coverage = round(100 * coverage)) |>
  select(c, delta, n, coverage) |>
  pivot_wider(names_from = n, values_from = coverage, names_prefix = "n = ")

# M4 (full prior) with a wrong guess: coverage and width by prior SD and n
summ |>
  filter(method == "m4_marg", delta != 0) |>
  mutate(coverage = round(100 * coverage), mean_width = round(mean_width, 3)) |>
  select(c, delta, prior_sd, n, coverage, mean_width) |>
  pivot_wider(names_from = n, values_from = c(coverage, mean_width)) |>
  print(n = Inf)


## STEP 7: Figures _____________________________________________________________

label_method <- function(method, delta) {
  case_when(method == "m1"  ~ "M1 naive",
            method == "m2"  ~ "M2 oracle",
            delta < 0       ~ "M3, guess too weak",
            delta == 0      ~ "M3, correct guess",
            TRUE            ~ "M3, guess too strong")
}

m123 <- summ |>
  filter(method %in% c("m1", "m2", "m3_marg")) |>
  mutate(label = label_method(method, delta))

# Figure 1: coverage vs n (the main result)
ggplot(m123, aes(n, coverage, colour = label)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = 0.90, linetype = "dotted", colour = "grey50") +
  geom_errorbar(aes(ymin = pmax(0, coverage - 1.96 * coverage_mcse),
                    ymax = pmin(1, coverage + 1.96 * coverage_mcse)), width = 0.05) +
  geom_line() + geom_point() +
  scale_x_log10(breaks = design$n_levels) +
  scale_y_continuous(labels = scales::percent) +
  facet_wrap(~ c, labeller = label_both) +
  labs(x = "Sample size n (log scale)", y = "Coverage of 95% interval", colour = NULL) +
  theme_minimal()
ggsave("results/figures/fig1_coverage_vs_n.pdf", width = 10, height = 3.8)

# Figure 2: bias vs n (a wrong guess's bias does not shrink with n)
ggplot(m123, aes(n, bias, colour = label)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line() + geom_point() +
  scale_x_log10(breaks = design$n_levels) +
  facet_wrap(~ c, labeller = label_both) +
  labs(x = "Sample size n (log scale)", y = "Bias (risk difference)", colour = NULL) +
  theme_minimal()
ggsave("results/figures/fig2_bias_vs_n.pdf", width = 10, height = 3.8)

# Figure 3: M4 coverage and width vs prior SD (M3 = prior SD 0), wrong guesses
m34 <- summ |>
  filter(method %in% c("m3_marg", "m4_marg"), delta != 0) |>
  mutate(prior_sd = ifelse(is.na(prior_sd), 0, prior_sd),
         guess    = ifelse(delta < 0, "guess too weak", "guess too strong"))

ggplot(m34, aes(prior_sd, coverage, colour = factor(n))) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey50") +
  geom_line() + geom_point() +
  scale_y_continuous(labels = scales::percent) +
  facet_grid(guess ~ c, labeller = labeller(c = label_both)) +
  labs(x = "Prior SD (0 = fixed guess, M3)", y = "Coverage", colour = "n") +
  theme_minimal()
ggsave("results/figures/fig3_m4_coverage.pdf", width = 9, height = 5)

ggplot(m34, aes(prior_sd, mean_width, colour = factor(n))) +
  geom_line() + geom_point() +
  facet_grid(guess ~ c, labeller = labeller(c = label_both)) +
  labs(x = "Prior SD (0 = fixed guess, M3)", y = "Mean interval width", colour = "n") +
  theme_minimal()
ggsave("results/figures/fig4_m4_width.pdf", width = 9, height = 5)

# Figure 5: how well the linear-model coverage formula predicts the results
pred <- m123 |> mutate(z = abs(bias) / (mean_width / 3.92))
curve_df <- tibble(z = seq(0, max(8, pred$z), length.out = 300),
                   coverage = pnorm(1.96 - z) - pnorm(-1.96 - z))
ggplot() +
  geom_line(data = curve_df, aes(z, coverage)) +
  geom_point(data = pred, aes(z, coverage, colour = label, shape = factor(n)), size = 2.5) +
  geom_hline(yintercept = 0.90, linetype = "dotted", colour = "grey50") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Standardized bias |bias| / SE", y = "Coverage",
       colour = NULL, shape = "n",
       title = "Line: linear-model prediction   Points: simulation") +
  theme_minimal()
ggsave("results/figures/fig5_linear_prediction.pdf", width = 8, height = 4.5)


## STEP 8: Factor regressions: which design factors matter? ____________________
## Deviance tables rank the factors (like an ANOVA). "Fitted probabilities
## 0 or 1" warnings are expected where coverage is 0% or 100%.

fit_m3 <- glm(covered ~ factor(c) + factor(delta) + factor(n), family = binomial,
              data = filter(res, method == "m3_marg"))
anova(fit_m3, test = "Chisq")

fit_m4 <- glm(covered ~ factor(c) + factor(delta) + factor(n) + factor(prior_sd),
              family = binomial, data = filter(res, method == "m4_marg"))
anova(fit_m4, test = "Chisq")

# Bias as the outcome (linear regression)
anova(lm(I(estimate - truth) ~ factor(c) + factor(delta) + factor(n),
         data = filter(res, method == "m3_marg")))


## STEP 9: Compare with the linear arm (if you ran scripts/06_linear_arm.R) ____

if (file.exists("results/linear_v1.rds")) {
  source("R/config_linear.R")
  source("R/linear_arm.R")
  summ_lin <- summarize_linear(readRDS("results/linear_v1.rds"))
  
  key <- c(m1 = "lin_m1", m2 = "lin_m2", m3_marg = "lin_m3", m4_marg = "lin_m4")
  both <- summ |>
    mutate(method_lin = unname(key[method])) |>
    select(method, method_lin, c, n, delta, prior_sd,
           coverage_logistic = coverage, bias_logistic = bias) |>
    left_join(summ_lin |>
                select(method_lin = method, c, n, delta, prior_sd,
                       coverage_linear = coverage, bias_linear = bias,
                       predicted_linear = predicted_coverage),
              by = c("method_lin", "c", "n", "delta", "prior_sd"))
  
  # Coverage side by side for the fixed guess
  both |>
    filter(method == "m3_marg") |>
    select(c, delta, n, coverage_logistic, coverage_linear, predicted_linear) |>
    print(n = Inf)
  
  # Partial-identification test: does M4's bias shrink as the prior widens?
  # Expect: yes in the logistic arm, no in the linear arm.
  both |>
    filter(method == "m4_marg", c == 2, n == 8000, delta != 0) |>
    select(delta, prior_sd, bias_logistic, bias_linear) |>
    print(n = Inf)
  
  saveRDS(both, "results/logistic_vs_linear.rds")
}

