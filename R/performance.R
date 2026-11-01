#_______________________________________________________________________________
## R/performance.R
## Performance measures (the "P" in ADEMP), one row per scenario x method,
## with Monte Carlo standard errors (MCSE) as recommended by Morris et al.
#_______________________________________________________________________________

summarize_results <- function(res) {
  res |>
    dplyr::group_by(method, c, n, delta, prior_sd) |>
    dplyr::summarise(
      n_sim          = dplyr::n(),
      n_failed       = sum(!is.na(error)),
      truth          = mean(truth),
      bias           = mean(estimate - truth, na.rm = TRUE),
      bias_mcse      = sd(estimate, na.rm = TRUE) / sqrt(sum(!is.na(estimate))),
      rmse           = sqrt(mean((estimate - truth)^2, na.rm = TRUE)),
      coverage       = mean(covered, na.rm = TRUE),
      coverage_mcse  = sqrt(coverage * (1 - coverage) / sum(!is.na(covered))),
      mean_width     = mean(upper - lower, na.rm = TRUE),
      prop_rhat_bad  = mean(rhat > 1.01, na.rm = TRUE),
      prop_divergent = mean(divergences > 0, na.rm = TRUE),
      prop_low_ebfmi = mean(min_ebfmi < 0.3, na.rm = TRUE),
      mean_seconds   = mean(seconds, na.rm = TRUE),
      .groups = "drop"
    )
}