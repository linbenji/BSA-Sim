#_______________________________________________________________________________
## R/linear_arm.R
## Linear-outcome arm of the simulation. Each dataset reuses the SAME L, U, A
## as the main study (same seeds) and adds a continuous outcome
##   Ylin = eta0 + eta1*A + eta2*L - c*U + noise,
## so the true ATE is exactly eta1 and every method is a linear regression
## plus an omitted-variable-bias (OVB) correction:
##   M1  lm(Ylin ~ A + L)                       (omits U)
##   M2  lm(Ylin ~ A + L + U)                   (oracle)
##   M3  M1 estimate - (guessed xi1) * (implied imbalance delta)
##   M4  same correction averaged over a N(guess, s^2) prior on xi1, xi2
## With flat priors on the regression coefficients, these are the large-sample
## Bayesian posteriors; M4 is a probabilistic bias analysis.
#_______________________________________________________________________________

# Continuous outcome for a dataset from get_dataset(). Uses its own seed, so
# the main study's datasets are unchanged.
add_linear_outcome <- function(df, cc, lin, seed) {
  set.seed(seed)
  df$Ylin <- lin$eta[1] + lin$eta[2] * df$A + lin$eta[3] * df$L - cc * df$U +
    rnorm(nrow(df), 0, lin$sigma)
  df
}

# Imbalance in U between treated and untreated implied by a guessed U -> A
# effect xi2, given the observed treatment rates P(A = 1 | L = l). This is
# the coefficient on A from regressing U on A and L (the delta in the OVB
# formula), computed under the logistic treatment model with U ~ N(0, 1).
implied_delta <- function(xi2, p_obs, p_L, z) {
  if (abs(xi2) < 1e-8) return(0)
  num <- 0
  den <- 0
  for (l in 1:2) {
    pl <- p_obs[l]
    g  <- uniroot(function(g) mean(plogis(g + xi2 * z)) - pl, c(-40, 40))$root
    p  <- plogis(g + xi2 * z)
    d  <- mean(z * p) / mean(p) - mean(z * (1 - p)) / mean(1 - p)   # E[U|A=1] - E[U|A=0]
    w  <- c(1 - p_L, p_L)[l] * pl * (1 - pl)                         # FWL weight
    num <- num + w * d
    den <- den + w
  }
  num / den
}

# All 14 linear-arm analyses on one dataset (must contain Ylin).
fit_linear_methods <- function(df, cc, design, lin) {
  z     <- qnorm((1:lin$K - 0.5) / lin$K)
  p_L   <- mean(df$L)
  p_obs <- c(mean(df$A[df$L == 0]), mean(df$A[df$L == 1]))
  
  naive  <- unname(summary(lm(Ylin ~ A + L,     data = df))$coefficients["A", 1:2])
  oracle <- unname(summary(lm(Ylin ~ A + L + U, data = df))$coefficients["A", 1:2])
  b1  <- naive[1]
  se1 <- naive[2]
  
  # implied delta on a grid of xi2 values, interpolated for prior draws
  dgrid    <- vapply(lin$grid, implied_delta, numeric(1), p_obs = p_obs, p_L = p_L, z = z)
  delta_at <- function(x) approx(lin$grid, dgrid, xout = x, rule = 2)$y
  
  row <- function(method, est, lo, hi, delta = NA_real_, prior_sd = NA_real_) {
    data.frame(method = method, delta = delta, prior_sd = prior_sd,
               estimate = est, lower = lo, upper = hi)
  }
  
  out <- list(
    row("lin_m1", b1, b1 - 1.96 * se1, b1 + 1.96 * se1),
    row("lin_m2", oracle[1], oracle[1] - 1.96 * oracle[2], oracle[1] + 1.96 * oracle[2])
  )
  for (d in design$delta_levels) {
    g   <- cc + d                       # guessed strength: xi2 = g, xi1 = -g
    est <- b1 + g * delta_at(g)         # = b1 - (guessed xi1) * delta
    out[[length(out) + 1]] <- row("lin_m3", est, est - 1.96 * se1, est + 1.96 * se1, d)
    for (s in design$prior_sd_levels) {
      xi1   <- rnorm(lin$prior_draws, -g, s)
      xi2   <- rnorm(lin$prior_draws,  g, s)
      draws <- b1 + se1 * rnorm(lin$prior_draws) - xi1 * delta_at(xi2)
      out[[length(out) + 1]] <- row("lin_m4", mean(draws),
                                    unname(quantile(draws, 0.025)),
                                    unname(quantile(draws, 0.975)), d, s)
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

# Run the linear arm on every dataset of the design (fast: no MCMC).
run_linear_arm <- function(design, lin,
                           out_file = file.path("results", paste0(lin$version, ".rds"))) {
  scen <- data_scenarios(design)
  rows <- vector("list", nrow(scen) * design$n_reps)
  k <- 0
  for (s in seq_len(nrow(scen))) {
    cc <- scen$c[s]
    n  <- scen$n[s]
    for (r in seq_len(design$n_reps)) {
      df  <- get_dataset(design, cc, n, r)
      df  <- add_linear_outcome(df, cc, lin, seed = dataset_seed(design, cc, n, r) %% 1e8 + 7)
      res <- fit_linear_methods(df, cc, design, lin)
      res$c   <- cc
      res$n   <- n
      res$rep <- r
      k <- k + 1
      rows[[k]] <- res
    }
    cat(sprintf("linear arm: c = %s, n = %d done\n", cc, n))
  }
  res <- do.call(rbind, rows)
  res$truth   <- lin$eta[2]
  res$covered <- res$lower <= res$truth & res$truth <= res$upper
  saveRDS(res, out_file)
  invisible(res)
}

# Performance summary, plus the coverage the OVB formula predicts from each
# cell's bias and standard error (for M1-M3, whose intervals are +-1.96 SE).
summarize_linear <- function(res) {
  res |>
    dplyr::group_by(method, c, n, delta, prior_sd) |>
    dplyr::summarise(
      n_sim         = dplyr::n(),
      bias          = mean(estimate - truth),
      bias_mcse     = sd(estimate) / sqrt(dplyr::n()),
      coverage      = mean(covered),
      coverage_mcse = sqrt(coverage * (1 - coverage) / dplyr::n()),
      mean_width    = mean(upper - lower),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      predicted_coverage = ifelse(method == "lin_m4", NA,
                                  pnorm(1.96 - bias / (mean_width / 3.92)) - pnorm(-1.96 - bias / (mean_width / 3.92)))
    )
}