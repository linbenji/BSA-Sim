#_______________________________________________________________________________
## R/config_extra.R
## Settings for the two extra runs. Source AFTER R/config.R: each starts from
## the frozen main design and changes only what it needs, so the main v1
## design is untouched.
#_______________________________________________________________________________

## Prior-error sweep ___________________________________________________________
## Fixed guess (M3) only, at small prior errors, strongest confounding.
## Uses the SAME datasets as the main run (seeds depend only on c, n, rep).

sweep_design <- design
sweep_design$version         <- "sweep_v1"
sweep_design$conf_levels     <- 2
sweep_design$delta_levels    <- c(-0.4, -0.3, -0.2, -0.15, -0.1, -0.05,
                                  0.05,  0.1,  0.15,  0.2,  0.3,  0.4)
sweep_design$prior_sd_levels <- numeric(0)     # no M4 in the sweep

sweep_analyses <- data.frame(method   = "m3_marg",
                             delta    = sweep_design$delta_levels,
                             prior_sd = NA_real_)

## Misspecified-U robustness scenario __________________________________________
## The hidden confounder is two groups (U = -1 or +1, mean 0, SD 1) instead of
## a bell curve, but M3 and M4 still ASSUME a bell curve. The oracle (M2) uses
## the true U distribution.

misU_design <- design
misU_design$version         <- "misU_v1"
misU_design$conf_levels     <- c(1, 2)
misU_design$delta_levels    <- c(-0.5, 0)
misU_design$prior_sd_levels <- 0.5

misU_analyses <- data.frame(
  method   = c("m1", "m2", "m3_marg", "m3_marg", "m4_marg", "m4_marg"),
  delta    = c(NA,   NA,   0,         -0.5,      0,         -0.5),
  prior_sd = c(NA,   NA,   NA,        NA,        0.5,       0.5)
)

misU_oracle_z <- rep(c(-1, 1), each = 100)   # true U distribution, for M2 only