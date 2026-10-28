# BSA-Sim: Frequentist Properties of Bayesian Sensitivity Analysis
James Li, Benjamin Lin)

Simulation study of Bayesian sensitivity analysis for unmeasured confounding,
following Oganisian (2026), Example 2 (Section 3.2). 

## Status
- Repo, RStudio Project, and renv set up.
- Oganisian's Example 2 reproduced with cmdstanr (his original code uses rstan).
  - Naive analysis (xi1 = xi2 = 0): ATE -0.306 [-0.386, -0.217]; paper reports
    -0.31 [-0.39, -0.23]. True ATE is 0.
  - At the true sensitivity values (xi1 = -2, xi2 = 2): -0.062 [-0.170, 0.050],
    which covers the truth. 0 divergences.
  - ~1.6 s per fit (n = 300, 1 chain).

## Repository structure
BSA-Sim/
  BSA-Sim.Rproj     open this to start working (sets the working directory)
  renv.lock         package versions; renv/ and .Rprofile are renv's support files
  reference/        Oganisian's original code (unmodified, rstan version)
  stan/             our Stan models (.stan only; compiled binaries are gitignored)
    uc_oganisian.stan   his model, updated to current Stan array syntax
  scripts/          scripts run top to bottom
    01_replicate_oganisian.R   reproduces Example 2 in 8 steps
  R/                reusable functions (data generation, true psi, fitting) - next
  results/          small outputs; results/raw/ (simulation output) is gitignored

## First-time setup
1. Install R, RStudio, and a C++ toolchain
   (Mac: `xcode-select --install` in Terminal; Windows: Rtools matching your R version).
2. In RStudio: File > New Project > Version Control > Git, paste the repo URL.
3. In the Console:
   renv::restore()              # installs the exact package versions
   cmdstanr::install_cmdstan()  # builds Stan once per computer (~10 min)
4. Open scripts/01_replicate_oganisian.R and run it step by step.

## Name mapping (Oganisian's code -> our proposal)
xi1 = gamma_Y (U -> Y)    xi2 = gamma_A (U -> A)
gam0, gam1 = alpha_0, alpha_1 (treatment model)    theta1 = P(L = 1)

The current Stan model already gives M1 (xi1 = xi2 = 0) and M3 (xi fixed at a
guess). Still to build: M2 (U passed in as data) and M4 (priors on xi).

## Workflow
Pull before starting work; commit and push when done. Try not to edit the same
file at the same time.

## Next (Week 2)
- R/dgp.R: data-generating function for our scenarios
- R/truth.R: true psi by numerical integration (needed once the true effect is nonzero)
- stan/: M2 and M4 models
