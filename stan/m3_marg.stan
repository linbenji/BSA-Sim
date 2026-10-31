// M3 (marginalized): same statistical model as m3_fixed.stan, but U is
// integrated out numerically instead of sampled as n latent parameters.
//
// Each person's likelihood is  p(a, y | l) = integral of p(a | l, u) p(y | a, l, u) phi(u) du.
// Since L, A, Y are all binary, there are only 8 distinct (l, a, y) cells, so we
// compute that integral once per cell (averaging over K normal-quantile nodes z)
// and multiply its log by the number of people in the cell.
// Result: 6 parameters instead of n + 6, and runtime no longer grows with n.

data {
  int<lower=1> n;
  array[n] int<lower=0, upper=1> a;
  array[n] int<lower=0, upper=1> l;
  array[n] int<lower=0, upper=1> y;
  real gamma_A;                 // guessed effect of U on A
  real gamma_Y;                 // guessed effect of U on Y
  int<lower=1> K;
  vector[K] z;                  // equally weighted nodes for U ~ N(0,1)
}

transformed data {
  array[2, 2, 2] int cnt = rep_array(0, 2, 2, 2);   // cnt[l+1, a+1, y+1]
  for (i in 1:n) {
    cnt[l[i] + 1, a[i] + 1, y[i] + 1] += 1;
  }
}

parameters {
  real alpha0;
  real alpha1;
  real beta0;
  real beta1;
  real beta2;
  real<lower=0, upper=1> theta;   // P(L = 1)
}

model {
  alpha0 ~ normal(0, 2.5);
  alpha1 ~ normal(0, 2.5);
  beta0  ~ normal(0, 2.5);
  beta1  ~ normal(0, 2.5);
  beta2  ~ normal(0, 2.5);
  theta  ~ beta(2, 2);

  l ~ bernoulli(theta);

  for (li in 0:1) {
    for (ai in 0:1) {
      for (yi in 0:1) {
        if (cnt[li + 1, ai + 1, yi + 1] > 0) {
          vector[K] eta_A = alpha0 + alpha1 * li + gamma_A * z;
          vector[K] eta_Y = beta0 + beta1 * ai + beta2 * li + gamma_Y * z;
          // log p(a | l, u) + log p(y | a, l, u) at each node
          vector[K] lp = ai * eta_A - log1p_exp(eta_A) + yi * eta_Y - log1p_exp(eta_Y);
          // log of the average over nodes = log of the integral over U
          target += cnt[li + 1, ai + 1, yi + 1] * (log_sum_exp(lp) - log(K));
        }
      }
    }
  }
}

generated quantities {
  real psi;
  {
    vector[K] d_l1 = inv_logit(beta0 + beta1 + beta2 + gamma_Y * z) - inv_logit(beta0 + beta2 + gamma_Y * z);
    vector[K] d_l0 = inv_logit(beta0 + beta1         + gamma_Y * z) - inv_logit(beta0         + gamma_Y * z);
    psi = theta * mean(d_l1) + (1 - theta) * mean(d_l0);
  }
}
