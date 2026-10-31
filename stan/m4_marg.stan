// M4 (marginalized): same statistical model as m4_prior.stan, but U is
// integrated out numerically instead of sampled as n latent parameters.
// See m3_marg.stan for how the integral works. gamma_A and gamma_Y are
// parameters with Normal priors centered at the analyst's guess.

data {
  int<lower=1> n;
  array[n] int<lower=0, upper=1> a;
  array[n] int<lower=0, upper=1> l;
  array[n] int<lower=0, upper=1> y;
  real prior_mean_A;
  real prior_mean_Y;
  real<lower=0> prior_sd;
  int<lower=1> K;
  vector[K] z;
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
  real gamma_A;
  real gamma_Y;
  real<lower=0, upper=1> theta;
}

model {
  alpha0  ~ normal(0, 2.5);
  alpha1  ~ normal(0, 2.5);
  beta0   ~ normal(0, 2.5);
  beta1   ~ normal(0, 2.5);
  beta2   ~ normal(0, 2.5);
  gamma_A ~ normal(prior_mean_A, prior_sd);
  gamma_Y ~ normal(prior_mean_Y, prior_sd);
  theta   ~ beta(2, 2);

  l ~ bernoulli(theta);

  for (li in 0:1) {
    for (ai in 0:1) {
      for (yi in 0:1) {
        if (cnt[li + 1, ai + 1, yi + 1] > 0) {
          vector[K] eta_A = alpha0 + alpha1 * li + gamma_A * z;
          vector[K] eta_Y = beta0 + beta1 * ai + beta2 * li + gamma_Y * z;
          vector[K] lp = ai * eta_A - log1p_exp(eta_A) + yi * eta_Y - log1p_exp(eta_Y);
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
