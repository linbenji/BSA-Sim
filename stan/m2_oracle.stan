// M2: oracle method. U is observed and simply included as a covariate.
// Impossible in practice; shows the best achievable performance.
// gamma_Y is estimated from the data here (it's identified because U is observed).

data {
  int<lower=1> n;
  array[n] int<lower=0, upper=1> a;
  array[n] int<lower=0, upper=1> l;
  array[n] int<lower=0, upper=1> y;
  vector[n] u;                  // the confounder, observed
  int<lower=1> K;
  vector[K] z;                  // equally weighted nodes for integrating over U ~ N(0,1)
}

transformed data {
  vector[n] av = to_vector(a);
  vector[n] lv = to_vector(l);
}

parameters {
  real beta0;
  real beta1;
  real beta2;
  real gamma_Y;
  real<lower=0, upper=1> theta;   // P(L = 1)
}

model {
  beta0   ~ normal(0, 2.5);
  beta1   ~ normal(0, 2.5);
  beta2   ~ normal(0, 2.5);
  gamma_Y ~ normal(0, 2.5);
  theta   ~ beta(2, 2);

  l ~ bernoulli(theta);
  y ~ bernoulli_logit(beta0 + beta1 * av + beta2 * lv + gamma_Y * u);
}

generated quantities {
  // g-computation: average over U (nodes z) and L (weights theta, 1 - theta)
  real psi;
  {
    vector[K] d_l1 = inv_logit(beta0 + beta1 + beta2 + gamma_Y * z) - inv_logit(beta0 + beta2 + gamma_Y * z);
    vector[K] d_l0 = inv_logit(beta0 + beta1         + gamma_Y * z) - inv_logit(beta0         + gamma_Y * z);
    psi = theta * mean(d_l1) + (1 - theta) * mean(d_l0);
  }
}
