// M3: fixed-guess method (Oganisian's main approach in Example 2).
// U is unobserved: each person's u[i] is a latent parameter. The sensitivity
// parameters gamma_A and gamma_Y are fixed at the analyst's guess (data).
// With gamma_A = gamma_Y = 0 this reduces to the naive analysis.

data {
  int<lower=1> n;
  array[n] int<lower=0, upper=1> a;
  array[n] int<lower=0, upper=1> l;
  array[n] int<lower=0, upper=1> y;
  real gamma_A;                 // guessed effect of U on A (Oganisian's xi2)
  real gamma_Y;                 // guessed effect of U on Y (Oganisian's xi1)
  int<lower=1> K;
  vector[K] z;                  // equally weighted nodes for integrating over U ~ N(0,1)
}

transformed data {
  vector[n] av = to_vector(a);
  vector[n] lv = to_vector(l);
}

parameters {
  real alpha0;
  real alpha1;
  real beta0;
  real beta1;
  real beta2;
  vector[n] u;                  // latent confounder, one per person
  real<lower=0, upper=1> theta; // P(L = 1)
}

model {
  alpha0 ~ normal(0, 2.5);
  alpha1 ~ normal(0, 2.5);
  beta0  ~ normal(0, 2.5);
  beta1  ~ normal(0, 2.5);
  beta2  ~ normal(0, 2.5);
  theta  ~ beta(2, 2);
  u      ~ std_normal();

  l ~ bernoulli(theta);
  a ~ bernoulli_logit(alpha0 + alpha1 * lv + gamma_A * u);
  y ~ bernoulli_logit(beta0 + beta1 * av + beta2 * lv + gamma_Y * u);
}

generated quantities {
  real psi;
  {
    vector[K] d_l1 = inv_logit(beta0 + beta1 + beta2 + gamma_Y * z) - inv_logit(beta0 + beta2 + gamma_Y * z);
    vector[K] d_l0 = inv_logit(beta0 + beta1         + gamma_Y * z) - inv_logit(beta0         + gamma_Y * z);
    psi = theta * mean(d_l1) + (1 - theta) * mean(d_l0);
  }
}
