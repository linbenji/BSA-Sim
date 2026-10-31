// M4: full-prior method. Same as M3, but gamma_A and gamma_Y are parameters
// with Normal priors centered at the analyst's guess. prior_sd controls how
// confident the analyst is (a factor in the simulation design).
//
// Note: the data barely inform gamma_A and gamma_Y (U is never observed), so
// their posterior stays close to the prior. If prior_sd is large relative to
// the prior means, the posterior can become bimodal (flipping the signs of u,
// gamma_A and gamma_Y together gives the same likelihood). psi is unaffected
// by that flip, so judge convergence on psi, but keep an eye on the gammas.

data {
  int<lower=1> n;
  array[n] int<lower=0, upper=1> a;
  array[n] int<lower=0, upper=1> l;
  array[n] int<lower=0, upper=1> y;
  real prior_mean_A;            // analyst's guess for gamma_A
  real prior_mean_Y;            // analyst's guess for gamma_Y
  real<lower=0> prior_sd;       // analyst's uncertainty about both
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
  real gamma_A;
  real gamma_Y;
  vector[n] u;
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
  u       ~ std_normal();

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
