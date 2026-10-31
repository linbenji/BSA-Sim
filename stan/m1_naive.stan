// M1: naive method. Ignores U entirely (assumes no unmeasured confounding).
// Outcome model Y ~ A + L, plus a model for L so psi is standardized over
// the posterior of P(L = 1), as in Oganisian's code.

data {
  int<lower=1> n;
  array[n] int<lower=0, upper=1> a;
  array[n] int<lower=0, upper=1> l;
  array[n] int<lower=0, upper=1> y;
}

transformed data {
  vector[n] av = to_vector(a);
  vector[n] lv = to_vector(l);
}

parameters {
  real beta0;
  real beta1;
  real beta2;
  real<lower=0, upper=1> theta;   // P(L = 1)
}

model {
  // weakly informative priors (same choice in all four methods)
  beta0 ~ normal(0, 2.5);
  beta1 ~ normal(0, 2.5);
  beta2 ~ normal(0, 2.5);
  theta ~ beta(2, 2);

  l ~ bernoulli(theta);
  y ~ bernoulli_logit(beta0 + beta1 * av + beta2 * lv);
}

generated quantities {
  // g-computation: no U in the model, so only a weighted sum over L
  real psi = theta       * (inv_logit(beta0 + beta1 + beta2) - inv_logit(beta0 + beta2)) +
             (1 - theta) * (inv_logit(beta0 + beta1)         - inv_logit(beta0));
}
