data {

  int<lower=1> N;

  vector[N] X;
  vector[N] M;

  array[N] int<lower=0, upper=1> Y;

  int<lower=1> K;
  vector[K] z;

}

parameters {

  // Intercepts
  real alpha_M;
  real alpha_Y;

  // Regression coefficients
  real a;
  real b;
  real c_prime;

  // Residual SD of the mediator
  real<lower=0> sigma;

}

model {

  // Prior distributions
  alpha_M ~ normal(0, 1);
  alpha_Y ~ normal(0, 2.5);

  a ~ normal(0, 1);
  b ~ normal(0, 1);
  c_prime ~ normal(0, 1);

  sigma ~ normal(0, 1);

  // Linear regression for the mediator
  M ~ normal(alpha_M + a * X, sigma);

  // Logistic regression for voting
  Y ~ bernoulli_logit(
    alpha_Y + c_prime * X + b * M
  );

}

generated quantities {

  real indirect_effect;
  real odds_ratio;
  real indirect_RD = 0;

  // Product of mediation paths
  indirect_effect = a * b;

  // Odds ratio for the mediator
  odds_ratio = exp(b);

  // Indirect effect on the probability scale
  for (k in 1:K) {

    real M0 = alpha_M + sigma * z[k];
    real M1 = alpha_M + a + sigma * z[k];

    indirect_RD += (
      inv_logit(alpha_Y + c_prime + b * M1)
      -
      inv_logit(alpha_Y + c_prime + b * M0)
    ) / K;

  }

}


