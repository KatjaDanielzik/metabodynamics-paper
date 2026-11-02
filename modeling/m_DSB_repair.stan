data {
  int<lower=1> N;               // number of observations
  int<lower=1> C;               // number of cell lines 
  int<lower=1> t;               // number of time points

  array[N] int<lower=1, upper=C> Ci;  // cell line index 
  array[N] int<lower=1, upper=t> Ti;  // time point index

  vector<lower=0>[N] y;         // observed foci per area
}

parameters {
  // Directly interpretable parameters
  matrix<lower=0>[C, t] mu;     // mean foci density
  matrix<lower=0>[C, t] cv;     // coefficient of variation
}

model {
  // Priors (weakly informative, biologically plausible)
  to_vector(mu) ~ exponential(2);        // mean on original scale
  to_vector(cv) ~ exponential(0.5);     // CV typically < 1

  // Likelihood
  for (n in 1:N) {
    real alpha = inv_square(cv[Ci[n], Ti[n]]);
    real beta  = alpha / mu[Ci[n], Ti[n]];
    y[n] ~ gamma(alpha, beta);
  }
}


generated quantities {
  vector[N] log_lik;
  vector[N] y_rep;

  matrix[C, t] alpha;    // implied shape
  matrix[C, t] beta;     // implied rate
  matrix[C, t] sigma2;   // variance
  matrix[C, t] ratio_radiation;

  // Loop over observations
  for (n in 1:N) {
    real a = inv_square(cv[Ci[n], Ti[n]]);
    real b = a / mu[Ci[n], Ti[n]];

    log_lik[n] = gamma_lpdf(y[n] | a, b);
    y_rep[n]   = gamma_rng(a, b);
  }

  // Group-level derived quantities
  for (c in 1:C) {
    for (i in 1:t) {
      alpha[c,i]  = inv_square(cv[c,i]);
      beta[c,i]   = alpha[c,i] / mu[c,i];
      sigma2[c,i] = mu[c,i]^2 * square(cv[c,i]);

      // Ratio to baseline (0.5 h assumed to be first time point)
      ratio_radiation[c,i] = mu[c,i] / mu[c,1];
    }
  }
}
