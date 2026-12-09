// Stan model for step 1 -- saturating, but with a term for mosquito species

// input data
data {
  int<lower=0> N;
  int<lower=1> K;
  array[N] int<lower=1, upper=K> species;
  array[N] int oocysts;
  array[N] int spz_total;
}

// parameters accepted by the model
parameters {
  vector<lower=0>[K] beta;
  vector<lower=0>[K] alpha;
  real<lower=0> phi; // negative binomial dispersion par
}

// transformed parameters
transformed parameters {
  vector[N] mu = (to_vector(oocysts) .* beta[species]) ./ (1 + to_vector(oocysts) ./ alpha[species]);
  // above uses vectorized form of the oocysts assay which is integers, allows for computations
}

// model to be estimated
model {
  spz_total ~ neg_binomial_2(mu, phi);
  beta ~ normal(4000, 1500);
  alpha ~ normal(25, 5);
  phi ~ exponential(0.1);
}

//
generated quantities{
    // simulations for PPC
    array[N] int sim_values_tot_spz = neg_binomial_2_rng(mu, phi);

    // log likelihood for comparison to other models
    vector[N] log_lik;
    for ( i in 1:N ) log_lik[i] = neg_binomial_2_lpmf( spz_total[i] | mu[i], phi );
}
