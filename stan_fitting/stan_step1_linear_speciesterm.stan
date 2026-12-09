// // Stan model for step 1 -- linear, but with a term for mosquito species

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
  vector<lower=0>[K] m; // slope of line
  vector<lower=0>[K] phi; // negative binomial dispersion par
}

// transformed parameters
transformed parameters {
  vector[N] mu = to_vector(oocysts) .* m[species];
  // above uses vectorized form of the oocysts assay which is integers; vector allows for computations
}

// model to be estimated
model {
  spz_total ~ neg_binomial_2(mu, phi[species]);
  m ~ normal(8000, 2000); // mean(d1_spz_oocysts$spz_total/d1_spz_oocysts$oocysts) and range(d1_spz_oocysts$spz_total/d1_spz_oocysts$oocysts)
  phi ~ exponential(0.01);
}

//
generated quantities{
    // simulations for PPC
    array[N] int sim_values_tot_spz = neg_binomial_2_rng(mu, phi[species]);

    // log likelihood for comparison to other models
    vector[N] log_lik;
    for ( i in 1:N ) log_lik[i] = neg_binomial_2_lpmf( spz_total[i] | mu[i], phi[species[i]] );


}
