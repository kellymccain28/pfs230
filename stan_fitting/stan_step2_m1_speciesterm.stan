// Stan model to fit the step 2 of Joe's model
// (ii) Total SPZ -> SPZ per bite
// g6

// input data
data {
  int<lower=0> N;
  int<lower=1> K;
  array[N] int<lower=1, upper=K> species;
  array[N] int spz_total;
  array[N] real spz_per_bite;
}

// parameters accepted by the model
parameters {
  real<lower=0> sigma; // sd of underlying normal distribution of log(spz_per_bite)
  vector<lower=0, upper=1>[K] floor_p; // floor prop of total spz ejected per bite
  vector<lower=0>[K] scale; // scale parameter
  vector<lower=0, upper=1>[K] mult; // multiplier
}

// transformed parameters
transformed parameters {
  vector[N] mu = to_vector(spz_total) .*
    ( floor_p[species] + mult[species] .* 1 ./
    ( 1 + to_vector(spz_total) ./ scale[species] ) ); // mean of underlying normal distribution of log(spz_per_bite)
  // above uses vectorized form which is integers; vector allows for computations
}

// model to be estimated
model {
  // vector[N] mu = to_vector(spz_total) .* ( floor_p + mult * 1 / ( 1 + to_vector(spz_total) / scale ) );
  spz_per_bite ~ lognormal(log(mu), sigma);

  floor_p ~ beta(1, 1.5); //
  scale ~ normal(40000, 10000);
  mult ~ beta(1, 1);
  sigma ~ exponential(0.01);
}

// generated quantities
generated quantities{
    // vector[N] mu = to_vector(spz_total) .* ( floor_p + mult * 1 / ( 1 + to_vector(spz_total) / scale ) ); // mean of underlying normal distribution of log(spz_per_bite)

    // simulations for PPC
    array[N] real sim_spz_per_bite;
    for ( i in 1:N ) sim_spz_per_bite[i] = lognormal_rng(log(mu[i]), sigma);

    // log likelihood for comparison to other models
    vector[N] log_lik;
    for ( i in 1:N ) log_lik[i] = lognormal_lpdf( spz_per_bite[i] | log(mu[i]), sigma );
}

