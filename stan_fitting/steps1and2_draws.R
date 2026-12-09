# Propagation of unceratinty/prep of posterior samples
library(rstan)

# Final model for step 1: saturated model using both species w/o species term
step1_fit <- readRDS('stan_fitting/step1_fit_sat_both.rds')

# Final model for step 2: g6 with no species term
  # (the species term model is slightly better but the SE is less than the
    # total diff between models so for ease, using the simpler model)
step2_fit <- readRDS('stan_fitting/outputs/step2/step2_fit_m1_both.rds')

# Get posterior samples
step1_samples <- rstan::extract(step1_fit, pars = c("beta", "alpha", "phi"))
step2_samples <- rstan::extract(step2_fit, pars = c("floor_p", "mult", "scale", "sigma"))
saveRDS(step1_samples, 'stan_fitting/outputs/step1_postdraws.rds')
saveRDS(step2_samples, 'stan_fitting/outputs/step2_postdraws.rds')

oocysts <- seq(1, 100)
sims <- expand.grid(sim = 1:length(step1_samples$alpha),
                    oocysts = oocysts)
n <- nrow(sims)
s <- sims$sim

# Step 1: oocysts -> total spz
sims$spz_total_mean <- sims$oocysts * step1_samples$beta[s] / (1 + sims$oocysts / step1_samples$alpha[s])
sims$spz_total      <- rnbinom(n, mu = sims$spz_total_mean, size = step1_samples$phi[s])

# Step 2: total spz -> spz per bite (same draw s of the step 2 parameters)
sims$spz_per_bite_median <- sims$spz_total *
  (step2_samples$floor_p[s] + step2_samples$mult[s] / (1 + sims$spz_total / step2_samples$scale[s]))
sims$spz_per_bite <- rlnorm(n, log(sims$spz_per_bite_median), step2_samples$sigma[s])

saveRDS(sims, 'stan_fitting/outputs/posterior_draws_steps1and2.rds')

# Plot
# ggplot(sims) +
#   geom_density(aes(x = spz_total))  +
#   scale_x_log10()
#
# ggplot(sims) +
#   geom_density(aes(x = spz_per_bite)) +
#   scale_x_log10()
#
# ggplot(sims) +
#   geom_point(aes(x = oocysts, y = spz_total)) +
#   scale_x_log10()
#
# ggplot(sims) +
#   geom_point(aes(x = spz_total, y = spz_per_bite)) +
#   scale_x_log10()
