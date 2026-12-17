# Script for Step 2 fitting
library(tidyverse)

d2_dat_all <- readxl::read_xlsx("C:/Users/kem22/OneDrive - Imperial College London/Challenger, Joseph's files - PfVIMT_Joe_Kelly/Notes_and_presentations/literature-oocysts-spz.xlsx",
                                                     sheet = 4) %>%
  filter(reference != 'Kanatani 2024 Fig 1b') %>%
  select(mosquito, spz_total, spz_per_bite)

# Coluzzi only ----
d2_dat <- d2_dat_all %>%
  filter(mosquito == 'An coluzzi')
#Fit first stan model ---- g6
dat_list <- list(spz_total = d2_dat$spz_total,
                 spz_per_bite = d2_dat$spz_per_bite,
                 N = nrow(d2_dat))
fit_m1 = rstan::stan('stan_fitting/stan_step2_m1.stan',
                     data = dat_list,
                     iter = 3000,
                     chains = 4)
saveRDS(fit_m1, 'stan_fitting/outputs/step2/step2_fit_m1_coluzzi.rds')

p = c('mu[1]','sigma','floor_p','scale','mult')

print(fit_m1, pars = p)
# plot(fit_m1, pars = p)
rstan::traceplot(fit_m1, pars = p, nrow = 3)
pairsm1 <- bayesplot::mcmc_pairs(fit_m1, pars = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_pairs_coluzzi.png', pairsm1, height = 6, width = 6)

acfm1 <- bayesplot::mcmc_acf(fit_m1, p = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_acf_coluzzi.png', acfm1, height = 6, width = 6)

samples_m1 <- rstan::extract(fit_m1)# get samples from the posterior distribution

# fitted mean
ggplot(d2_dat) +
  geom_line(aes(x=spz_total, y=colMeans(samples_m1$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=spz_total, y=spz_per_bite,
                 color= 'observed'), size = 2) +
  labs(x = 'total spz',
       y = 'spz per bite') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step2/step2_fit_m1_fittedmean_coluzzi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcm1 <- bayesplot::ppc_dens_overlay(y = log(d2_dat$spz_per_bite), yrep = log(samples_m1$sim_spz_per_bite[1:100,]))
ggsave('stan_fitting/outputs/step2/step2_fit_m1_ppc_coluzzi.png', ppcm1, height = 6, width = 6)


#Fit second stan model ---- g3
dat_list <- list(spz_total = d2_dat$spz_total,
                 spz_per_bite = d2_dat$spz_per_bite,
                 N = nrow(d2_dat))
fit_m2 = rstan::stan('stan_fitting/stan_step2_m2.stan',
                     data = dat_list,
                     iter = 3000,
                     chains = 4)
saveRDS(fit_m2, 'stan_fitting/outputs/step2/step2_fit_m2_coluzzi.rds')

p = c('mu[1]','sigma','a','b','c')

print(fit_m2, pars = p)
# plot(fit_m2, pars = p)
rstan::traceplot(fit_m2, pars = p, nrow = 3)
pairsm2 <- bayesplot::mcmc_pairs(fit_m2, pars = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m2_pairs_coluzzi.png', pairsm2, height = 6, width = 6)

acfm2 <- bayesplot::mcmc_acf(fit_m2, p = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m2_acf_coluzzi.png', acfm2, height = 6, width = 6)

samples_m2 <- rstan::extract(fit_m2)# get samples from the posterior distribution

# fitted mean
ggplot(d2_dat) +
  geom_line(aes(x=spz_total, y=colMeans(samples_m2$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=spz_total, y=spz_per_bite,
                 color= 'observed'), size = 2) +
  labs(x = 'total spz',
       y = 'spz per bite') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step2/step2_fit_m2_fittedmean_coluzzi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcm2 <- bayesplot::ppc_dens_overlay(y = log(d2_dat$spz_per_bite), yrep = log(samples_m2$sim_spz_per_bite[1:100,]))
ggsave('stan_fitting/outputs/step2/step2_fit_m2_ppc_coluzzi.png', ppcm2, height = 6, width = 6)


##### Compare two models for coluzzi ----
fit_m1_coluzzi <- readRDS('stan_fitting/outputs/step2/step2_fit_m1_coluzzi.rds')
fit_m2_coluzzi <- readRDS('stan_fitting/outputs/step2/step2_fit_m2_coluzzi.rds')

loom1_coluzzi <- loo::loo(loo::extract_log_lik(fit_m1_coluzzi))
loom2_coluzzi <- loo::loo(loo::extract_log_lik(fit_m2_coluzzi))

loo::loo_compare(list(m1 = loom1_coluzzi, m2 = loom2_coluzzi))

rethinking::compare(fit_m1_coluzzi, fit_m2_coluzzi, func = 'WAIC')
#



# Stephensi only ----
d2_dat <- d2_dat_all %>%
  filter(mosquito == 'An stephensi') %>%
  mutate(spz_total = round(spz_total))
#Fit first stan model ---- g6
dat_list <- list(spz_total = d2_dat$spz_total,
                 spz_per_bite = d2_dat$spz_per_bite,
                 N = nrow(d2_dat))
fit_m1 = rstan::stan('stan_fitting/stan_step2_m1.stan',
                     data = dat_list,
                     iter = 3000,
                     chains = 4)
saveRDS(fit_m1, 'stan_fitting/outputs/step2/step2_fit_m1_stephensi.rds')

p = c('mu[1]','sigma','floor_p','scale','mult')

print(fit_m1, pars = p)
# plot(fit_m1, pars = p)
rstan::traceplot(fit_m1, pars = p, nrow = 3)
pairsm1 <- bayesplot::mcmc_pairs(fit_m1, pars = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_pairs_stephensi.png', pairsm1, height = 6, width = 6)

acfm1 <- bayesplot::mcmc_acf(fit_m1, p = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_acf_stephensi.png', acfm1, height = 6, width = 6)

samples_m1 <- rstan::extract(fit_m1)# get samples from the posterior distribution

# fitted mean
ggplot(d2_dat) +
  geom_line(aes(x=spz_total, y=colMeans(samples_m1$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=spz_total, y=spz_per_bite,
                 color= 'observed'), size = 2) +
  labs(x = 'total spz',
       y = 'spz per bite') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step2/step2_fit_m1_fittedmean_stephensi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcm1 <- bayesplot::ppc_dens_overlay(y = log(d2_dat$spz_per_bite), yrep = log(samples_m1$sim_spz_per_bite[1:100,]))
ggsave('stan_fitting/outputs/step2/step2_fit_m1_ppc_stephensi.png', ppcm1, height = 6, width = 6)


#Fit second stan model ---- g3
dat_list <- list(spz_total = d2_dat$spz_total,
                 spz_per_bite = d2_dat$spz_per_bite,
                 N = nrow(d2_dat))
fit_m2 = rstan::stan('stan_fitting/stan_step2_m2.stan',
                     data = dat_list,
                     iter = 3000,
                     chains = 4)
saveRDS(fit_m2, 'stan_fitting/outputs/step2/step2_fit_m2_stephensi.rds')

p = c('mu[1]','sigma','a','b','c')

print(fit_m2, pars = p)
plot(fit_m2, pars = p)
rstan::traceplot(fit_m2, pars = p, nrow = 3)
pairsm2 <- bayesplot::mcmc_pairs(fit_m2, pars = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m2_pairs_stephensi.png', pairsm2, height = 6, width = 6)

acfm2 <- bayesplot::mcmc_acf(fit_m2, p = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m2_acf_stephensi.png', acfm2, height = 6, width = 6)

samples_m2 <- rstan::extract(fit_m2)# get samples from the posterior distribution

# fitted mean
ggplot(d2_dat) +
  geom_line(aes(x=spz_total, y=colMeans(samples_m2$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=spz_total, y=spz_per_bite,
                 color= 'observed'), size = 2) +
  labs(x = 'total spz',
       y = 'spz per bite') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step2/step2_fit_m2_fittedmean_stephensi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcm2 <- bayesplot::ppc_dens_overlay(y = log(d2_dat$spz_per_bite), yrep = log(samples_m2$sim_spz_per_bite[1:100,]))
ggsave('stan_fitting/outputs/step2/step2_fit_m2_ppc_stephensi.png', ppcm2, height = 6, width = 6)


##### Compare two models for stephensi ----
fit_m1_stephensi <- readRDS('stan_fitting/outputs/step2/step2_fit_m1_stephensi.rds')
fit_m2_stephensi <- readRDS('stan_fitting/outputs/step2/step2_fit_m2_stephensi.rds')

loom1_stephensi <- loo::loo(loo::extract_log_lik(fit_m1_stephensi))
loom2_stephensi <- loo::loo(loo::extract_log_lik(fit_m2_stephensi))

loo::loo_compare(list(m1 = loom1_stephensi, m2 = loom2_stephensi))

rethinking::compare(fit_m1_stephensi, fit_m2_stephensi, func = 'WAIC')

#################################################################################################
#################################################################################################
#################################################################################################


# Coluzzi and stephensi together -- simple model not accounting for different species ----
# using m1 because it fits better for both species individualls
# will copmare this simple model with one that has a term for the mosquito species
dat_list <- list(spz_total = d2_dat_all$spz_total,
                 spz_per_bite = d2_dat_all$spz_per_bite,
                 N = nrow(d2_dat_all))
fit_m1 = rstan::stan('stan_fitting/stan_step2_m1.stan',
                     data = dat_list,
                     iter = 3000,
                     chains = 4)
saveRDS(fit_m1, 'stan_fitting/outputs/step2/step2_fit_m1_both.rds')

p = c('mu[1]','sigma','floor_p','scale','mult')

print(fit_m1, pars = p)
# plot(fit_m1, pars = p)
rstan::traceplot(fit_m1, pars = p, nrow = 3)
pairs12 <- bayesplot::mcmc_pairs(fit_m1, pars = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_pairs_both.png', pairs12, height = 6, width = 6)

acfm1 <- bayesplot::mcmc_acf(fit_m1, p = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_acf_both.png', acfm1, height = 6, width = 6)

samples_m1 <- rstan::extract(fit_m1)# get samples from the posterior distribution

# fitted mean
ggplot(d2_dat_all) +
  geom_line(aes(x=spz_total, y=colMeans(samples_m1$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=spz_total, y=spz_per_bite,
                 color= 'observed'), size = 2) +
  labs(x = 'total spz',
       y = 'spz per bite') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step2/step2_fit_m1_fittedmean_both.png', height = 6, width = 6)


# Coluzzi and stephensi together -- model accounting for different species ----
# using m1 because it fits better for both species individualls
# will copmare this simple model with one that has a term for the mosquito species
d2_dat_all <- d2_dat_all %>%
  mutate(mosquito_int = ifelse(mosquito == 'An stephensi', as.integer(1), as.integer(2)))
dat_list <- list(spz_total = d2_dat_all$spz_total,
                 spz_per_bite = d2_dat_all$spz_per_bite,
                 N = nrow(d2_dat_all),
                 K = length(unique(d2_dat_all$mosquito)),
                 species = as.integer(d2_dat_all$mosquito_int))
fit_m1 = rstan::stan('stan_fitting/stan_step2_m1_speciesterm.stan',
                     data = dat_list,
                     iter = 3000,
                     chains = 4)
saveRDS(fit_m1, 'stan_fitting/outputs/step2/step2_fit_m1_both_int.rds')

p = c('mu[1]','sigma','floor_p[1]','scale[1]','mult[1]',
                      'floor_p[2]','scale[2]','mult[2]')

print(fit_m1, pars = p)
# plot(fit_m1, pars = p)
rstan::traceplot(fit_m1, pars = p, nrow = 3)
pairs12 <- bayesplot::mcmc_pairs(fit_m1, pars = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_pairs_both_int.png', pairs12, height = 6, width = 6)

acfm1 <- bayesplot::mcmc_acf(fit_m1, p = p)
ggsave('stan_fitting/outputs/step2/step2_fit_m1_acf_both_int.png', acfm1, height = 6, width = 6)

samples_m1 <- rstan::extract(fit_m1)# get samples from the posterior distribution

# fitted mean
ggplot(d2_dat_all) +
  geom_point(aes(x=spz_total, y=spz_per_bite,
                 color = mosquito), size = 2, alpha = 0.5) +
  geom_line(aes(x=spz_total, y=colMeans(samples_m1$mu),
                color = mosquito), linewidth = 1) +
  labs(x = 'total spz',
       y = 'spz per bite') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step2/step2_fit_m1_fittedmean_both_int.png', height = 6, width = 6)

##### Compare two models -- simple with no term for species to model with term for species ----
fit_m1_both <- readRDS('stan_fitting/outputs/step2/step2_fit_m1_both.rds')
fit_m1_both_int <- readRDS('stan_fitting/outputs/step2/step2_fit_m1_both_int.rds')

loom1_both <- loo::loo(loo::extract_log_lik(fit_m1_both))
loom1_both_int <- loo::loo(loo::extract_log_lik(fit_m1_both_int))

loo::loo_compare(list(both = loom1_both, both_int = loom1_both_int))


rethinking::compare(fit_m1_both, fit_m1_both_int, func = 'WAIC')


