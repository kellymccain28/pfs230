# Script to fit a model to step 1 (oocysts -> total sporozoites)
library(rstan)
library(tidyverse)
parallel::detectCores()
options(mc.cores = 4)

# lit i collected
d1_spz_oocysts_all <- readxl::read_xlsx("C:/Users/kem22/OneDrive - Imperial College London/Challenger, Joseph's files - PfVIMT_Joe_Kelly/Notes_and_presentations/literature-oocysts-spz.xlsx",
                                               sheet = 3) %>%
  mutate(oocysts = as.integer(oocysts),
         spz_total = as.integer(spz_total)) %>%
  filter(oocysts > 0)

ggplot(d1_spz_oocysts_all) +
  geom_point(aes(x = oocysts, y = spz_total, color = mosquito)) +
  geom_smooth(aes(x = oocysts, y = spz_total, color = mosquito))

# Coluzzi only ####
d1_spz_oocysts <- d1_spz_oocysts_all %>%
  filter(mosquito == 'An coluzzi')
##Fit saturating stan model ----
dat_list <- list(oocysts = d1_spz_oocysts$oocysts,
                 spz_total = d1_spz_oocysts$spz_total,
                 N = nrow(d1_spz_oocysts))
fit_sat = rstan::stan('stan_fitting/stan_step1_saturating.stan',
                  data = dat_list,
                  iter = 3000,
                  chains = 4)
saveRDS(fit_sat, 'stan_fitting/step1_fit_sat_coluzzi.rds')

print(fit_sat, pars = c("alpha", "beta", "phi", "mu[1]")) # alpha = 29.95; beta = 10263.54; phi = 1.76
plot(fit_sat, pars = c("alpha", "beta", "phi"))
rstan::traceplot(fit_sat, pars = c("alpha", "beta", "phi"), nrow = 3)
pairssat <- bayesplot::mcmc_pairs(fit_sat, pars = c("alpha", "beta", "phi", "mu[1]"))
ggsave('stan_fitting/outputs/step1/step1_fit_sat_pairs_coluzzi.png', pairssat, height = 6, width = 6)

bayesplot::mcmc_acf(fit_sat, p = c("alpha", "beta", "phi"))

samples_sat <- rstan::extract(fit_sat)# get samples from the posterior distribution
dim(samples_sat$mu)

spz_bar <- mean(d1_spz_oocysts$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts) +
  geom_line(aes(x=oocysts, y=colMeans(samples_sat$mu),
             color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
             color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_sat_fittedmean_coluzzi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcsat <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts$spz_total, yrep = samples_sat$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_sat_ppc_coluzzi.png', ppcsat, height = 6, width = 6)


###############################################################################################

##Fit flat stan model ----
dat_list <- list(oocysts = d1_spz_oocysts$oocysts,
                 spz_total = d1_spz_oocysts$spz_total,
                 N = nrow(d1_spz_oocysts))
fit_flat = rstan::stan('stan_fitting/stan_step1_flat.stan',
                  data = dat_list,
                  iter = 3000,
                  chains = 4)
saveRDS(fit_flat, 'stan_fitting/step1_fit_flat_coluzzi.rds')
print(fit_flat, pars = c('mu', "phi"))
plot(fit_flat, pars = c("mu", "phi"))
rstan::traceplot(fit_flat, pars = c("mu", "phi"), nrow = 3)
pairsflat <- bayesplot::mcmc_pairs(fit_flat, pars = c("mu", "phi"))
ggsave('stan_fitting/outputs/step1/step1_fit_flat_pairs_coluzzi.png', pairsflat, height = 6, width = 6)

bayesplot::mcmc_acf(fit_flat, p = c("mu", "phi"))

samples_flat <- rstan::extract(fit_flat)# get samples from the posterior distribution
dim(samples_flat$mu)

spz_bar <- mean(d1_spz_oocysts$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts) +
  geom_line(aes(x=oocysts, y=mean(samples_flat$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_flat_fittedmean_coluzzi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcflat <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts$spz_total, yrep = samples_flat$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_flat_ppc_coluzzi.png', ppcflat, height = 6, width = 6)

###############################################################################################

##Fit linear stan model ----
dat_list <- list(oocysts = d1_spz_oocysts$oocysts,
                 spz_total = d1_spz_oocysts$spz_total,
                 N = nrow(d1_spz_oocysts))
fit_linear = rstan::stan('stan_fitting/stan_step1_linear.stan',
                       data = dat_list,
                       iter = 3000,
                       chains = 4)
saveRDS(fit_linear, 'stan_fitting/step1_fit_linear_coluzzi.rds')

print(fit_linear, pars = c('m', "phi", "mu[1]"))
# plot(fit_linear, pars = c("m", "phi"))
rstan::traceplot(fit_linear, pars = c("m", "phi"), nrow = 3)
pairslin <- bayesplot::mcmc_pairs(fit_linear, pars = c("m", "phi", "mu[1]"))
ggsave('stan_fitting/outputs/step1/step1_fit_linear_pairs_coluzzi.png', pairslin, height = 6, width = 6)

bayesplot::mcmc_acf(fit_linear, p = c("m", "phi"))

samples_linear <- rstan::extract(fit_linear)# get samples from the posterior distribution
dim(samples_linear$mu)

spz_bar <- mean(d1_spz_oocysts$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts) +
  geom_line(aes(x=oocysts, y=colMeans(samples_linear$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_linear_fittedmean_coluzzi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppclinear <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts$spz_total, yrep = samples_linear$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_linear_ppc_coluzzi.png', ppclinear, height = 6, width = 6)


# Compare models
library(loo)
fit_sat <- readRDS('stan_fitting/step1_fit_sat_coluzzi.rds')
fit_flat <- readRDS('stan_fitting/step1_fit_flat_coluzzi.rds')
fit_linear <- readRDS('stan_fitting/step1_fit_linear_coluzzi.rds')

ll_sat <- loo::loo(loo::extract_log_lik(fit_sat))
ll_flat <- loo::loo(loo::extract_log_lik(fit_flat))
ll_linear <- loo::loo(loo::extract_log_lik(fit_linear))

loo::loo_compare(list(saturated = ll_sat, flat = ll_flat, linear = ll_linear))

rethinking::compare(fit_sat,fit_flat,fit_linear, func = 'WAIC')
# linear model is best for coluzzi


#################################################################################################
# Stephensi only ####
d1_spz_oocysts <- d1_spz_oocysts_all %>%
  filter(mosquito == 'An stephensi')
##Fit saturating stan model ----
dat_list <- list(oocysts = d1_spz_oocysts$oocysts,
                 spz_total = d1_spz_oocysts$spz_total,
                 N = nrow(d1_spz_oocysts))
fit_sat = rstan::stan('stan_fitting/stan_step1_saturating.stan',
                      data = dat_list,
                      iter = 3000,
                      chains = 4)
saveRDS(fit_sat, 'stan_fitting/step1_fit_sat_stephensi.rds')

print(fit_sat, pars = c("alpha", "beta", "phi", "mu[1]")) # alpha = 29.95; beta = 10263.54; phi = 1.76
# plot(fit_sat, pars = c("alpha", "beta", "phi"))
rstan::traceplot(fit_sat, pars = c("alpha", "beta", "phi"), nrow = 3)
pairssat <- bayesplot::mcmc_pairs(fit_sat, pars = c("alpha", "beta", "phi", "mu[1]"))
ggsave('stan_fitting/outputs/step1/step1_fit_sat_pairs_stephensi.png', pairssat, height = 6, width = 6)

bayesplot::mcmc_acf(fit_sat, p = c("alpha", "beta", "phi"))

samples_sat <- rstan::extract(fit_sat)# get samples from the posterior distribution
dim(samples_sat$mu)

spz_bar <- mean(d1_spz_oocysts$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts) +
  geom_line(aes(x=oocysts, y=colMeans(samples_sat$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_sat_fittedmean_stephensi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcsat <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts$spz_total, yrep = samples_sat$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_sat_ppc_stephensi.png', ppcsat, height = 6, width = 6)


###############################################################################################

##Fit flat stan model ----
dat_list <- list(oocysts = d1_spz_oocysts$oocysts,
                 spz_total = d1_spz_oocysts$spz_total,
                 N = nrow(d1_spz_oocysts))
fit_flat = rstan::stan('stan_fitting/stan_step1_flat.stan',
                       data = dat_list,
                       iter = 3000,
                       chains = 4)
saveRDS(fit_flat, 'stan_fitting/step1_fit_flat_stephensi.rds')
print(fit_flat, pars = c('mu', "phi"))
# plot(fit_flat, pars = c("mu", "phi"))
rstan::traceplot(fit_flat, pars = c("mu", "phi"), nrow = 3)
pairsflat <- bayesplot::mcmc_pairs(fit_flat, pars = c("mu", "phi"))
ggsave('stan_fitting/outputs/step1/step1_fit_flat_pairs_stephensi.png', pairsflat, height = 6, width = 6)

bayesplot::mcmc_acf(fit_flat, p = c("mu", "phi"))

samples_flat <- rstan::extract(fit_flat)# get samples from the posterior distribution
dim(samples_flat$mu)

spz_bar <- mean(d1_spz_oocysts$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts) +
  geom_line(aes(x=oocysts, y=mean(samples_flat$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_flat_fittedmean_stephensi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcflat <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts$spz_total, yrep = samples_flat$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_flat_ppc_stephensi.png', ppcflat, height = 6, width = 6)

###############################################################################################

##Fit linear stan model ----
dat_list <- list(oocysts = d1_spz_oocysts$oocysts,
                 spz_total = d1_spz_oocysts$spz_total,
                 N = nrow(d1_spz_oocysts))
fit_linear = rstan::stan('stan_fitting/stan_step1_linear.stan',
                         data = dat_list,
                         iter = 3000,
                         chains = 4)
saveRDS(fit_linear, 'stan_fitting/step1_fit_linear_stephensi.rds')

print(fit_linear, pars = c('m', "phi", "mu[1]"))
# plot(fit_linear, pars = c("m", "phi"))
rstan::traceplot(fit_linear, pars = c("m", "phi"), nrow = 3)
pairslin <- bayesplot::mcmc_pairs(fit_linear, pars = c("m", "phi", "mu[1]"))
ggsave('stan_fitting/outputs/step1/step1_fit_linear_pairs_stephensi.png', pairslin, height = 6, width = 6)

bayesplot::mcmc_acf(fit_linear, p = c("m", "phi"))

samples_linear <- rstan::extract(fit_linear)# get samples from the posterior distribution
dim(samples_linear$mu)

spz_bar <- mean(d1_spz_oocysts$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts) +
  geom_line(aes(x=oocysts, y=colMeans(samples_linear$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_linear_fittedmean_stephensi.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppclinear <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts$spz_total, yrep = samples_linear$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_linear_ppc_stephensi.png', ppclinear, height = 6, width = 6)


# Compare models
library(loo)
fit_sat <- readRDS('stan_fitting/step1_fit_sat_stephensi.rds')
fit_flat <- readRDS('stan_fitting/step1_fit_flat_stephensi.rds')
fit_linear <- readRDS('stan_fitting/step1_fit_linear_stephensi.rds')

ll_sat <- loo::loo(loo::extract_log_lik(fit_sat))
ll_flat <- loo::loo(loo::extract_log_lik(fit_flat))
ll_linear <- loo::loo(loo::extract_log_lik(fit_linear))

loo::loo_compare(list(saturated = ll_sat, flat = ll_flat, linear = ll_linear))

rethinking::compare(fit_sat,fit_flat,fit_linear, func = 'WAIC')
# saturated model is best for stephensi

#########################################################################
# Coluzzi and stephensi together simple ----
# -- simple model not accounting for different species
# trying both saturated and linear to see which is best
# will compare these simple models with one that has a term for the mosquito species

##Fit saturating stan model ----
dat_list <- list(oocysts = d1_spz_oocysts_all$oocysts,
                 spz_total = d1_spz_oocysts_all$spz_total,
                 N = nrow(d1_spz_oocysts_all))
fit_sat = rstan::stan('stan_fitting/stan_step1_saturating.stan',
                      data = dat_list,
                      iter = 3000,
                      chains = 4)
saveRDS(fit_sat, 'stan_fitting/step1_fit_sat_both.rds')

print(fit_sat, pars = c("alpha", "beta", "phi", "mu[1]")) # alpha = 29.95; beta = 10263.54; phi = 1.76
# plot(fit_sat, pars = c("alpha", "beta", "phi"))
rstan::traceplot(fit_sat, pars = c("alpha", "beta", "phi"), nrow = 3)
pairssat <- bayesplot::mcmc_pairs(fit_sat, pars = c("alpha", "beta", "phi", "mu[1]"))
ggsave('stan_fitting/outputs/step1/step1_fit_sat_pairs_both.png', pairssat, height = 6, width = 6)

bayesplot::mcmc_acf(fit_sat, p = c("alpha", "beta", "phi"))

samples_sat <- rstan::extract(fit_sat)# get samples from the posterior distribution
dim(samples_sat$mu)

spz_bar <- mean(d1_spz_oocysts_all$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts_all) +
  geom_line(aes(x=oocysts, y=colMeans(samples_sat$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_sat_fittedmean_both.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcsat <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts_all$spz_total, yrep = samples_sat$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_sat_ppc_both.png', ppcsat, height = 6, width = 6)

##Fit linear stan model ----
dat_list <- list(oocysts = d1_spz_oocysts_all$oocysts,
                 spz_total = d1_spz_oocysts_all$spz_total,
                 N = nrow(d1_spz_oocysts_all))
fit_linear = rstan::stan('stan_fitting/stan_step1_linear.stan',
                         data = dat_list,
                         iter = 3000,
                         chains = 4)
saveRDS(fit_linear, 'stan_fitting/step1_fit_linear_both.rds')

print(fit_linear, pars = c('m', "phi", "mu[1]"))
# plot(fit_linear, pars = c("m", "phi"))
rstan::traceplot(fit_linear, pars = c("m", "phi"), nrow = 3)
pairslin <- bayesplot::mcmc_pairs(fit_linear, pars = c("m", "phi", "mu[1]"))
ggsave('stan_fitting/outputs/step1/step1_fit_linear_pairs_both.png', pairslin, height = 6, width = 6)

bayesplot::mcmc_acf(fit_linear, p = c("m", "phi"))

samples_linear <- rstan::extract(fit_linear)# get samples from the posterior distribution
dim(samples_linear$mu)

spz_bar <- mean(d1_spz_oocysts_all$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts_all) +
  geom_line(aes(x=oocysts, y=colMeans(samples_linear$mu),
                color= 'predicted'), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= 'observed'), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_linear_fittedmean_both.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppclinear <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts_all$spz_total, yrep = samples_linear$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_linear_ppc_both.png', ppclinear, height = 6, width = 6)



# Coluzzi and stephensi together with species term ----
# -- simple model not accounting for different species
# trying both saturated and linear to see which is best
# will compare these simple models with one that has a term for the mosquito species
d1_spz_oocysts_all <- d1_spz_oocysts_all %>%
  mutate(mosquito_int = ifelse(mosquito == 'An stephensi', as.integer(1), as.integer(2)))

##Fit saturating stan model ----
dat_list <- list(oocysts = d1_spz_oocysts_all$oocysts,
                 spz_total = d1_spz_oocysts_all$spz_total,
                 K = length(unique(d1_spz_oocysts_all$mosquito)),
                 N = nrow(d1_spz_oocysts_all),
                 species = as.integer(d1_spz_oocysts_all$mosquito_int))
fit_sat = rstan::stan('stan_fitting/stan_step1_saturating_speciesterm.stan',
                      data = dat_list,
                      iter = 3000,
                      chains = 4)
saveRDS(fit_sat, 'stan_fitting/step1_fit_sat_bothint.rds')

p <- c("alpha[1]", "beta[1]", "phi", "mu[1]",
       "alpha[2]", "beta[2]", "mu[2]")
print(fit_sat, pars = p) # alpha = 29.95; beta = 10263.54; phi = 1.76
# plot(fit_sat, pars = c("alpha", "beta", "phi"))
rstan::traceplot(fit_sat, pars = c("alpha", "beta", "phi"), nrow = 3)
pairssat <- bayesplot::mcmc_pairs(fit_sat, pars = p)
ggsave('stan_fitting/outputs/step1/step1_fit_sat_pairs_bothint.png', pairssat, height = 6, width = 6)

bayesplot::mcmc_acf(fit_sat, p = p)

samples_sat <- rstan::extract(fit_sat)# get samples from the posterior distribution
dim(samples_sat$mu)

spz_bar <- mean(d1_spz_oocysts_all$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts_all) +
  geom_line(aes(x=oocysts, y=colMeans(samples_sat$mu),
                color= mosquito), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= mosquito), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_sat_fittedmean_bothint.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppcsat <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts_all$spz_total, yrep = samples_sat$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_sat_ppc_bothint.png', ppcsat, height = 6, width = 6)

##Fit linear stan model ----
dat_list <- list(oocysts = d1_spz_oocysts_all$oocysts,
                 spz_total = d1_spz_oocysts_all$spz_total,
                 N = nrow(d1_spz_oocysts_all),
                 K = length(unique(d1_spz_oocysts_all$mosquito)),
                 species = as.integer(d1_spz_oocysts_all$mosquito_int))
fit_linear = rstan::stan('stan_fitting/stan_step1_linear_speciesterm.stan',
                         data = dat_list,
                         iter = 3000,
                         chains = 4)
saveRDS(fit_linear, 'stan_fitting/step1_fit_linear_bothint.rds')

p <- c('m[1]', "phi[1]", "mu[1]",
       'm[2]', "phi[2]", "mu[2]")
print(fit_linear, pars = p)
# plot(fit_linear, pars = c("m", "phi"))
rstan::traceplot(fit_linear, pars = p, nrow = 3)
pairslin <- bayesplot::mcmc_pairs(fit_linear, pars = p)
ggsave('stan_fitting/outputs/step1/step1_fit_linear_pairs_bothint.png', pairslin, height = 6, width = 6)

bayesplot::mcmc_acf(fit_linear, p = p)

samples_linear <- rstan::extract(fit_linear)# get samples from the posterior distribution
dim(samples_linear$mu)

spz_bar <- mean(d1_spz_oocysts_all$spz_total) #

# fitted mean
ggplot(d1_spz_oocysts_all) +
  geom_line(aes(x=oocysts, y=colMeans(samples_linear$mu),
                color= mosquito), linewidth = 1) +
  geom_point(aes(x=oocysts, y=spz_total,
                 color= mosquito), size = 2) +
  labs(x = 'oocysts',
       y = 'total spz') +
  scale_y_log10() +
  # scale_x_log10() +
  theme_classic()
ggsave('stan_fitting/outputs/step1/step1_fit_linear_fittedmean_bothint.png', height = 6, width = 6)

# to do
# ppc checks, with bayesplot
ppclinear <- bayesplot::ppc_dens_overlay(y = d1_spz_oocysts_all$spz_total, yrep = samples_linear$sim_values_tot_spz[1:100,])
ggsave('stan_fitting/outputs/step1/step1_fit_linear_ppc_bothint.png', ppclinear, height = 6, width = 6)


# Compare the simple and species-term models for both saturated and linear ----
# Compare models
library(loo)
fit_satboth <- readRDS('stan_fitting/step1_fit_sat_both.rds')
fit_linearboth <- readRDS('stan_fitting/step1_fit_linear_both.rds')
fit_satbothint <- readRDS('stan_fitting/step1_fit_sat_bothint.rds')
fit_linearbothint <- readRDS('stan_fitting/step1_fit_linear_bothint.rds')

ll_satboth <- loo::loo(loo::extract_log_lik(fit_satboth))
ll_linearboth <- loo::loo(loo::extract_log_lik(fit_linearboth))
ll_satbothint <- loo::loo(loo::extract_log_lik(fit_satbothint))
ll_linearbothint <- loo::loo(loo::extract_log_lik(fit_linearbothint))

loo::loo_compare(list(saturatedboth = ll_satboth, linearboth = ll_linearboth,
                      saturatedbothint = ll_satbothint, linearbothint = ll_linearbothint))

rethinking::compare(fit_satboth,fit_linearboth,fit_satbothint, fit_linearbothint, func = 'WAIC')
#

# use fit_satboth for the runs


# Get posterior samples
library(posterior)
draws <- as_draws_df(fit_satboth)                  # includes .chain, .iteration, .draw
summarise_draws(draws, "mean", "sd", ~quantile(.x, c(0.05, 0.95)), "rhat", "ess_bulk")
df_satboth <- as.data.frame(fit_satboth, pars = c("beta", "alpha", "phi"))
ggplot(df_satboth) +
  # geom_density(aes(x = beta)) +
  # geom_density(aes(x = alpha)) +
  geom_density(aes(x = phi))
