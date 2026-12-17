# Script to model the transmission blocking activity considering the transmission reducing activity (TBA+)
# get discrete models then fit m and k parameters to be used in malariasimulation runs
# pull in calculate_TBA and tba_plus
source('M:/Kelly/postdoc_JoeC/pfs230/stan_fitting/utils.R')

# Bompard parameters for oocyst distribtuion
mALL <- 0.000157   # NB mean
rrALL <- 0.00000495 # NB dispersion (size)
# mm is the mean, rr is k or dispersion paramete (this is eq 8 in 10.1038/s41467-021-21775-3)
set.seed(123)
x1 <- rnbinom(2*(10^8), mu = mALL, size = rrALL) # get distribution of oocysts with no vaccine (including zeros)
x1non0sonly <- x1[x1>0]

pinf_b0 <- 0.590076 # from b0 here https://github.com/mrc-ide/deterministic-malaria-model/blob/master/R/model_parameters.R

# get fitted parameters for below functions: ----
step1_fit <- readRDS('stan_fitting/step1_fit_sat_both.rds')
step1pars <- as.data.frame(rstan::summary(
  step1_fit,
  pars = c('alpha','beta','phi'),
  CrIs = c(0.2, 0.5, 0.9),
  var_names = FALSE
)$summary)
step2_fit <- readRDS('stan_fitting/outputs/step2/step2_fit_m1_both.rds')
step2pars <- as.data.frame(rstan::summary(
  step2_fit,
  pars = c('sigma','floor_p','scale','mult'),
  CrIs = c(0.2, 0.5, 0.9),
  var_names = FALSE
)$summary)

# oocysts --> p(inf) with intermediate steps
# (at the moment, they are not calibrated so that it has the same mean as m0 above)
# (i) Oocysts -> Total SPZ
f <- function(x,
              beta = step1pars["beta","mean"],
              alpha = step1pars["alpha","mean"]){
  beta*x / (1 + x/alpha)
}

# (ii) Total SPZ -> SPZ per bite
g6 <- function(x,
               floor_p = step2pars["floor_p","mean"],
               mult = step2pars["mult","mean"],
               scale = step2pars["scale","mean"]){
  x*(floor_p + mult*1/(1 + x/scale) )
}

# (iii) SPZ per bite -> Prob(B-S infection)
h1 <- function(x,
               ceiling = 0.7,
               c50 = 1500,
               n = 3){#where x is spz per bite; taken from "joe_explore 1.R"
  #n should be positive, could add check
  ceiling*((x**n ) / (x**n + c50**n))
}
h2 <- function(x,
               ceiling = 0.95,
               c50 = 2250,
               n = 8){#where x is spz per bite; taken from "joe_explore 1.R"
  #n should be positive, could add check
  ceiling*((x**n ) / (x**n + c50**n))
}

# step-function model = m0
m0 <- function(x, b0 = pinf_b0) ifelse(x > 0, b0, 0) # bc probability of infection is b0 if at least 1 oocyst
# m1: f2 -> g6 -> h1 chain
m1 <- function(x) ifelse(x == 0, 0, h1(g6(f(x))))

# m2: f2 -> g6 -> h2 chain
m2 <- function(x) ifelse(x == 0, 0, h2(g6(f(x))))

# get sum of p(inf | o=i) * p(o=i) over all values of the oocyst distribution for each plausible model
o   <- 1:1000
pmf <- dnbinom(o, mu = mALL, size = rrALL)

m1_const <- sum(pmf * m0_fun(o)) / sum(pmf * m1_raw(o))
m2_const <- sum(pmf * m0_fun(o)) / sum(pmf * m2_raw(o))

# x <- seq(1, 1000)
# m1_orig = m1(x)
# m2_orig = m2(x)
#
# m0_sum <- mean(sapply(x, m0))
#
# m1_sum <- mean(m1_orig)
# m2_sum <- mean(m2_orig)
#
# m1_const <- m0_sum / m1_sum # 1.135727
# m2_const <- m0_sum / m2_sum # 2.370668

m1_c <- function(x) ifelse(x == 0, 0, h1(g6(f(x))) * m1_const)
m2_c <- function(x) ifelse(x == 0, 0, h2(g6(f(x))) * m2_const)

m1_standardised = m1_c(x)
m2_standardised = m2_c(x)


# Check that p(inf) is never above 1
max(sapply(x, m1_c))
max(sapply(x, m2_c))

# Using the propagated samples from fits
# posterior_steps1and2 <- readRDS('stan_fitting/outputs/posterior_sims_steps1and2.rds')
# m1_orig_posterior <- data.frame(pinf = h1(x = posterior_steps1and2$spz_per_bite_mean), # spz_per_bite_mean is mean of lognormal distribution (can use the full predictive version with noise by using spz_per_bite)
#                                    o = posterior_steps1and2$oocysts)
# m2_orig_posterior <- data.frame(pinf = h2(posterior_steps1and2$spz_per_bite_mean), # spz_per_bite_mean is mean of lognormal distribution (can use the full predictive version with noise by using spz_per_bite)
#                                    o = posterior_steps1and2$oocysts)
# # ggplot() +
# #   geom_point(data = m1_orig_posterior, aes(x = o, y = pinf, color = 'm1')) +
# #   geom_point(data = m2_orig_posterior, aes(x = o, y = pinf, color = 'm2'))
# m1_by_o <- aggregate(pinf ~ o, data = m1_orig_posterior, FUN = mean)
# m2_by_o <- aggregate(pinf ~ o, data = m2_orig_posterior, FUN = mean)

test <- data.frame(oo = x,
                   m1_orig = m1_orig,
                   m2_orig = m2_orig,
                   b0  = pinf_b0,
                   m1_standardised = m1_standardised,
                   m2_standardised = m2_standardised)


ggplot(test)+
  geom_line(aes(x = x, y = m1_orig, color = 'm1', linetype = 'non-standardised'), linewidth = 1) +
  geom_line(aes(x = x, y = m2_orig, color = 'm2', linetype = 'non-standardised'), linewidth = 1) +
  geom_line(aes(x = x, y = m1_standardised, color = 'm1', linetype = 'standardised'), linewidth = 1) +
  geom_line(aes(x = x, y = m2_standardised, color = 'm2', linetype = 'standardised'), linewidth = 1) +
  # geom_point(aes(x = x1non0sonly, y = m1_orig, color = 'm1', linetype = 'non-standardised'), linewidth = 1) +
  # geom_point(aes(x = x1non0sonly, y = m2_orig, color = 'm2', linetype = 'non-standardised'), linewidth = 1) +
  # geom_point(aes(x = x1non0sonly, y = m1_standardised, color = 'm1', linetype = 'standardised'), linewidth = 1) +
  # geom_point(aes(x = x1non0sonly, y = m2_standardised, color = 'm2', linetype = 'standardised'), linewidth = 1) +
  geom_hline(aes(yintercept = b0, color = 'm0'), linewidth = 1) +
  scale_x_log10() +
  labs(x = 'oocysts', y = 'p inf', color = 'model') +
  # scale_x_continuous(breaks = x, limits = c(0,30)) +
  scale_y_continuous(limits = c(0,1)) +
  theme_bw() +
  theme(legend.position = c(0.7, 0.2))
# ggplot(test)+
#   geom_line(aes(x = oo, y = totalspz))+
#   # scale_y_log10() +
#   labs(x = 'oocysts', y = 'total spz') +
#   scale_x_continuous(breaks = x)
#
# ggplot(test)+
#   geom_line(aes(x = x, y = spzperbite, color = 'g3')) +
#   scale_y_log10() +
#   labs(x = 'oocysts', y = 'spz per bite')
#
# ggplot(test)+
#   geom_line(aes(x = x, y = pinf1, color = 'pinf m1')) +
#   geom_line(aes(x = x, y = pinf2, color = 'pinf m2')) +
#   geom_line(aes(x = x, y = b0, color = 'baseline')) +
#   scale_y_log10() +
#   labs(x = 'oocysts', y = 'p inf (non-scaled)') +
#   scale_x_continuous(breaks = x)






# Fitting code ----
# fitting to the estimated tba plus from the model functions above (this is our "data")
tra_grid <- seq(0.02, 1, 0.02)

# target function
# takes the parameters to fit (mk and k)
# then applies the 'calculate_TBA' function from malariasimulation

# function to simulate the 'truth' curve which we will then fit parameters to
# tba_plus_cl <- function(tra, model_fun, mu = mALL, k = rrALL, j = j_pos) {
#   mf    <- model_fun(j)
#   denom <- sum(dnbinom(j, size = k, mu = mu) * mf)
#   sapply(tra, function(t)
#     1 - sum(dnbinom(j, size = k, mu = mu * (1 - t)) * mf) / denom)
# }
#
# # check that joe's version from new_tba_plus.R and the one above are equal:
# source('stan_fitting/new_tba_plus.R')
# j_pos <- 1:5000
# g  <- function(o) 0.7 * o^3 / (o^3 + 2^3)   # Joe's g
#
# tra_test <- seq(0, 1, 0.2)
# new <- tba_plus_cl(tra_test, model_fun = g)    # first version, proportion
# joe <- sapply(tra_test, tba_plus, g = g) / 100
# all.equal(new, joe)                          # should be TRUE


# now that we know they are equal, can proceed with tba_plus()


# target function used in optim
target_fn <- function(par, truth){
  mx_fit <- par[1]
  k_fit  <- par[2]
  pred <- calculate_TBA(tra = tra_grid, mx = mx_fit, k = k_fit)#calculate_TBA(mx_fit, k_fit, tra_grid)
  sum((pred - truth)^2)
}

####

truth0 <- tba_plus(tra_grid, m0)
truth1 <- tba_plus(tra_grid, m1_c)#
fit_mk1 <- optim(par = log(c(46.7, 0.9)), # from https://github.com/mrc-ide/malariasimulation/blob/5f63ccd61c8e893892fd12e7580fc22a7c882285/R/parameters.R#L252
                 fn = function(lp) target_fn(exp(lp), truth = truth1),
                 method = "L-BFGS-B")#,
fit_mk1
mx_fit1 <- exp(fit_mk1$par[1])
k_fit1 <- exp(fit_mk1$par[2])
mx_fit1 #
k_fit1 #

truth2 <- tba_plus(tra_grid, m2_c)#
# plot(tra_grid, truth)
fit_mk2 <- optim(par = log(c(mALL, rrALL)),#c(46.7, 0.9),
                 fn = function(lp) target_fn(exp(lp), truth = truth2),
                 method = "L-BFGS-B")#,
# lower = c(1e-8, 1e-8),
# upper = c(Inf, Inf)) # or Nelder-Mead
fit_mk2
mx_fit2 <- exp(fit_mk2$par[1])
k_fit2 <- exp(fit_mk2$par[2])
mx_fit2 #0.0001570028
k_fit2 #2.049708e-05

fitted_params <- data.frame(model = c('m1','m2'),
                            m = c(mx_fit1, mx_fit2),
                            k = c(k_fit1, k_fit2))
saveRDS(fitted_params, 'stan_fitting/outputs/fitted_params_20261216.rds')

pred_m0 <- sapply(tra_grid, calculate_TBA, mx = mALL, k = rrALL)
pred_m1 <- sapply(tra_grid, calculate_TBA, mx = mx_fit1, k = k_fit1)
pred_m2 <- sapply(tra_grid, calculate_TBA, mx = mx_fit2, k = k_fit2)

results <- data.frame(
  tra = tra_grid,
  data_m0 = truth0,
  data_m1 = truth1,
  data_m2 = truth2,
  pred_m0 = pred_m0,
  pred_m1 = pred_m1,
  pred_m2 = pred_m2
) %>%
  pivot_longer(-tra,
               names_to = c('type', 'model'),
               names_pattern = "(.*)_(.*)",
               values_to = 'tbaextra')
saveRDS(results, 'stan_fitting/outputs/fitting_results_20261216.rds')

# Plot results (TRA-TBA+) in a nice way :)
tratba <- ggplot(results) +
  geom_line(data = results %>% filter(type == 'pred'),
            aes(x = tra, y = tbaextra, linetype = type, color = model), linewidth = 0.8) +
  geom_abline(slope = 1, intercept= 0, linetype = 'dashed') +
  geom_point(data = results %>% filter(type == 'data'),
             aes(x = tra, y = tbaextra, color = model)) +
  labs(x = 'TRA',
       y = 'TBA+',
       color = "Model",
       linetype = NULL,
       shape = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = 'bottom')

# Plot m1_c and m2_c curves (prob of BS infection as f(oocyst count))
prinf_oo <- data.frame(
  oocysts = x1non0sonly,
  pinf_m0 = sapply(x1non0sonly, m0),
  pinf_m1 = sapply(x1non0sonly, m1_c),
  pinf_m2 = sapply(x1non0sonly, m2_c)
) %>%
  pivot_longer(-oocysts,
               names_to = 'model',
               values_to = 'pinf')

ooprinf <- ggplot(prinf_oo,
                  aes(x = oocysts, y = pinf, color = model, group = model)) +
  geom_line() +
  geom_point() +
  labs(x = 'Oocyst count',
       y = 'P(inf)',
       color = 'Model') +
  scale_x_log10(limits = c(1,50)) +
  theme_bw(base_size = 12) +
  theme(legend.position = 'none')

pp <- cowplot::plot_grid(ooprinf, tratba  +
                           theme(legend.position = 'none'))
cowplot::plot_grid(pp, cowplot::get_legend(tratba),
                   ncol = 1,
                   rel_heights = c(1,0.1))
ggsave('stan_fitting/outputs/figure_fittedm1m2_20261216.png')

