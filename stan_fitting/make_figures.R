# Script to make plots for manuscript
# uses dataset processed in malsim_tbaplus.R script
#

# =============================================================================
# Publication figures: TBV oocyst -> infection models and epidemiological impact
#
#   Fig 1  Model figure       (a) oocyst distribution +/- TBV, (b) oocysts -> P(inf),
#                             (c) TRA -> TBA+
#   Fig 2  Epi figure         (a) cumulative incidence, (b) monthly cases averted,
#                             (c) cumulative cases averted, (d) PfPR2-10, (e) infectivity
#   Fig 3  Efficiency figure  (a) monthly and (b) cumulative cases averted per 1,000 doses
#   Table  End-of-horizon summary (CSV)
#
# Figs 2 and 3 are faceted: columns = who is vaccinated (tbv_ages), rows = age group
# whose cases are counted. y-axes are shared across columns within a row so the two
# vaccination strategies can be compared directly.
#
# Inputs : summarised results .rds from the scenario script (sum_all)
# Outputs: PNG (600 dpi) + PDF (vector) for each figure in `fig_dir`
# Needs  : dplyr, tidyr, ggplot2, patchwork, scales
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(cowplot)
})

# pull in calculate_TBA and tba_plus
source('M:/Kelly/postdoc_JoeC/pfs230/stan_fitting/utils.R')

# ---- 0. Configuration -------------------------------------------------------
input_rds <- 'stan_fitting/outputs/scenarios/summarized_allresults_pop100k_202061215_0draws_3mtbv_booster_newmodels_covrange_daily.rds'
fig_dir   <- 'stan_fitting/outputs/figures'
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

PNG_DPI      <- 600
FIG_TITLE    <- NULL      # e.g. 'Highly seasonal transmission, 80% coverage'
SHOW_CRI     <- FALSE     # TRUE once you run >1 parameter draw: adds 95% CrI ribbons
INSET_DIGITS <- 1         # decimal places (in %) for the Fig 1a inset

# Keep only scenarios whose id contains this text (so a re-run with more seasonalities /
# coverages does not mix them). Set to NULL to keep everything.
tbv_cov_to_plot <- 0.7 # in main plots, show only the scenario with this coverage

# tbv_ages value -> legend label (linetype)
TBV_LABELS <- c('5+'  = 'All ages 5+ vaccinated',
                'SAC' = 'School-aged children (5-15) vaccinated')
TBV_LINETYPES <- c('5+' = 'solid', 'SAC' = 'dashed')

AGE_GROUPS <- c('0-5', '0-200')        # age groups whose cases are plotted (facets)
AGE_LABELS <- c('Under 5y', 'All ages')

# ---- 1. Shared style --------------------------------------------------------
model_ids    <- c('m0', 'm1', 'm2')
lvl          <- c('none', model_ids)
model_labels <- c(none = 'No TBV',
                  m0   = 'm0',
                  m1   = 'm1',
                  m2   = 'm2')          # edit to match the manuscript wording
# Okabe-Ito (colour-blind safe); no-TBV in near-black
col_models   <- c(none = 'grey65', m0 = '#0072B2', m1 = '#D55E00', m2 = '#009E73')

scale_col_model <- function(breaks = lvl) {
  scale_colour_manual(values = col_models, breaks = breaks, limits = breaks,
                      labels = unname(model_labels[breaks]), name = NULL)
}
scale_fill_epi <- scale_fill_manual(
  values = c(col_models, 'Range across models' = 'grey55'),
  breaks = 'Range across models', name = NULL)
scale_lt_tbv <- scale_linetype_manual(
  values = TBV_LINETYPES, breaks = names(TBV_LABELS),
  labels = unname(TBV_LABELS), name = NULL)

theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.border     = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = 'grey92', linewidth = 0.25),
      axis.line        = element_line(colour = 'grey20', linewidth = 0.35),
      axis.ticks       = element_line(colour = 'grey20', linewidth = 0.35),
      axis.text        = element_text(colour = 'grey15'),
      axis.title       = element_text(colour = 'grey10'),
      strip.background = element_blank(),
      strip.text       = element_text(face = 'bold', size = base_size, hjust = 0),
      panel.spacing    = unit(0.6, 'lines'),
      legend.position  = 'bottom',
      legend.key       = element_blank(),
      legend.background = element_blank(),
      legend.key.size  = unit(0.4, 'cm'),
      legend.key.width = unit(0.9, 'cm'),
      legend.text      = element_text(size = base_size),
      plot.tag         = element_text(face = 'bold', size = base_size + 4),
      plot.title       = element_text(face = 'bold', size = base_size + 2),
      plot.margin      = margin(4, 6, 4, 4)
    )
}
theme_set(theme_pub())

save_fig <- function(p, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, '.png')), p, width = width, height = height,
         units = 'in', dpi = PNG_DPI, bg = 'white')
  pdf_dev <- if (isTRUE(capabilities('cairo'))) grDevices::cairo_pdf else 'pdf'
  ggsave(file.path(fig_dir, paste0(name, '.pdf')), p, width = width, height = height,
         units = 'in', device = pdf_dev)
}

# =============================================================================
# FIGURE 1: MODEL FIGURE
# =============================================================================
# ---- 1a. Model definitions (copied from the fitting script) ------------------
mALL    <- 0.000157     # Bompard NB mean (oocysts per mosquito, zeros included)
rrALL   <- 0.00000495   # Bompard NB dispersion (size)
pinf_b0 <- 0.590076     # b0 from mrc-ide/deterministic-malaria-model, model_parameters.R

# fitted parameters for the oocyst -> SPZ -> P(infection) chain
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

# (i) oocysts -> total SPZ
f <- function(x,
              beta  = step1pars['beta', 'mean'],
              alpha = step1pars['alpha', 'mean']) beta * x / (1 + x / alpha)

# (ii) total SPZ -> SPZ per bite
g6 <- function(x,
               floor_p = step2pars['floor_p', 'mean'],
               mult    = step2pars['mult', 'mean'],
               scale   = step2pars['scale', 'mean']) x * (floor_p + mult * 1 / (1 + x / scale))

# (iii) SPZ per bite -> P(B-S infection)
h1 <- function(x, ceiling = 0.7,  c50 = 1500, n = 3) ceiling * (x^n / (x^n + c50^n))
h2 <- function(x, ceiling = 0.95, c50 = 2250, n = 8) ceiling * (x^n / (x^n + c50^n))

m0 <- function(x, b0 = pinf_b0) ifelse(x > 0, b0, 0)
m1_raw <- function(x) ifelse(x == 0, 0, h1(g6(f(x))))   # f -> g6 -> h1
m2_raw <- function(x) ifelse(x == 0, 0, h2(g6(f(x))))   # f -> g6 -> h2

# old:
# f2 <- function(x, beta = 10263.54, alpha = 29.95) beta * x / (1 + x / alpha)
# g3 <- function(x, a = 49.61, b = 4980.93, c = 10143.51) a + b * (x^2 / (x^2 + c^2))
# g6 <- function(x, floor_p = 0, mult = 0.05, scale = 34289.7) x * (floor_p + mult * 1 / (1 + x / scale))
# h  <- function(x, baselineprob = 0.01, halfsat = 1000, steep = 1.5) {
#   baselineprob + (pinf_b0 - baselineprob) * (x^steep / (x^steep + halfsat^steep))
# }
#
# m0 <- function(x, b0 = pinf_b0) ifelse(x > 0, b0, 0)
# m1_raw <- function(x) ifelse(x == 0, 0, h(g3(f2(x, beta = 15000), a = 600, b = 1000, c = 20000),
#                                           steep = 1.8, baselineprob = 0.05, halfsat = 3000))
# m2_raw <- function(x) ifelse(x == 0, 0, h(g6(f2(x, beta = 35000), mult = 0.1, scale = 35000),
#                                           steep = 7, baselineprob = 0.01, halfsat = 2200))

# The Bompard NB is so over-dispersed that ~99.998% of mosquitoes have 0 oocysts, so the
# distribution is shown for oocyst-POSITIVE mosquitoes. A TBV with TRA t thins oocysts
# binomially, which keeps the NB form: O_tbv ~ NB(mean = mu*(1-t), size = k).
# Using the analytic PMF avoids the Monte-Carlo noise of sampling 2e7 mosquitoes.
j_max  <- 1000
j_vals <- 0:j_max
j_pos  <- 1:j_max

pmf <- dnbinom(j_pos, mu = mALL, size = rrALL)

m1_const <- sum(pmf * m0(j_pos)) / sum(pmf * m1_raw(j_pos))
m2_const <- sum(pmf * m0(j_pos)) / sum(pmf * m2_raw(j_pos))

m1_c <- function(x) ifelse(x == 0, 0, h1(g6(f(x))) * m1_const)
m2_c <- function(x) ifelse(x == 0, 0, h2(g6(f(x))) * m2_const)

# Scale m1/m2 so every model has the same mean P(inf) as m0 over the oocyst distribution
model_funs <- list(m0 = m0, m1 = m1_c, m2 = m2_c)
if (any(m1_c(j_pos) > 1) || any(m2_c(j_pos) > 1)) warning('P(inf) exceeds 1 for m1 and/or m2')


# ---- Figure 1 ------------------------------

# ---- Panel a: oocyst distribution from Joe ---------------------
df_NB <- readRDS('stan_fitting/outputs/pmf_tbv.rds') %>%
  rename(pmf_tra0 = pmf, cmf_tra0 = cmf) %>%   # base cols = the no-tra (notbv) case
  pivot_longer(
    cols = -o,
    names_to = c(".value", "tra"),
    names_sep = "_tra",
    names_transform = list(tra = as.integer)
  ) %>%
  mutate(
    tra = factor(tra, levels = c("0", "30", "60", "90"),
                 labels = c("No TBV", "TRA = 30%", "TRA = 60%", "TRA = 90%")))

tbvcov_cols <- c('black', colorRampPalette(c('#AEA5E3','#4031A0'))(4))

# one row per oocyst count, one column per TRA group (g1 = No TBV, g2 = 30%, g3 = 60%, g4 = 90%)
bands <- df_NB %>%
  mutate(g = as.integer(tra)) %>%          # factor levels: No TBV, 30, 60, 90
  select(o, g, cmf) %>%
  pivot_wider(names_from = g, names_prefix = 'g', values_from = cmf)

p_a <- ggplot(df_NB) +
  # geom_ribbon(data = bands, aes(x = o, ymin = 0, ymax = g1), fill = tbvcov_cols[5], alpha = 0.075) +
  geom_ribbon(data = bands, aes(x = o, ymin = g1, ymax = g2), fill = tbvcov_cols[2], alpha = 0.4) +
  geom_ribbon(data = bands, aes(x = o, ymin = g2, ymax = g3), fill = tbvcov_cols[3], alpha = 0.4) +
  geom_ribbon(data = bands, aes(x = o, ymin = g3, ymax = g4), fill = tbvcov_cols[4], alpha = 0.4) +
  geom_vline(aes(xintercept = 0), color = 'grey70', linetype = 2) +
  geom_line(aes(x = o, y = cmf, color = tra), linewidth = 0.7) +
  # geom_point(aes(x = o, y = cmf, color = tra),
  #            shape = 21, fill = 'white', size = 1.3, stroke = 0.5) +
  labs(x = 'Oocyst count',
       y = 'Cumulative mass function',
       color = NULL) +
  scale_color_manual(values = tbvcov_cols,#c('black','slateblue','orange','orchid'),
                     labels = c('No TBV','TRA = 30%','TRA = 60%','TRA = 90%')) +
  scale_x_continuous(limits = c(0,30), expand = expansion(mult = c(0.03, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  annotate('text', x = 14, y = df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 30%',]$cmf, colour = tbvcov_cols[2],#'slateblue',
           size = 2.5,
           label = paste0(round(100*df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 30%',]$cmf),'% of transmission\nevents blocked')) +
  annotate('text', x = 14, y = df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 60%',]$cmf, colour = tbvcov_cols[3],#'orange',
           size = 2.5,
           label = paste0(round(100*df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 60%',]$cmf),'% of transmission\nevents blocked')) +
  annotate('text', x = 14, y = df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 90%',]$cmf, colour = tbvcov_cols[4],#'orchid',
           size = 2.5,
           label = paste0(round(100*df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 90%',]$cmf),'% of transmission\nevents blocked')) +
  annotate('segment', xend = 0.3, x = 8, y = df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 30%',]$cmf,
           'color' = tbvcov_cols[2],#'slateblue',
           arrow = arrow(length = unit(0.2, "cm"), type = 'closed')) +
  annotate('segment', xend = 0.3, x = 8, y = df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 60%',]$cmf,
           'color' = tbvcov_cols[3],#'orange',
           arrow = arrow(length = unit(0.2, "cm"), type = 'closed')) +
  annotate('segment', xend = 0.3, x = 8, y = df_NB[df_NB$o == 0 & df_NB$tra=='TRA = 90%',]$cmf,
           'color' = tbvcov_cols[4],#'orchid',
           arrow = arrow(length = unit(0.2, "cm"), type = 'closed')) +
  theme(legend.position = c(0.72,0.42),
        legend.text = element_text(size = 9))


# ---- Panel b: oocyst count -> P(infection) -----------------------------------
x_grid  <- 1:30
pinf_df <- tibble(oocysts = x_grid,
                  m0 = m0(x_grid),
                  m1 = m1_c(x_grid),
                  m2 = m2_c(x_grid)) %>%
  pivot_longer(-oocysts, names_to = 'model', values_to = 'pinf') %>%
  mutate(model = factor(model, levels = lvl))

cdf <- cumsum(w)
q05 <- j_pos[which(cdf >= 0.05)[1]]
q95 <- j_pos[which(cdf >= 0.95)[1]]

p_b <- ggplot(pinf_df, aes(x = oocysts, y = pinf, colour = model)) +
  # annotate('rect', xmin = q05, xmax = q95, ymin = -Inf, ymax = Inf, fill = 'grey85', alpha = 0.5) +
  # annotate('text', x = sqrt(q05 * q95), y = Inf, vjust = 1.3, size = 2.1, colour = 'grey30',
  #          lineheight = 0.9, label = 'central 90% of\noocyst-positive\nmosquitoes') +
  geom_line(linewidth = 0.7) +
  # geom_point(shape = 21, fill = 'white', size = 1.3, stroke = 0.5) +
  scale_col_model(model_ids) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.06))) +
  labs(x = 'Oocyst count (log scale)', y = 'P(infection | oocyst count)') +
  theme(legend.position = 'none')

# ---- Panel c: TRA -> TBA+ ------------------------------------------------------
# Mechanistic TBA+ for each model (exact expectation over the oocyst distribution)
# tba_plus <- function(tra, model_fun, mu = mALL, k = rrALL) {
#   mf    <- model_fun(j_pos)
#   denom <- sum(dnbinom(j_pos, size = k, mu = mu) * mf)
#   sapply(tra, function(t) 1 - sum(dnbinom(j_pos, size = k, mu = mu * (1 - t)) * mf) / denom)
# }


# (m, k) passed to malariasimulation
# the third ones in the list below are from the dnbinom exact solution using tba_plus() isntead of the rnbinom draws - wrong i think (but extremely similar output to below)
# second ones in list now are those fitted to sims with 20 reps in tbaplus_fitting.R script
fitted_pars <- readRDS('stan_fitting/outputs/fitted_params_20261216.rds')
model_pars <- tibble(model = model_ids,
                     m = c(mALL, fitted_pars[fitted_pars$model=='m1',]$m, fitted_pars[fitted_pars$model=='m2',]$m),#0.1829639,8.392452e-05),#3.088107e-05, 8.257316e-05),  #6.902878e-06, 7.209415e-05),
                     k = c(rrALL, fitted_pars[fitted_pars$model=='m1',]$k, fitted_pars[fitted_pars$model=='m2',]$k))#0.009642682,9.259975e-06))#1.648756e-06, 9.411515e-06))#4.633258e-07, 1.077945e-05))

tra_fine <- seq(0, 1, 0.01)
tra_pts  <- seq(0.05, 0.95, 0.05)

tba_fit <- bind_rows(lapply(model_ids, function(id) {
  pr <- model_pars[model_pars$model == id, ]
  tibble(model = id, tra = tra_fine, tba = calculate_TBA(tra_fine, pr$m, pr$k))
})) %>% mutate(model = factor(model, levels = lvl))

tba_pts <- bind_rows(lapply(model_ids, function(id) {
  tibble(model = id,
         tra = tra_pts,
         tbaextra = tba_plus(tra_pts, model_funs[[id]]))
})) %>% mutate(model = factor(model, levels = lvl))
# tba_pts <- readRDS('stan_fitting/outputs/fitting_results.rds') %>%
#   filter(type == 'data')

p_c <- ggplot() +
  geom_abline(slope = 1, intercept = 0, linetype = 'dashed', colour = 'grey40', linewidth = 0.4) +
  geom_line(data = tba_fit, aes(x = tra, y = tba, colour = model), linewidth = 0.7) +
  # geom_point(data = tba_pts, aes(x = tra, y = tbaextra, colour = model),
  #            shape = 21, fill = 'white', size = 1.3, stroke = 0.5) +
  annotate('text', x = 0.30, y = 0.40, label = 'TBA+ = TRA', size = 2.2, colour = 'grey35', hjust = 0.5) +
  annotate('text', x = 0.02, y = 0.99, hjust = 0, vjust = 1, size = 2.1, colour = 'grey30', lineheight = 0.95,
           label = 'points: discrete model\nlines: NegBin fit') +
  scale_col_model(model_ids) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = 'Transmission-reducing activity (TRA)',
       y = 'Transmission-blocking activity (TBA+)')

# shared legend, taken from p_c (b and c use the same colour scale)
leg <- cowplot::get_legend(p_c + theme(legend.position = 'bottom'))

p_b_nl <- p_b + theme(legend.position = 'none')
p_c_nl <- p_c + theme(legend.position = 'none')

fig1 <- wrap_plots(p_a, p_b_nl, p_c_nl,
                   wrap_elements(full = leg, ignore_tag = TRUE),
                   design  = 'ABC\n#DD',
                   heights = c(1, 0.1)) +
  plot_annotation(tag_levels = 'a')
# fig1 <- wrap_plots(p_a, p_b, p_c,
#                    design = 'ABC',
#                    heights = c(1, 1.1)) +#p_a,
#   plot_annotation(tag_levels = 'a') +
#   theme(legend.position = 'bottom')
print(fig1)
save_fig(fig1, 'Fig1_oocyst_model', width = 11, height = 5)#width = 7.2, height = 6.4)


# =============================================================================
# FIGURES 2 & 3: EPIDEMIOLOGICAL IMPACT
# =============================================================================
#   Figs 2 and 3: one multi-panel figure per vaccinated group, ONE coverage
#                 (tbv_cov_to_plot): monthly incidence, cumulative incidence,
#                 cumulative cases averted, PfPR2-10
#   Fig 4:        final cumulative cases averted (per 1,000 people and per 1,000 doses)
#                 against coverage, using ALL coverages
# =============================================================================
sum_all <- readRDS(input_rds)

# ---- One tidy table with every coverage; yrs = years since the primary dose -------
all_df <- sum_all %>%
  filter(age_group %in% AGE_GROUPS, tbv_ages %in% names(TBV_LABELS)) %>%
  mutate(age_lab  = factor(as.character(age_group), levels = AGE_GROUPS, labels = AGE_LABELS),
         tbv_ages = factor(tbv_ages, levels = names(TBV_LABELS)),
         model    = factor(model, levels = lvl),
         yrs      = time - tbv_timing / 365)  %>%            # tbv_timing is days from sim start (time is in years)
  filter(time <= (tbv_timing/365 + 3))

# ---- Filter to only the coverage used in Figs 2 and 3 -----------------------------------------
main_df <- all_df %>% filter(tbv_coverage == tbv_cov_to_plot)
stopifnot(nrow(main_df) > 0,
          n_distinct(main_df$scenario) == length(TBV_LABELS))   # one scenario per vaccinated group

# ---- Shared plot pieces ----------------------------------------------------------------
facet_age <- facet_wrap(~age_lab, ncol = 1, scales = 'free_y')
xs        <- scale_x_continuous(limits = c(-1, 3.5), breaks = -1:3)
xlab_yrs  <- 'Years since completion of TBV primary series'
vlines    <- list(geom_vline(xintercept = 0, linetype = 'dashed', colour = 'grey45', linewidth = 0.3),  # primary
                  geom_vline(xintercept = 1, linetype = 'dotted', colour = 'grey45', linewidth = 0.3),  # booster
                  geom_vline(xintercept = 2, linetype = 'dotted', colour = 'grey45', linewidth = 0.3))  # booster

# Make dataset of final values and calculate percent of cases averted for each model relative to the baseline of no vaccination

# last month of follow-up, one row per model x age group (used for the labels).
# Labels show the INCREMENT each model adds over the one below it (m0: its own %, m1: m1 - m0,
# m2: m2 - m1), placed in the middle of the matching band. Percentages are rounded first
# so the labels add up to the rounded totals.
final_df <- all_df %>%
  group_by(tbv_coverage, tbv_months_before_peak, tbv_ages, model, age_lab) %>%
  slice_max(time, n = 1, with_ties = FALSE) %>%      # last month of follow-up
  mutate(perc_averted = round(cumul_ca_clinical_med / cumul_clinical_baseline_med, 3)) %>%
  ungroup()

# ---- Figures 2 and 3 ---------------------------------------------------------------------
make_epi_fig <- function(ages_vaccinated) {

  final <- final_df %>%
    filter(tbv_ages == ages_vaccinated) %>%
    filter(tbv_coverage == tbv_cov_to_plot) %>%
    arrange(age_lab, model) %>%                      # model factor order: m0, m1, m2
    group_by(age_lab) %>%
    mutate(pct_inc   = round(perc_averted*100 - lag(perc_averted*100, default = 0), 2),
           y_lo      = lag(cumul_ca_clinical_med, default = 0),
           y_mid     = (y_lo + cumul_ca_clinical_med) / 2,
           label     = ifelse(model == 'm0', paste0(pct_inc, '%'), paste0('+', pct_inc, '%'))) %>%
    ungroup()

  # one row per time point with m0, m1, m2 side by side (for the ribbons)
  dv <- main_df %>% filter(tbv_ages == ages_vaccinated)
  bands <- dv %>%
    select(yrs, age_lab, model, cumul_ca_clinical_med) %>%
    pivot_wider(names_from = model, values_from = cumul_ca_clinical_med)

  # No-TBV counterfactual is the same in every model row, so take it from m0
  none <- dv %>%
    filter(model == 'm0') %>%
    mutate(model              = factor('none', levels = lvl),
           clinical_med       = clinical_baseline_med,
           cumul_clinical_med = cumul_clinical_baseline_med,
           lm_prevalence_2_10_med = lm_prevalence_2_10_baseline_med)
  # models are identical before the vaccine: draw them only from just before TBV onwards
  inc <- bind_rows(none, dv) %>% filter(model == 'none' | yrs >= 0)

  p_a <- ggplot(inc, aes(x = yrs, y = clinical_med, colour = model)) +
    vlines + geom_line(linewidth = 0.55) +
    facet_age + xs + scale_col_model() +
    labs(x = xlab_yrs, y = 'Daily incidence\n(cases per 1,000)') +
    theme(legend.position = 'none')

  p_b <- ggplot(inc, aes(x = yrs, y = cumul_clinical_med, colour = model)) +
    vlines + geom_line(linewidth = 0.55) +
    facet_age + xs + scale_col_model() +
    labs(x = xlab_yrs, y = 'Cumulative incidence\n(cases per 1,000)') +
    theme(legend.position = 'none')

  p_c <- ggplot(filter(dv, yrs >= 0), aes(x = yrs, y = cumul_ca_clinical_med, colour = model)) +
    geom_ribbon(data = bands, inherit.aes = FALSE, alpha = 0.25,
                aes(x = yrs, ymin = 0, ymax = m0), fill = col_models[['m0']]) +
    geom_ribbon(data = bands, inherit.aes = FALSE, alpha = 0.25,
                aes(x = yrs, ymin = pmin(m0, m1), ymax = pmax(m0, m1)), fill = col_models[['m1']]) +
    geom_ribbon(data = bands, inherit.aes = FALSE, alpha = 0.25,
                aes(x = yrs, ymin = pmin(m1, m2), ymax = pmax(m1, m2)), fill = col_models[['m2']]) +
    geom_hline(yintercept = 0, colour = 'grey55', linewidth = 0.3) +
    vlines + geom_line(linewidth = 0.55) +
    geom_text(data = final,
              show.legend = FALSE, hjust = 0, size = 2.5, fontface = 'bold',
              aes(x = yrs + 0.05, y = y_mid, label = label)) +#scales::percent(perc_averted, accuracy = 1))) +
    facet_age + xs + scale_col_model() +
    labs(x = xlab_yrs, y = 'Cumulative cases averted\nper 1,000 (vs no TBV)') +
    theme(legend.position = 'none')

  # Prevalence is population-wide: use the all-ages rows; pre-vaccine stretch drawn once as 'No TBV'
  prev <- dv %>% filter(age_group == '0-200')
  prev <- bind_rows(prev %>% filter(model == 'm0') %>%
                      mutate(model = factor('none', levels = lvl),
                             lm_prevalence_2_10_med = lm_prevalence_2_10_baseline_med),
                    prev %>% filter(yrs >= 0))

  p_d <- ggplot(prev, aes(x = yrs, y = lm_prevalence_2_10_med, colour = model)) +
    vlines + geom_line(linewidth = 0.55) +
    annotate('text', x = 0.03, y = Inf, label = 'Primary series', hjust = 0, vjust = 1.5, size = 2.5, colour = 'grey30') +
    annotate('text', x = 1.03, y = Inf, label = 'Booster',        hjust = 0, vjust = 1.5, size = 2.5, colour = 'grey30') +
    xs + scale_col_model() +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.08))) +
    labs(x = xlab_yrs, y = 'LM PfPR2\u201310')

  patchwork::wrap_plots(p_a, #p_b,
                        p_c, p_d,
             design = 'AABB\nAABB\nAABB\nCCCC', guides = 'collect') +
    patchwork::plot_annotation(tag_levels = 'a') +
    theme(legend.position = 'bottom')
}

fig2 <- make_epi_fig('SAC')
print(fig2)
save_fig(fig2, 'Fig2_epi_SAC', width = 12, height = 7.6)

fig3 <- make_epi_fig('5+')
print(fig3)
save_fig(fig3, 'Fig3_epi_5plus', width = 12, height = 7.6)

# ---- Figure 4: final cumulative impact vs coverage (all coverages) ------------------------
cov_panel <- function(ycol, ylab) {
  ggplot(final_df, aes(x = tbv_coverage, y = .data[[ycol]], colour = model, linetype = tbv_ages)) +
    geom_hline(yintercept = 0, colour = 'grey55', linewidth = 0.3) +
    geom_line(linewidth = 0.55) +
    geom_point(shape = 21, fill = 'white', size = 1.3, stroke = 0.5, show.legend = FALSE) +
    facet_age + scale_col_model(model_ids) + scale_lt_tbv +
    scale_x_continuous(breaks = sort(unique(final_df$tbv_coverage)),
                       labels = scales::percent_format(accuracy = 1)) +
    labs(x = 'Vaccination coverage', y = ylab)
}

fig4 <- wrap_plots(cov_panel('cumul_ca_clinical_med',        'Cumulative cases averted\nper 1,000 people'),
                   cov_panel('cumul_ca_clinical_perdose_med', 'Cumulative cases averted\nper 1,000 doses'),
                   guides = 'collect') +
  plot_annotation(tag_levels = 'a') &
  theme(legend.position = 'bottom')
print(fig4)
save_fig(fig4, 'Fig4_impact_vs_coverage', width = 10, height = 6)

# ---- Summary table (final values, every coverage) ------------------------------------------
summary_tbl <- final_df %>%
  transmute(coverage = tbv_coverage, vaccinated = tbv_ages, age_group = age_lab, model,
            cases_averted_per_1000       = round(cumul_ca_clinical_med, 1),
            cases_averted_per_1000_doses = round(cumul_ca_clinical_perdose_med, 2)) %>%
  arrange(vaccinated, age_group, model, coverage)
write.csv(summary_tbl, file.path(fig_dir, 'Table_summary_end_of_horizon.csv'), row.names = FALSE)
View(summary_tbl)
