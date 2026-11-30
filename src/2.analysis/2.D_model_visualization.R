################################################################################
# Author: Gabriele Midolo
# Email: midolo@fzp.czu.cz
################################################################################
# Description: Plot figures of brms models (main and SI figures); and describe
#              the results with back-transformation for better interpretation

# NOTE: The code in section #7 was refined by Claude (AI) (Sonnet 5.5),
#       particularly the function of section #2 of ./src/utils.R
#       The code and results were checked by the author (Gabriele Midolo)
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(bayestestR)
  library(brms)
  library(cowplot)
  library(ggridges)
  library(ggalluvial)
  library(scales)
  library(ggtext)
})

source('src/utils.R')

if(!dir.exists('fig')){dir.create('fig')}

# load data
dat <- read_csv('data/model_data/model_input_data.csv', show_col_types = FALSE) %>%
  mutate(
    delta_CA = grassland_ca_2023 - grassland_ca_1870,
    delta_NP = grassland_np_2023 - grassland_np_1870,
    log_area_ratio = log10(rsrv_plot_size / historic_plot_size),
    historic_plot_size_log = log10(historic_plot_size),
    protected = factor(pa_site, levels = c(0, 1), labels = c('unprotected', 'protected')),
    protected_restricted = factor(pa_site_restrict, levels = c(0, 1), labels = c('unprotected', 'protected')),
    country = factor(country, levels = c('AT', 'CZSK'))
  )

pth2models <- 'data/output_brms_models'

# colors for habitats:
#palette.colors(palette = "Okabe-Ito") %>% show_col()
color_dry = '#E69F00' ; color_mesic = '#009E73'; color_wet = '#0072B2'

# 1. Response Distributions ####

panel_labels <- c(
  'logRR_S' = 'bold(Species~Richness~Change~(logRR[S]))',
  'jaccard' = 'bold(Compositional~Dissimilarity~(Jaccard))',
  'diff.CM_N' = 'bold(Mean~Nutrient~Indicator~Change~(Delta*CM[N]))',
  'diff.CM_M' = 'bold(Mean~Moisture~Indicator~Change~(Delta*CM[M]))'
)

hist_base <- dat %>%
  select(plot_id, historic_grassland_type, logRR_S, jaccard, diff.CM_N, diff.CM_M) %>%
  pivot_longer(cols = c(logRR_S, jaccard, diff.CM_N, diff.CM_M), 
               names_to = 'response', values_to = 'value') %>%
  filter(!is.na(value))

# prep data
hist_full <- hist_base %>% mutate(group = 'Full')
hist_hab  <- hist_base %>% mutate(group = historic_grassland_type)
hist_data <- bind_rows(hist_full, hist_hab)

# calculate sample sizes
hist_labels <- hist_data %>%
  group_by(response, group) %>%
  summarise(n = n(), .groups = 'drop') %>%
  mutate(group_label = paste0(group, ' (n=', n, ')'))

# join labels and order 
hist_data <- hist_data %>%
  left_join(hist_labels, by = c('response', 'group')) %>%
  mutate(
    group = factor(group, levels = c('Wet', 'Mesic', 'Dry', 'Full')),
    group_label = fct_reorder(group_label, as.numeric(group)),
    response_label = factor(response, levels = names(panel_labels))
  )

# calculate means
hist_stats <- hist_data %>%
  group_by(response_label, group, group_label) %>%
  summarise(mean_ci(value), .groups = 'drop')

ridge_scale <- 1.2 

get_density <- function(value, response) {
  if (unique(response) == 'jaccard') {
    density(value, n = 512, from = 0, to = 1)
  } else {
    density(value, n = 512)
  }
}

dens_list <- hist_data %>%
  group_by(response_label, group, group_label) %>%
  summarise(dens = list(get_density(value, response)), .groups = 'drop') %>%
  mutate(peak_height = map_dbl(dens, ~ max(.x$y))) %>%
  select(-dens)

panel_scale <- dens_list %>%
  group_by(response_label) %>%
  summarise(panel_max = max(peak_height), .groups = 'drop')

dens_list <- dens_list %>%
  left_join(panel_scale, by = 'response_label') %>%
  mutate(rel_peak = peak_height / panel_max)  # 0-1: height vs. tallest curve in panel

hist_stats <- hist_stats %>%
  left_join(dens_list %>% select(response_label, group, rel_peak),
            by = c('response_label', 'group')) %>%
  mutate(y_num = as.numeric(group_label) + rel_peak * ridge_scale)

vline_data <- data.frame(
  response_label = factor(c('logRR_S', 'diff.CM_N', 'diff.CM_M'), levels = names(panel_labels)),
  xint = 0
)

pal <- c('Full' = '#333333', 'Dry' = color_dry, 'Mesic' = color_mesic, 'Wet' = color_wet)

pHist_raw <- ggplot(hist_data, aes(x = value, y = group_label, fill = group, color = group)) +
  geom_vline(data = vline_data, aes(xintercept = xint), color = 'grey30', linewidth = 0.8) +
  geom_density_ridges(
    aes(height = after_stat(density)),
    stat = 'density', trim = TRUE,
    alpha = 0.85, scale = ridge_scale, rel_min_height = 0.01
  ) +
  geom_point(
    data = hist_stats, aes(x = mean, y = y_num, fill = group), shape = 21,
    inherit.aes = FALSE, size = 3
  ) +
  facet_wrap(~response_label, scales = 'free_x', ncol = 2,
             labeller = as_labeller(panel_labels, label_parsed))+
  scale_fill_manual(values = pal, guide = 'none') +
  scale_color_manual(values = pal, guide = 'none') +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(size = 12, margin = margin(b = 10)),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(linetype = 'dashed', color = 'grey80'),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(color = 'black', size = 10),
    axis.text.x = element_text(color = 'black')
  )

pHist_raw
ggsave('fig/fig.2b_ridge.pdf', pHist_raw, width = 8, height = 4.5, device = cairo_pdf)


# 2. Habitat transitions (alluvial plots) ####

# transition summary
trans_summary <- dat %>%
  mutate(
    historic_grassland_type = if_else(historic_grassland_type == 'NotGrassland', 'Others', historic_grassland_type),
    rsrv_grassland_type   = if_else(rsrv_grassland_type == 'NotGrassland', 'Others', rsrv_grassland_type)
  ) %>%
  mutate(
    historic_grassland_type = factor(historic_grassland_type, levels = c('Dry', 'Mesic', 'Wet', 'Others')),
    rsrv_grassland_type   = factor(rsrv_grassland_type, levels = c('Dry', 'Mesic', 'Wet', 'Others'))
  ) %>%
  count(historic_grassland_type, rsrv_grassland_type, country) %>%
  drop_na()

trans_summary$country <- ifelse(trans_summary$country == 'AT', 'Austria', 'Czech Rep - Slovakia')

# Plot with matching stratum colors
allu_plot <- ggplot(trans_summary, 
       aes(axis1 = historic_grassland_type, 
           axis2 = rsrv_grassland_type, 
           y = n)) +
  geom_alluvium(aes(fill = historic_grassland_type), 
                width = 1/4, alpha = 0.7, curve_type = 'cubic') +
  geom_stratum(aes(fill = after_stat(stratum)), 
               width = 1/4, color = 'black') +
  geom_text(stat = 'stratum', aes(label = after_stat(stratum))) +
  scale_x_discrete(limits = c('Historical', 'Resurvey'), expand = c(0.1, 0.1)) +
  scale_fill_manual(values = c('Dry' = color_dry, 'Mesic' = color_mesic, 'Wet' = color_wet,'Others' = 'grey70')) +
  theme_minimal() +
  labs(
    title = 'Transitions of Grassland Habitat Types',
    x = 'Survey Period',
    y = 'No. Plots'
  ) +
  theme(
    legend.position = 'none',
    strip.text = element_text(size = 12, face = 'bold'),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.x = element_blank(), 
    axis.text.x = element_text(size = 12, face = 'italic')
  ) +
  facet_wrap(~country, scales = 'free')

allu_plot
ggsave('fig/fig.2a_alluvial.pdf', allu_plot, width = 7, height = 5, device = cairo_pdf)


# 3. Main Model Coefficients ####
pg_simplemodels <- plot_multi_brms_coefs(
  full_A = brms_name('m1_lnRR_S.rds'), dry_A = brms_name('m1_lnRR_S_Dry.rds'), mesic_A = brms_name('m1_lnRR_S_Mesic.rds'), wet_A = brms_name('m1_lnRR_S_Wet.rds'), 
  full_B = brms_name('m2_jaccard.rds'), dry_B = brms_name('m2_jaccard_Dry.rds'), mesic_B = brms_name('m2_jaccard_Mesic.rds'), wet_B = brms_name('m2_jaccard_Wet.rds'), 
  full_C = brms_name('m3_CM_N.rds'), dry_C = brms_name('m3_CM_N_Dry.rds'), mesic_C = brms_name('m3_CM_N_Mesic.rds'), wet_C = brms_name('m3_CM_N_Wet.rds'),
  full_D = brms_name('m4_CM_M.rds'), dry_D = brms_name('m4_CM_M_Dry.rds'), mesic_D = brms_name('m4_CM_M_Mesic.rds'), wet_D = brms_name('m4_CM_M_Wet.rds'),
  title_A = '**A** Species Richness Change',
  title_B = '**B** Compositional Dissimilarity',
  title_C = '**C** Mean Nutrient Indicator Change',
  title_D = '**D** Mean Moisture Indicator Change',
  color_dry = color_dry, color_mesic = color_mesic, color_wet = color_wet
)
pg_simplemodels
# ggsave('fig/fig.3.pdf',    pg_simplemodels, width = 7.45, height = 8.2, device = cairo_pdf) # the version in the MS had the legend modified with Inkscape
ggsave('fig/FIGURE_3.png', pg_simplemodels, width = 7.45, height = 8.2, bg = 'white', dpi = 600)


# 4. Conditional Interactions ####
m1i <- read_rds(brms_name('m1i_lnRR_S.rds'))
m2i <- read_rds(brms_name('m2i_jaccard.rds'))
m4i <- read_rds(brms_name('m4i_CM_M.rds'))

piA <- plot_brms_condeffect(
  model = m1i, effect = 'timespan:gs_temp_change_decade', dat = dat,
  x_var = 'gs_temp_change_decade', group_var = 'timespan',
  x_label = 'Warming 1979-2021 (°C/decade)',
  #y_label = expression(logRR[S]),
  y_label = bquote(log[10](S[resurvey] / S[historical])),
  group_label = 'Timespan (years)', new_pal = c('grey80', 'grey40', 'black'),
  alpha.point = .5, title = 'Species Richness Change', subtitle = 'Warming × Timespan'
) + geom_hline(yintercept = 0, linetype = 2, color = 'grey50', linewidth = 0.4) 

piB <- plot_brms_condeffect(
  model = m2i, effect = 'timespan:protected_restricted', dat = dat,
  x_var = 'timespan', group_var = 'protected_restricted',
  x_label = 'Timespan (years)', y_label = 'Jaccard dissimilarity',
  group_label = 'Protected areas', title = 'Compositional Dissimilarity',
  subtitle = 'Protected areas × Timespan', alpha.point = .4
)

piC <- plot_brms_condeffect(
  model = m4i, effect = 'timespan:protected_restricted', dat = dat,
  x_var = 'timespan', group_var = 'protected_restricted',
  x_label = 'Timespan (years)', y_label = expression(Delta * CM[M]),
  group_label = 'Protected areas', title = 'Mean Moisture Indicator Change',
  subtitle = 'Protected areas × Timespan', alpha.point = .4
) + geom_hline(yintercept = 0, linetype = 2, color = 'grey50', linewidth = 0.4)

pi_grd <- plot_grid(piA, piB, piC, labels = paste0('   ', LETTERS[1:3]), nrow = 1)
pi_grd
ggsave('fig/fig.4.pdf', pi_grd, device = cairo_pdf, width = 10.5, height = 4)


# 5. Supplementary Figures ####

# SI: Interaction Models Overview
pgsimplemodels_interaction <- plot_multi_brms_coefs(
  full_A = brms_name('m1i_lnRR_S.rds'), dry_A = brms_name('m1i_lnRR_S_Dry.rds'), mesic_A = brms_name('m1i_lnRR_S_Mesic.rds'), wet_A = brms_name('m1i_lnRR_S_Wet.rds'), 
  full_B = brms_name('m2i_jaccard.rds'), dry_B = brms_name('m2i_jaccard_Dry.rds'), mesic_B = brms_name('m2i_jaccard_Mesic.rds'), wet_B = brms_name('m2i_jaccard_Wet.rds'), 
  full_C = brms_name('m3i_CM_N.rds'), dry_C = brms_name('m3i_CM_N_Dry.rds'), mesic_C = brms_name('m3i_CM_N_Mesic.rds'), wet_C = brms_name('m3i_CM_N_Wet.rds'),
  full_D = brms_name('m4i_CM_M.rds'), dry_D = brms_name('m4i_CM_M_Dry.rds'), mesic_D = brms_name('m4i_CM_M_Mesic.rds'), wet_D = brms_name('m4i_CM_M_Wet.rds'),
  title_A = '**A** Species Richness Change',
  title_B = '**B** Compositional Dissimilarity',
  title_C = '**C** Mean Nutrient Indicator Change',
  title_D = '**D** Mean Moisture Indicator Change',
  color_dry = color_dry, color_mesic = color_mesic, color_wet = color_wet
)
pgsimplemodels_interaction <- cowplot::ggdraw() +
  cowplot::draw_plot(pgsimplemodels_interaction, x = 0, y = 0, width = 1, height = 0.98) +
  cowplot::draw_label(
    'Models including interactions with timespan',
    x = 0.5, y = 0.98,
    hjust = 0.5, vjust = 0.5,
    fontface = 'bold', size = 12
  )
pgsimplemodels_interaction
ggsave('fig/SI_interaction.png', pgsimplemodels_interaction, width = 7.74, height = 9.44, bg = 'white', dpi = 600)


# SI: Models with data sampled post 1975
pg_post75 <- plot_multi_brms_coefs(
  full_A = brms_name('m1_lnRR_S_post75.rds'), dry_A = brms_name('m1_lnRR_S_post75_Dry.rds'), mesic_A = brms_name('m1_lnRR_S_post75_Mesic.rds'), wet_A = brms_name('m1_lnRR_S_post75_Wet.rds'), 
  full_B = brms_name('m2_jaccard_post75.rds'), dry_B = brms_name('m2_jaccard_post75_Dry.rds'), mesic_B = brms_name('m2_jaccard_post75_Mesic.rds'), wet_B = brms_name('m2_jaccard_post75_Wet.rds'), 
  full_C = brms_name('m3_CM_N_post75.rds'), dry_C = brms_name('m3_CM_N_post75_Dry.rds'), mesic_C = brms_name('m3_CM_N_post75_Mesic.rds'), wet_C = brms_name('m3_CM_N_post75_Wet.rds'), 
  full_D = brms_name('m4_CM_M_post75.rds'), dry_D = brms_name('m4_CM_M_post75_Dry.rds'), mesic_D = brms_name('m4_CM_M_post75_Mesic.rds'), wet_D = brms_name('m4_CM_M_post75_Wet.rds'), 
  title_A = '**A** Species Richness Change',
  title_B = '**B** Compositional Dissimilarity',
  title_C = '**C** Mean Nutrient Indicator Change',
  title_D = '**D** Mean Moisture Indicator Change',
  color_dry = color_dry, color_mesic = color_mesic, color_wet = color_wet
)
pg_post75 <- cowplot::ggdraw() +
  cowplot::draw_plot(pg_post75, x = 0, y = 0, width = 1, height = 0.98) +
  cowplot::draw_label(
    'Historical plots with sampling year ≥ 1975',
    x = 0.5, y = 0.98,
    hjust = 0.5, vjust = 0.5,
    fontface = 'bold', size = 12
  )
pg_post75
ggsave('fig/SI_post1975_models.png', pg_post75, width = 7.45, height = 8.7, bg = 'white', dpi = 600)


# SI: Models with Broadly defined protected areas
pg_pabd <- plot_multi_brms_coefs(
  full_A = brms_name('m1_lnRR_S_pabd.rds'), dry_A = brms_name('m1_lnRR_S_pabd_Dry.rds'), mesic_A = brms_name('m1_lnRR_S_pabd_Mesic.rds'), wet_A = brms_name('m1_lnRR_S_pabd_Wet.rds'), 
  full_B = brms_name('m2_jaccard_pabd.rds'), dry_B = brms_name('m2_jaccard_pabd_Dry.rds'), mesic_B = brms_name('m2_jaccard_pabd_Mesic.rds'), wet_B = brms_name('m2_jaccard_pabd_Wet.rds'), 
  full_C = brms_name('m3_CM_N_pabd.rds'), dry_C = brms_name('m3_CM_N_pabd_Dry.rds'), mesic_C = brms_name('m3_CM_N_pabd_Mesic.rds'), wet_C = brms_name('m3_CM_N_pabd_Wet.rds'), 
  full_D = brms_name('m4_CM_M_pabd.rds'), dry_D = brms_name('m4_CM_M_pabd_Dry.rds'), mesic_D = brms_name('m4_CM_M_pabd_Mesic.rds'), wet_D = brms_name('m4_CM_M_pabd_Wet.rds'), 
  title_A = '**A** Species Richness Change',
  title_B = '**B** Compositional Dissimilarity',
  title_C = '**C** Mean Nutrient Indicator Change',
  title_D = '**D** Mean Moisture Indicator Change',
  color_dry = color_dry, color_mesic = color_mesic, color_wet = color_wet
)
pg_pabd <- cowplot::ggdraw() +
  cowplot::draw_plot(pg_pabd, x = 0, y = 0, width = 1, height = 0.98) +
  cowplot::draw_label(
    'Models with broadly defined protected areas',
    x = 0.5, y = 0.98,
    hjust = 0.5, vjust = 0.5,
    fontface = 'bold', size = 12
  )
pg_pabd
ggsave('fig/SI_pabd_models.png', pg_pabd, width = 7.45, height = 8.7, bg = 'white', dpi = 600)


# SI: Ellenberg Temperature Change (M5)
ridge_scale <- 1 
temp_panel_label <- c('diff.CM_T' = 'bold(Delta*CM[T]~distribution)')
temp_base <- dat %>%
  select(plot_id, historic_grassland_type, diff.CM_T) %>%
  pivot_longer(cols = diff.CM_T, names_to = 'response', values_to = 'value') %>%
  filter(!is.na(value))
temp_full <- temp_base %>% mutate(group = 'Full')
temp_hab  <- temp_base %>% mutate(group = historic_grassland_type)
temp_data <- bind_rows(temp_full, temp_hab)
temp_labels <- temp_data %>%
  group_by(response, group) %>%
  summarise(n = n(), .groups = 'drop') %>%
  mutate(group_label = paste0(group, ' (n=', n, ')'))
temp_data <- temp_data %>%
  left_join(temp_labels, by = c('response', 'group')) %>%
  mutate(
    group = factor(group, levels = c('Wet', 'Mesic', 'Dry', 'Full')),
    group_label = fct_reorder(group_label, as.numeric(group)),
    response_label = factor(response, levels = names(temp_panel_label)))
temp_stats <- temp_data %>%
  group_by(response_label, group, group_label) %>%
  summarise(mean_ci(value), .groups = 'drop')
temp_dens <- temp_data %>%
  group_by(response_label, group, group_label) %>%
  summarise(dens = list(density(value, n = 512)), .groups = 'drop') %>%
  mutate(peak_height = map_dbl(dens, ~ max(.x$y))) %>%
  select(-dens)
temp_panel_max <- temp_dens %>%
  group_by(response_label) %>%
  summarise(panel_max = max(peak_height), .groups = 'drop')
temp_dens <- temp_dens %>%
  left_join(temp_panel_max, by = 'response_label') %>%
  mutate(rel_peak = peak_height / panel_max)
temp_stats <- temp_stats %>%
  left_join(temp_dens %>% select(response_label, group, rel_peak), by = c('response_label', 'group')) %>%
  mutate(y_num = as.numeric(group_label) + rel_peak * ridge_scale)
pal <- c('Full' = '#333333', 'Dry' = color_dry, 'Mesic' = color_mesic, 'Wet' = color_wet)
temp_stats$y_num <- ifelse(temp_stats$group=='Full', temp_stats$y_num-temp_stats$y_num*0.01, temp_stats$y_num)

pHist_temperature <- ggplot(temp_data, aes(x = value, y = group_label, fill = group, color = group)) +
  geom_vline(xintercept = 0, color = 'grey30', linewidth = 0.8) +
  geom_density_ridges(alpha = 0.85, scale = ridge_scale, rel_min_height = 0.01) +
  geom_point(
    data = temp_stats, aes(x = mean, y = y_num, fill = group), shape = 21,
    inherit.aes = FALSE, size = 3
  ) +
  facet_wrap(~response_label, labeller = as_labeller(temp_panel_label, label_parsed)) +
  scale_fill_manual(values = pal) +
  scale_color_manual(values = pal, guide = 'none') +
  labs(x = NULL, y = NULL, fill = 'Data Set') +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(size = 12, margin = margin(b = 10)),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(linetype = 'dashed', color = 'grey80'),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(color = 'black'),
    legend.position = 'bottom'
  )

m5_xlab <- bquote(Delta*CM[`T`]~'['*.(0.50 * 100)*'% and '*.(0.95 * 100)*'% CI]')

# Call the single-panel plots for M5
m5p1 <- plot_multi_brms_coefs(
  full_A = brms_name('m5_CM_T.rds'), dry_A = brms_name('m5_CM_T_Dry.rds'), mesic_A = brms_name('m5_CM_T_Mesic.rds'), wet_A = brms_name('m5_CM_T_Wet.rds'), 
  title_A = '**B** Main model'
) + 
  theme(legend.position = 'none') +
  labs( x = m5_xlab)

m5p2 <- plot_multi_brms_coefs(
  full_A = brms_name('m5i_CM_T.rds'), dry_A = brms_name('m5i_CM_T_Dry.rds'), mesic_A = brms_name('m5i_CM_T_Mesic.rds'), wet_A = brms_name('m5i_CM_T_Wet.rds'), 
  title_A = '**C** Timespan interaction model',
) + 
  theme(legend.position = 'none') +
  labs( x = m5_xlab)

m5_grid_title <- ggdraw() + draw_label(expression(bold(Mean~Temperature~Indicator~Change~(Delta*CM[`T`]))), fontface = 'bold', x = 0.5, hjust = 0.5, size = 13)
m5_plots_row  <- plot_grid(pHist_temperature, m5p1, m5p2, nrow = 1, labels = LETTERS[1:3], rel_widths = c(1, 1, 1.3))
m5p_final     <- plot_grid(m5_grid_title, m5_plots_row, ncol = 1, rel_heights = c(0.1, 1))
m5p_final

ggsave('fig/SI_EllenbergTemperature.png', m5p_final, width = 14, height = 6, bg = 'white', dpi = 600)


# 6. Full data only figures ####
# for better inspection,  plot only the full dataset (no habitat-specific models)
# N.B. this figure is not in included in the manuscript
pg_fullonly <- plot_multi_brms_coefs(
  full_A = brms_name('m1_lnRR_S.rds'),
  full_B = brms_name('m2_jaccard.rds'),
  full_C = brms_name('m3_CM_N.rds'),
  full_D = brms_name('m4_CM_M.rds'),
  title_A = '**A** Species Richness Change',
  title_B = '**B** Compositional Dissimilarity',
  title_C = '**C** Mean Nutrient Indicator Change',
  title_D = '**D** Mean Moisture Indicator Change'
) + theme(legend.position = 'none')
pg_fullonly

ggsave('fig/simplemodels_fullonly.png', pg_fullonly, width = 6.6, height = 6.4, bg = 'white', dpi = 600)


# 7. Model interpretation (back-transformation of relevant coefficients) ####

# load models
m1 <- read_rds(brms_name('m1_lnRR_S.rds'))
m2 <- read_rds(brms_name('m2_jaccard.rds'))
m3 <- read_rds(brms_name('m3_CM_N.rds'))
m4 <- read_rds(brms_name('m4_CM_M.rds'))
m1i <- read_rds(brms_name('m1i_lnRR_S.rds'))
m2i <- read_rds(brms_name('m2i_jaccard.rds'))
m4i <- read_rds(brms_name('m4i_CM_M.rds'))

# Timespan: effect per decade (+10 years)
ts10 <- add('timespan', 10)

res_timespan <- bind_rows(
  summ(pct(contrast(m1, 'gaussian', ts10)), 'Timespan: richness', '% per decade'),
  summ(contrast(m2, 'zoib', ts10), 'Timespan: Jaccard', 'Jaccard per decade'),
  summ(contrast(m2, 'zoib', ts10), 'Timespan: Jaccard', 'percentage points per decade', 100),
  summ(contrast(m3, 'gaussian', ts10), 'Timespan: CM_N', 'CM_N units per decade'),
  summ(contrast(m4, 'gaussian', ts10), 'Timespan: CM_M', 'CM_M units per decade')
)

# Country: CZSK vs Austria 
cz <- set_fac('country', 'CZSK'); at <- set_fac('country', 'AT')

res_country <- bind_rows(
  summ(pct(contrast(m1, 'gaussian', cz, at)), 'Country (CZSK-AT): richness', '% in resurvey/historical ratio'),
  summ(contrast(m2, 'zoib', cz, at), 'Country (CZSK-AT): Jaccard', 'percentage points', 100),
  summ(contrast(m3, 'gaussian', cz, at), 'Country (CZSK-AT): CM_N', 'CM_N units')
)

# Warming: +0.1 °C/decade 
w01 <- add('gs_temp_change_decade', 0.1)

res_warming <- bind_rows(
  summ(pct(contrast(m1, 'gaussian', w01)), 'Warming: richness', '% per +0.1 °C/decade'),
  summ(contrast(m2, 'zoib', w01), 'Warming: Jaccard', 'percentage points per +0.1 °C/decade', 100),
  summ(contrast(m3, 'gaussian', w01), 'Warming: CM_N', 'CM_N units per +0.1 °C/decade')
)

# Protection
pr <- set_fac('protected_restricted', 'protected'); un <- set_fac('protected_restricted', 'unprotected')

# main effects (protected vs unprotected)
res_prot_main <- bind_rows(
  summ(contrast(m2, 'zoib', pr, un), 'Protection: Jaccard', 'percentage points', 100),
  summ(contrast(m4, 'gaussian', pr, un), 'Protection: CM_M', 'CM_M units')
)

# interaction with timespan: slopes per decade within each group
slope <- function(m, family, grp) contrast(m, family, then(grp, ts10), grp)

j_unprot <- slope(m2i, 'zoib', un)
j_prot   <- slope(m2i, 'zoib', pr)
m_unprot <- slope(m4i, 'gaussian', un)
m_prot   <- slope(m4i, 'gaussian', pr)

res_prot_int <- bind_rows(
  summ(j_unprot, 'Jaccard slope, unprotected', 'percentage points per decade', 100),
  summ(j_prot,   'Jaccard slope, protected',   'percentage points per decade', 100),
  summ(j_unprot / j_prot, 'Jaccard slope ratio unprotected/protected', 'ratio'),
  summ(m_unprot, 'CM_M slope, unprotected', 'CM_M units per decade'),
  summ(m_prot,   'CM_M slope, protected',   'CM_M units per decade'),
  summ(m_prot - m_unprot, 'CM_M slope difference protected - unprotected', 'CM_M units per decade')
)

# Change in No. of grassland patches (case with +10 patches)
np10 <- add('delta_NP', 10)

res_np <- bind_rows(
  summ(pct(contrast(m1, 'gaussian', np10)), 'dNP: richness', '% per +10 patches'),
  summ(contrast(m2, 'zoib', np10), 'dNP: Jaccard', 'percentage points per +10 patches', 100)
)

# Finalize (summarize table for reporting results)
res_backtransformed <- bind_rows(res_timespan, res_country, res_warming,
                                 res_prot_main, res_prot_int, res_np) %>%
  mutate(across(c(median, hdi_low, hdi_high), ~ round(.x, 3)),
         pd = round(pd, 3))
print(res_backtransformed, n = Inf, width = Inf)