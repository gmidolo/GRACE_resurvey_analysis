################################################################################
# Author: Gabriele Midolo
# Email: midolo@fzp.czu.cz
################################################################################
# Description: Plot figures of brms models (main and SI figures)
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
color_dry = "#E69F00" ; color_mesic = "#009E73"; color_wet = "#0072B2"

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
    data = filter(hist_data, response_label == 'jaccard'),
    alpha = 0.85, scale = ridge_scale, rel_min_height = 0.01
  ) +
  geom_density_ridges(
    data = filter(hist_data, response_label != 'jaccard'),
    alpha = 0.85, scale = ridge_scale, rel_min_height = 0.01
  ) +
  geom_point(
    data = hist_stats, aes(x = mean, y = y_num, fill = group), shape = 21,
    inherit.aes = FALSE, size = 3
  ) +
  facet_wrap(~response_label, scales = 'free_x', ncol = 2,
             labeller = as_labeller(panel_labels, label_parsed)) +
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
  title_A = 'Species~Richness~Change~(logRR[S])',
  title_B = 'Compositional~Dissimilarity~(Jaccard)',
  title_C = 'Mean~Nutrient~Indicator~Change~(Delta*CM[N])',
  title_D = 'Mean~Moisture~Indicator~Change~(Delta*CM[M])',
  color_dry = color_dry, color_mesic = color_mesic,  color_wet = color_wet
)
pg_simplemodels
#ggsave('fig/fig.3.pdf', pg_simplemodels, width = 7.95, height = 9, device = cairo_pdf)
ggsave('fig/FIGURE_3.png', pg_simplemodels, width = 7.95, height = 8.8, bg = 'white', dpi = 600)


# 4. Conditional Interactions ####
m1i <- read_rds(brms_name('m1i_lnRR_S.rds'))
m2i <- read_rds(brms_name('m2i_jaccard.rds'))
m4i <- read_rds(brms_name('m4i_CM_M.rds'))

piA <- plot_brms_condeffect(
  model = m1i, effect = 'timespan:gs_temp_change_decade', dat = dat,
  x_var = 'gs_temp_change_decade', group_var = 'timespan',
  x_label = 'Warming 1979-2021 (°C/decade)', y_label = expression(logRR[S]),
  group_label = 'Timespan (years)', new_pal = c('#BAE4B3', '#008f3a', '#003315'),
  alpha.point = .4, title = 'Species Richness Change', subtitle = 'Warming × Timespan'
) + geom_hline(yintercept = 0, linetype = 2, color = 'grey50', linewidth = 0.4) 

piB <- plot_brms_condeffect(
  model = m2i, effect = 'timespan:protected_restricted', dat = dat,
  x_var = 'timespan', group_var = 'protected_restricted',
  x_label = 'Timespan (years)', y_label = 'Jaccard index',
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

pi_grd <- plot_grid(piA, piB, piC, labels = LETTERS[1:3], nrow = 1)
pi_grd
ggsave('fig/fig.4.pdf', pi_grd, device = cairo_pdf, width = 10.5, height = 4)

# # compare unprotected vs protected jaccard decadal change
# ce <- conditional_effects(
#   m2i,
#   effects = "timespan:protected_restricted",
#   plot = FALSE,
#   resolution = 200
# )[["timespan:protected_restricted"]]
# 
# t0 <- mean(dat$timespan, na.rm = TRUE)
# t1 <- t0 + 10
# 
# ce %>%
#   group_by(protected_restricted) %>%
#   summarise(
#     pred_t0 = approx(timespan, estimate__, xout = t0)$y,
#     pred_t1 = approx(timespan, estimate__, xout = t1)$y,
#     delta_per_decade = pred_t1 - pred_t0,
#     .groups = "drop"
#   )

# 5. Supplementary Figures ####

# SI: Interaction Models Overview
pgsimplemodels_interaction <- plot_multi_brms_coefs(
  full_A = brms_name('m1i_lnRR_S.rds'), dry_A = brms_name('m1i_lnRR_S_Dry.rds'), mesic_A = brms_name('m1i_lnRR_S_Mesic.rds'), wet_A = brms_name('m1i_lnRR_S_Wet.rds'), 
  full_B = brms_name('m2i_jaccard.rds'), dry_B = brms_name('m2i_jaccard_Dry.rds'), mesic_B = brms_name('m2i_jaccard_Mesic.rds'), wet_B = brms_name('m2i_jaccard_Wet.rds'), 
  full_C = brms_name('m3i_CM_N.rds'), dry_C = brms_name('m3i_CM_N_Dry.rds'), mesic_C = brms_name('m3i_CM_N_Mesic.rds'), wet_C = brms_name('m3i_CM_N_Wet.rds'),
  full_D = brms_name('m4i_CM_M.rds'), dry_D = brms_name('m4i_CM_M_Dry.rds'), mesic_D = brms_name('m4i_CM_M_Mesic.rds'), wet_D = brms_name('m4i_CM_M_Wet.rds'),
  title_A = 'Species~Richness~Change~(logRR[S])',
  title_B = 'Compositional~Dissimilarity~(Jaccard)',
  title_C = 'Mean~Nutrient~Indicator~Change~(Delta*CM[N])',
  title_D = 'Mean~Moisture~Indicator~Change~(Delta*CM[M])',
  color_dry = color_dry, color_mesic = color_mesic,  color_wet = color_wet
) + 
  ggtitle('Models including interactions with `Timespan`')
pgsimplemodels_interaction

# ggsave('fig/SI_interaction.pdf', pgsimplemodels_interaction,  width = 7.95, height = 10, device = cairo_pdf)
ggsave('fig/SI_interaction.png', pgsimplemodels_interaction,  width = 7.95, height = 10, bg = 'white', dpi = 600)


# SI: Models with data sampled post 1975
pg_post75 <- plot_multi_brms_coefs(
  full_A = brms_name('m1_lnRR_S_post75.rds'), dry_A = brms_name('m1_lnRR_S_post75_Dry.rds'), mesic_A = brms_name('m1_lnRR_S_post75_Mesic.rds'), wet_A = brms_name('m1_lnRR_S_post75_Wet.rds'), 
  full_B = brms_name('m2_jaccard_post75.rds'), dry_B = brms_name('m2_jaccard_post75_Dry.rds'), mesic_B = brms_name('m2_jaccard_post75_Mesic.rds'), wet_B = brms_name('m2_jaccard_post75_Wet.rds'), 
  full_C = brms_name('m3_CM_N_post75.rds'), dry_C = brms_name('m3_CM_N_post75_Dry.rds'), mesic_C = brms_name('m3_CM_N_post75_Mesic.rds'), wet_C = brms_name('m3_CM_N_post75_Wet.rds'), 
  full_D = brms_name('m4_CM_M_post75.rds'), dry_D = brms_name('m4_CM_M_post75_Dry.rds'), mesic_D = brms_name('m4_CM_M_post75_Mesic.rds'), wet_D = brms_name('m4_CM_M_post75_Wet.rds'), 
  title_A = 'Species~Richness~Change~(logRR[S])',
  title_B = 'Compositional~Dissimilarity~(Jaccard)',
  title_C = 'Mean~Nutrient~Indicator~Change~(Delta*CM[N])',
  title_D = 'Mean~Moisture~Indicator~Change~(Delta*CM[M])',
  color_dry = color_dry, color_mesic = color_mesic,  color_wet = color_wet
) + 
  labs(title = '**Historical plots with sampling year &ge; 1975**') + 
  theme(plot.title = element_markdown())
pg_post75

# ggsave('fig/SI_post1975_models.pdf', pg_post75, width = 7.95, height = 8.8, device = cairo_pdf)
ggsave('fig/SI_post1975_models.png', pg_post75,  width = 8.8, height = 9.75, bg = 'white', dpi = 600)


# SI: Models with Broadly defined protected areas
pg_pabd <- plot_multi_brms_coefs(
  full_A = brms_name('m1_lnRR_S_pabd.rds'), dry_A = brms_name('m1_lnRR_S_pabd_Dry.rds'), mesic_A = brms_name('m1_lnRR_S_pabd_Mesic.rds'), wet_A = brms_name('m1_lnRR_S_pabd_Wet.rds'), 
  full_B = brms_name('m2_jaccard_pabd.rds'), dry_B = brms_name('m2_jaccard_pabd_Dry.rds'), mesic_B = brms_name('m2_jaccard_pabd_Mesic.rds'), wet_B = brms_name('m2_jaccard_pabd_Wet.rds'), 
  full_C = brms_name('m3_CM_N_pabd.rds'), dry_C = brms_name('m3_CM_N_pabd_Dry.rds'), mesic_C = brms_name('m3_CM_N_pabd_Mesic.rds'), wet_C = brms_name('m3_CM_N_pabd_Wet.rds'), 
  full_D = brms_name('m4_CM_M_pabd.rds'), dry_D = brms_name('m4_CM_M_pabd_Dry.rds'), mesic_D = brms_name('m4_CM_M_pabd_Mesic.rds'), wet_D = brms_name('m4_CM_M_pabd_Wet.rds'), 
  title_A = 'Species~Richness~Change~(logRR[S])',
  title_B = 'Compositional~Dissimilarity~(Jaccard)',
  title_C = 'Mean~Nutrient~Indicator~Change~(Delta*CM[N])',
  title_D = 'Mean~Moisture~Indicator~Change~(Delta*CM[M])',
  color_dry = color_dry, color_mesic = color_mesic,  color_wet = color_wet
) + 
  ggtitle('Models with broadly defined Protected Areas (all designation types)')
pg_pabd

# ggsave('fig/SI_pabd_models.pdf', pg_pabd, width = 7.95, height = 8.8, device = cairo_pdf)
ggsave('fig/SI_pabd_models.png', pg_pabd,  width = 8.8, height = 9.75, bg = 'white', dpi = 600)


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


# Call the single-panel plots for M5
m5p1 <- plot_multi_brms_coefs(
  full_A = brms_name('m5_CM_T.rds'), dry_A = brms_name('m5_CM_T_Dry.rds'), mesic_A = brms_name('m5_CM_T_Mesic.rds'), wet_A = brms_name('m5_CM_T_Wet.rds'), 
  title_A = 'Main Model'
)+ theme(legend.position = 'none')

m5p2 <- plot_multi_brms_coefs(
  full_A = brms_name('m5i_CM_T.rds'), dry_A = brms_name('m5i_CM_T_Dry.rds'), mesic_A = brms_name('m5i_CM_T_Mesic.rds'), wet_A = brms_name('m5i_CM_T_Wet.rds'), 
  title_A = '`Timespan` Interaction Model'
) + theme(legend.position = 'none')

m5_grid_title <- ggdraw() + draw_label(expression(bold(Mean~Temperature~Indicator~Change~(Delta*CM[`T`]))), fontface = 'bold', x = 0.5, hjust = 0.5, size = 13)
m5_plots_row  <- plot_grid(pHist_temperature, m5p1, m5p2, nrow = 1, labels = LETTERS[1:3], rel_widths = c(1, 1, 1.3))
m5p_final     <- plot_grid(m5_grid_title, m5_plots_row, ncol = 1, rel_heights = c(0.1, 1))
m5p_final

# ggsave('fig/SI_EllenbergTemperature.pdf', m5p_final, width = 14, height =6, device = cairo_pdf)
ggsave('fig/SI_EllenbergTemperature.png', m5p_final, width = 14, height =6, bg = 'white', dpi = 600)