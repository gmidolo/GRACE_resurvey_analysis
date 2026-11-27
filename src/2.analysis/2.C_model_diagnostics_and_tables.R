################################################################################
# Author: Gabriele Midolo
# Email: midolo@fzp.czu.cz
################################################################################
# Description: Model adequacy checks, posterior metrics, spatial autocorrelation 
#              (Moran's I), VIF collinearity tests, and summary tables export.
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  library(bayestestR)
  library(spdep)
  library(car)
  library(patchwork)
})
source('src/utils.R')

# load data
dat <- read_csv('data/model_data/model_input_data.csv', show_col_types = FALSE) %>%
  mutate(
    delta_CA = grassland_ca_2023 - grassland_ca_1870,
    delta_NP = grassland_np_2023 - grassland_np_1870,
    log_area_ratio = log10(rsrv_plot_size / historic_plot_size),
    historic_plot_size_log = log10(historic_plot_size),
    protected_restricted = factor(pa_site_restrict, levels = c(0, 1), labels = c('unprotected', 'protected')),
    country = factor(country, levels = c('AT', 'CZSK'))
  )

# load main models
pth2models <- 'data/output_brms_models'

responses <- c(
  'Species richness change (logRR_S)'      = 'm1_lnRR_S',
  'Compositional dissimilarity (Jaccard)'  = 'm2_jaccard',
  'Mean Nutrient Indicator change (ΔCM N)' = 'm3_CM_N',
  'Mean Moisture Indicator change (ΔCM M)' = 'm4_CM_M'
)

habitats <- c('Full' = '', 'Dry' = '_Dry', 'Mesic' = '_Mesic', 'Wet' = '_Wet')

# construct model list
model_list <- list()
for (resp_label in names(responses)) {
  base_filename <- responses[[resp_label]]
  for (hab_label in names(habitats)) {
    suffix <- habitats[[hab_label]]
    full_label <- if (hab_label == 'Full') resp_label else paste0(resp_label, ' (', hab_label, ')')
    file_path  <- brms_name(paste0(base_filename, suffix, '.rds'))
    
    if (file.exists(file_path)) {
      model_list[[full_label]] <- read_rds(file_path)
    }
  }
}
names(model_list)


# 1. Posterior predictive checks ####

plots <- imap(model_list, ~ pp_check(.x, ndraws = 100) + ggtitle(.y))
wrap_plots(plots, ncol = 4) +
  plot_annotation(
    title = 'Posterior predictive checks',
    theme = theme(plot.title = element_text(size = 16, face = 'bold'))
  )

# 2. Multicollinearity Check (VIF) ####

vif_check <- lm(
  logRR_S ~ scale(delta_CA) + scale(delta_NP) + protected_restricted +
    scale(gs_temp_change_decade) + scale(elevation) +
    scale(historic_plot_size_log) + scale(timespan) + scale(log_area_ratio) + 
    scale(dist_meters) + country,
  data = dat
)
print(vif(vif_check))


# 3. Residual Spatial Autocorrelation (Moran's I) ####
set.seed(123)
table_s3 <- map_dfr(names(model_list), function(mod_label) {
  mod <- model_list[[mod_label]]
  
  # Filter dat to match the habitat subset of the current model
  hab <- case_when(
    str_detect(mod_label, '\\(Dry\\)')   ~ 'Dry',
    str_detect(mod_label, '\\(Mesic\\)') ~ 'Mesic',
    str_detect(mod_label, '\\(Wet\\)')   ~ 'Wet',
    TRUE                                 ~ 'Full'
  )
  
  dat_sub <- if (hab == 'Full') dat else dat %>% filter(historic_grassland_type == hab)
  
  coords <- dat_sub %>% select(historic_lon, historic_lat) %>% as.matrix()
  nb <- knn2nb(knearneigh(coords, k = 10))
  lw <- nb2listw(nb, style = 'W')
  
  res <- residuals(mod, method = 'posterior_predict')[, 'Estimate']
  mt  <- moran.test(res, lw)
  
  tibble(
    `Response variable` = mod_label,
    `Moran's I` = round(mt$estimate[['Moran I statistic']], 4),
    `Expected I` = round(mt$estimate[['Expectation']], 4),
    `Variance` = round(mt$estimate[['Variance']], 6),
    `Z score` = round(mt$statistic, 3),
    `P value` = signif(mt$p.value, 3)
  )
})

table_s3

write_csv(table_s3, file.path(pth2models, 'table_s3_morans_I.csv'))

# 4. Main Results Table Export ####

extract_results <- function(model, model_name) {
  describe_posterior(model, centrality = 'median', ci = 0.95, ci_method = 'hdi', test = 'pd') %>%
    filter(str_detect(Parameter, '^b_')) %>%
    mutate(Model = model_name, .before = 1) %>%
    select(Model, Parameter, Median, CI_low, CI_high, pd) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
}

# Dynamically extract results for all loaded models
results_table <- imap_dfr(model_list, ~ extract_results(.x, .y))

results_table

write_csv(results_table, file.path(pth2models, 'main_results_table.csv'))


# # Describe posteriors of ALL models
# results_table_full <-
#   list.files(pth2models, pattern = '.rds') %>%
#   map_dfr(\(m) {
#     file.path(pth2models, m) %>%
#       read_rds() %>%
#       describe_posterior(entrality = 'median', ci = 0.95, ci_method = 'hdi', test = 'pd') %>%
#       filter(str_detect(Parameter, '^b_')) %>%
#       mutate(Model = m, .before = 1) %>%
#       select(Model, Parameter, Median, CI_low, CI_high, pd) %>%
#       mutate(across(where(is.numeric), ~ round(.x, 3)))
#   })
# 
# write_csv(results_table_full, file.path(pth2models, 'all_results_table.csv'))

# R2_table_full <-
#   list.files(pth2models, pattern = '.rds') %>%
#   map_dfr(\(m) {
#     file.path(pth2models, m) %>%
#       read_rds() %>%
#       brms::bayes_R2() %>%
#       as.data.frame() %>%
#       setNames(paste0('R2_', names(.))) %>%
#       mutate_all(round, 3) %>%
#       mutate(Model = m, .before = 1)
#   })
# 
# write_csv(R2_table_full, file.path(pth2models, 'all_R2_table.csv'))
