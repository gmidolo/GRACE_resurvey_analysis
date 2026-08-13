################################################################################
# Script: utils.R
# Author: Gabriele Midolo
# Description: Helper functions for posterior plotting, custom themes, 
#              summary statistics, and conditional effect visualizations.
################################################################################

# Original Coefficient plot for single brms models
plot_brms_coefs <- function(model,
                            exclude_intercept = TRUE,
                            exclude_pattern = NULL,
                            rename_labels = NULL,
                            order_by_effect = FALSE,
                            ref_line = 0,
                            widths = c(0.50, 0.95),
                            point_size = 2.5,
                            title = NULL) {
  
  summ <- as_draws_df(model) %>%
    select(starts_with('b_')) %>%
    pivot_longer(everything(), names_to = 'parameter', values_to = 'value') %>%
    group_by(parameter) %>%
    summarise(
      median    = median(value),
      lo_wide   = quantile(value, (1 - widths[2]) / 2),
      hi_wide   = quantile(value, 1 - (1 - widths[2]) / 2),
      lo_narrow = quantile(value, (1 - widths[1]) / 2),
      hi_narrow = quantile(value, 1 - (1 - widths[1]) / 2),
      pd        = max(mean(value > 0), mean(value < 0)),
      .groups   = 'drop'
    ) %>%
    mutate(
      evidence = case_when(
        pd >= 0.95 ~ 'strong (pd ≥ 0.95)',
        TRUE       ~ 'weak (pd < 0.90)'
      )
    )
  
  if (exclude_intercept) summ <- summ %>% filter(!str_detect(parameter, 'Intercept'))
  if (!is.null(exclude_pattern)) summ <- summ %>% filter(!str_detect(parameter, exclude_pattern))
  
  term_lut <- c(
    'timespan' = 'Timespan',
    'log_area_ratio' = 'ΔPlot size',
    'historic_plot_size_log' = 'Base plot size',
    'dist_meters' = 'Relocation distance',
    'elevation' = 'Elevation',
    'delta_CA' = 'ΔCore Area',
    'delta_NP' = 'ΔNo. Patches',
    'protected_restrictedprotected' = 'Protected site',
    'protectedprotected' = 'Protected site\n(all designations)',
    'gs_temp_change_decade' = 'Warming',
    'countryCZSK' = 'Country (CZSK)',
    'historic_grassland_typeDry' = 'Grassland: Dry',
    'historic_grassland_typeMesic' = 'Grassland: Mesic',
    'historic_grassland_typeWet' = 'Grassland: Wet'
  )
  
  clean_param <- function(p) {
    p <- str_remove(p, '^b_')
    p <- str_remove(p, '^(mu_|phi_|zoi_|coi_)') 
    p <- str_remove_all(p, 'scale')
    sides <- str_split(p, ':')[[1]]
    sides <- ifelse(sides %in% names(term_lut), term_lut[sides], sides)
    if (length(sides) > 1 && 'timespan' %in% sides)
      sides <- c('timespan', sides[sides != 'timespan'])
    paste(sides, collapse = ' × ')
  }
  
  summ <- summ %>% mutate(label = vapply(parameter, clean_param, character(1)))
  
  if (!is.null(rename_labels))
    summ <- summ %>% mutate(label = ifelse(label %in% names(rename_labels), rename_labels[label], label))
  
  canonical <- c(unname(term_lut), 'Timespan × ΔCore Area', 'Timespan × ΔNo. Patches', 'Timespan × Protected site', 'Timespan × Warming')
  
  if (order_by_effect) {
    summ <- summ %>% arrange(median)
  } else {
    summ <- summ %>%
      mutate(
        sort_key = match(label, canonical),
        sort_key = ifelse(is.na(sort_key), length(canonical) + row_number(), sort_key)
      ) %>%
      arrange(desc(sort_key)) %>% 
      select(-sort_key)
  }
  summ <- summ %>% mutate(label = factor(label, levels = unique(label)))
  
  cols <- c('strong (pd ≥ 0.95)' = '#2166AC', 'moderate (pd ≥ 0.90)' = '#74ADD1', 'weak (pd < 0.90)' = '#BABABA')
  
  ggplot(summ, aes(y = label, color = evidence)) +
    geom_vline(xintercept = ref_line, linetype = 'dashed', color = 'grey50', linewidth = 0.4) +
    geom_linerange(aes(xmin = lo_wide, xmax = hi_wide), linewidth = 0.7) +
    geom_linerange(aes(xmin = lo_narrow, xmax = hi_narrow), linewidth = 2) +
    geom_point(aes(x = median), size = point_size, shape = 21, fill = 'white', stroke = 1.2) +
    scale_color_manual(values = cols, name = 'Evidence', guide = guide_legend(override.aes = list(linewidth = 1.5, size = 3))) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_text(size = 10, color = 'black'), axis.text.x = element_text(color = 'black'), legend.position = 'bottom', plot.title = element_text(face = 'bold')) +
    labs(x = paste0('Posterior median [', widths[1] * 100, '% and ', widths[2] * 100, '% HDI]'), y = NULL, title = title)
}


# Combined multi-model multi-panel coefficient plot
plot_multi_brms_coefs <- function(
    full_A = NULL, dry_A = NULL, mesic_A = NULL, wet_A = NULL, title_A = 'Panel A',
    full_B = NULL, dry_B = NULL, mesic_B = NULL, wet_B = NULL, title_B = 'Panel B',
    full_C = NULL, dry_C = NULL, mesic_C = NULL, wet_C = NULL, title_C = 'Panel C',
    full_D = NULL, dry_D = NULL, mesic_D = NULL, wet_D = NULL, title_D = 'Panel D',
    exclude_intercept = TRUE, exclude_pattern = NULL, rename_labels = NULL,
    ref_line = 0, widths = c(0.50, 0.95), point_size = 2.5,
    title_size = 11.5, r2_size = 9,
    color_dry = '#E69F00', color_mesic = '#009E73', color_wet = '#0072B2'
) {
  
  term_lut <- c(
    'timespan' = 'Timespan', 'log_area_ratio' = 'ΔPlot size', 'historic_plot_size_log' = 'Base plot size',
    'dist_meters' = 'Relocation distance', 'elevation' = 'Elevation', 'delta_CA' = 'ΔCore Area',
    'delta_NP' = 'ΔNo. Patches', 'protected_restrictedprotected' = 'Protected site',
    'protectedprotected' = 'Protected site\n(all designations)', 'gs_temp_change_decade' = 'Warming',
    'countryCZSK' = 'Country (CZSK)', 'historic_grassland_typeDry' = 'Grassland: Dry',
    'historic_grassland_typeMesic' = 'Grassland: Mesic', 'historic_grassland_typeWet' = 'Grassland: Wet'
  )
  
  clean_param <- function(p) {
    p <- str_remove(p, '^b_')
    p <- str_remove(p, '^(mu_|phi_|zoi_|coi_)')
    p <- str_remove_all(p, 'scale')
    sides <- str_split(p, ':')[[1]]
    sides <- ifelse(sides %in% names(term_lut), term_lut[sides], sides)
    if (length(sides) > 1 && 'timespan' %in% sides) sides <- c('timespan', sides[sides != 'timespan'])
    paste(sides, collapse = ' × ')
  }
  
  canonical <- c(unname(term_lut), 'Timespan × ΔCore Area', 'Timespan × ΔNo. Patches', 'Timespan × Protected site', 'Timespan × Warming')
  
  process_model <- function(path, hab_name) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    mod <- read_rds(path)
    
    r2_val <- sprintf('%.2f', round(median(bayes_R2(mod)[, 'Estimate']), 2))
    
    summ <- as_draws_df(mod) %>%
      select(starts_with('b_')) %>%
      pivot_longer(everything(), names_to = 'parameter', values_to = 'value') %>%
      group_by(parameter) %>%
      summarise(
        median = median(value),
        lo_wide = quantile(value, (1 - widths[2]) / 2),
        hi_wide = quantile(value, 1 - (1 - widths[2]) / 2),
        lo_narrow = quantile(value, (1 - widths[1]) / 2),
        hi_narrow = quantile(value, 1 - (1 - widths[1]) / 2),
        pd = max(mean(value > 0), mean(value < 0)),
        .groups = 'drop'
      )
    
    if (exclude_intercept) summ <- summ %>% filter(!str_detect(parameter, 'Intercept'))
    if (!is.null(exclude_pattern)) summ <- summ %>% filter(!str_detect(parameter, exclude_pattern))
    
    summ <- summ %>%
      mutate(
        label = vapply(parameter, clean_param, character(1)),
        is_sig = pd > 0.95,
        habitat = hab_name,
        r2 = r2_val
      )
    if (!is.null(rename_labels)) summ <- summ %>% mutate(label = ifelse(label %in% names(rename_labels), rename_labels[label], label))
    return(summ)
  }
  
  panels_def <- list(
    list(title = title_A, paths = list(Full = full_A, Dry = dry_A, Mesic = mesic_A, Wet = wet_A)),
    list(title = title_B, paths = list(Full = full_B, Dry = dry_B, Mesic = mesic_B, Wet = wet_B)),
    list(title = title_C, paths = list(Full = full_C, Dry = dry_C, Mesic = mesic_C, Wet = wet_C)),
    list(title = title_D, paths = list(Full = full_D, Dry = dry_D, Mesic = mesic_D, Wet = wet_D))
  )
  
  df_all <- list()
  r2_list <- list()
  for (p in panels_def) {
    if (all(sapply(p$paths, is.null))) next
    p_data <- list()
    r2_strs <- c()
    for (hab in names(p$paths)) {
      res <- process_model(p$paths[[hab]], hab)
      if (!is.null(res)) {
        p_data[[hab]] <- res
        r2_strs <- c(r2_strs, paste0(hab, '=', res$r2[1]))
      }
    }
    if (length(p_data) > 0) {
      combined_panel <- bind_rows(p_data)
      panel_label_txt <- safe_bold_label(p$title)
      combined_panel$panel_label <- panel_label_txt
      r2_strs <- paste(r2_strs, collapse = ', ')
      df_all[[p$title]] <- combined_panel
      r2_list[[p$title]] <- data.frame(
        panel_label = panel_label_txt,
        r2_label = paste0('R\u00B2: ', r2_strs)
      )
    }
  }
  if (length(df_all) == 0) return(NULL)
  
  # Extract the exact intended panel order before rearranging the rows
  panel_order <- unique(bind_rows(df_all)$panel_label)
  
  r2_df <- bind_rows(r2_list) %>%
    mutate(panel_label = factor(panel_label, levels = panel_order))
  
  plot_data <- bind_rows(df_all) %>%
    mutate(
      sort_key = match(label, canonical),
      sort_key = ifelse(is.na(sort_key), length(canonical) + row_number(), sort_key)
    ) %>%
    arrange(desc(sort_key)) %>%
    mutate(
      label = factor(label, levels = unique(label)),
      habitat = factor(habitat, levels = rev(c('Full', 'Dry', 'Mesic', 'Wet'))),
      panel_label = factor(panel_label, levels = panel_order), # Preserves order natively!
      hab_sig = interaction(habitat, is_sig, sep = '.')
    )
  
  # cols <- c(
  #   'Full.TRUE'   = '#333333', 
  #   'Dry.TRUE'    = '#FDE725',  
  #   'Mesic.TRUE'  = '#5FB063', 
  #   'Wet.TRUE'    = '#21908C',
  #   'Full.FALSE'  = '#ababab', 
  #   'Dry.FALSE'   = '#EAE69F',
  #   'Mesic.FALSE' = '#A3D1A6',
  #   'Wet.FALSE'   = '#89B6B4'   
  # )
  # 
  # fills <- c(
  #   'Full.TRUE' = 'white', 'Dry.TRUE' = 'white', 'Mesic.TRUE' = 'white', 'Wet.TRUE' = 'white',
  #   'Full.FALSE' = '#ababab', 'Dry.FALSE' = '#EAE69F', 'Mesic.FALSE' = '#A3D1A6', 'Wet.FALSE' = '#89B6B4',
  #   'grid1' = 'grey85', 'grid2' = 'grey80' 
  # )
  
  color_dry_light   <- colorspace::desaturate(color_dry, amount = .5) %>% colorspace::lighten(amount = .5)
  color_mesic_light <- colorspace::desaturate(color_mesic, amount = .5) %>% colorspace::lighten(amount = .5)
  color_wet_light   <- colorspace::desaturate(color_wet, amount = .5) %>% colorspace::lighten(amount = .5)
  cols <- c(
    'Full.TRUE'   = '#000000', 
    'Dry.TRUE'    = color_dry,  
    'Mesic.TRUE'  = color_mesic,  
    'Wet.TRUE'    = color_wet,  
    'Full.FALSE'  = '#ababab', 
    'Dry.FALSE'   = color_dry_light,  
    'Mesic.FALSE' = color_mesic_light,
    'Wet.FALSE'   = color_wet_light   
  )
  
  fills <- c(
    'Full.TRUE' = 'white', 'Dry.TRUE' = 'white', 'Mesic.TRUE' = 'white', 'Wet.TRUE' = 'white',
    'Full.FALSE' = '#ababab', 'Dry.FALSE' = color_dry_light, 'Mesic.FALSE' = color_mesic_light, 'Wet.FALSE' = color_wet_light,
    'grid1' = 'grey85', 'grid2' = 'grey80' 
  )
  
  bg_df <- data.frame(
    label = factor(levels(plot_data$label), levels = levels(plot_data$label)),
    y_num = seq_along(levels(plot_data$label))
  )
  bg_df$bg_fill <- ifelse(bg_df$y_num %% 2 == 0, 'grid1', 'grid2')
  
  n_labels <- nlevels(plot_data$label) # top edge data
  
  ggplot(plot_data, aes(y = label, group = habitat)) +
    geom_tile(data = bg_df, aes(y = label, x = ref_line, fill = bg_fill),
              width = Inf, height = 1, inherit.aes = FALSE, color = NA, alpha = 0.35) +
    
    geom_rect(xmin = -Inf, xmax = Inf, ymin = n_labels + 0.5, ymax = Inf,
              fill = 'white', color = NA, inherit.aes = FALSE) +
    
    geom_segment(x = ref_line, xend = ref_line, y = 0.4, yend = n_labels + 0.5,
                 color = 'grey40', linewidth = 0.5, inherit.aes = FALSE) +
    
    geom_linerange(aes(xmin = lo_wide, xmax = hi_wide, color = hab_sig), position = position_dodge(width = 0.9), linewidth = 0.7) +
    geom_linerange(aes(xmin = lo_narrow, xmax = hi_narrow, color = hab_sig), position = position_dodge(width = 0.9), linewidth = 1.8) +
    geom_point(aes(x = median, color = hab_sig, fill = hab_sig), position = position_dodge(width = 0.9), size = point_size, shape = 21, stroke = 1.2) +
    
    geom_text(
      data = r2_df, aes(x = -Inf, y = Inf, label = r2_label),
      inherit.aes = FALSE, hjust = -0.05, vjust = 1.4,
      size = r2_size, size.unit = 'pt', color = 'grey25'
    ) +
    
    scale_color_manual(
      values = cols, 
      breaks = c('Full.TRUE', 'Dry.TRUE', 'Mesic.TRUE', 'Wet.TRUE'), 
      labels = c('Full', 'Dry', 'Mesic', 'Wet'),
      name = 'Model Set:'
    ) +
    scale_fill_manual(
      values = fills, 
      breaks = c('Full.TRUE', 'Dry.TRUE', 'Mesic.TRUE', 'Wet.TRUE'), 
      labels = c('Full', 'Dry', 'Mesic', 'Wet'),
      name = 'Model Set:'
    ) +

    scale_y_discrete(expand = expansion(add = c(0.6, 1.2))) +
    
    scale_x_continuous(breaks = breaks_pretty(n = 4)) +
    
    facet_wrap(~ panel_label, scales = 'free_x', labeller = label_parsed) +
    
    theme_minimal(base_size = 12) +
    theme(
      panel.ontop = FALSE, # Disables drawing grid lines on top of everything
      panel.background = element_rect(fill = NA, color = NA),
      panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_line(colour = 'grey60', linewidth = 0.5, linetype = 2),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(size = title_size, margin = margin(b = 4)),
      axis.text.x = element_text(color = 'black'),
      axis.text.y = element_text(size = 10, color = 'black'),
      legend.position = 'bottom',
      legend.box.spacing = unit(0, 'pt'),
      plot.title = element_text(size = 12, hjust = 0.5, face = 'bold')
    ) +
    labs(x = paste0('Posterior median [', widths[1] * 100, '% and ', widths[2] * 100, '% HDI]'), y = NULL)
}

# conditional Effects Visualization Helper
plot_brms_condeffect <- function(model, effect, dat, x_var, group_var = NULL, x_label = NULL, y_label = NULL, group_label = NULL, group_quantiles = c(0.10, 0.50, 0.90), title = NULL, subtitle = NULL, new_pal = NULL, alpha.point = .5, size.point = 1.5, add_bg_points = TRUE) {
  
  x_nm <- x_var
  grp_nm <- if (!is.null(substitute(group_var))) group_var else NULL
  int_cond <- NULL
  grp_is_continuous <- !is.null(grp_nm) && is.numeric(dat[[grp_nm]])
  
  if (grp_is_continuous) {
    q_vals <- quantile(dat[[grp_nm]], group_quantiles, na.rm = TRUE)
    x_seq <- seq(range(dat[[x_nm]], na.rm = TRUE)[1], range(dat[[x_nm]], na.rm = TRUE)[2], length.out = 200)
    int_cond <- list()
    int_cond[[grp_nm]] <- as.numeric(q_vals)
    int_cond[[x_nm]] <- x_seq
  }
  
  ce <- conditional_effects(model, effects = effect, int_conditions = int_cond, plot = FALSE)
  ce_df <- as.data.frame(ce[[effect]])
  
  if (grp_is_continuous) {
    q_vals <- sort(unique(round(ce_df[[grp_nm]], 8)))
    q_labels <- paste0(c('Low', 'Medium', 'High')[seq_along(q_vals)], ' (', round(q_vals, 2), ')')
    ce_df[[grp_nm]] <- factor(round(ce_df[[grp_nm]], 8), levels = q_vals, labels = q_labels)
  }
  
  n_grp <- if (!is.null(grp_nm)) nlevels(factor(ce_df[[grp_nm]])) else 0
  pal <- if (is.null(new_pal)) c('orange', 'royalblue', 'green')[seq_len(max(n_grp, 1))] else new_pal
  
  p <- ggplot(ce_df, aes(x = .data[[x_nm]], y = estimate__))
  
  if (add_bg_points) {
    y_nm <- as.character(as.formula(model$formula$formula)[[2]])
    bg_df <- dat
    if (grp_is_continuous) {
      q_vals_raw <- quantile(dat[[grp_nm]], group_quantiles, na.rm = TRUE)
      bg_df[[grp_nm]] <- factor(q_labels[max.col(-abs(outer(dat[[grp_nm]], q_vals_raw, '-')))], levels = q_labels)
      p <- p + geom_point(data = bg_df, aes(x = .data[[x_nm]], y = .data[[y_nm]], colour = .data[[grp_nm]]), alpha = alpha.point, size = size.point, inherit.aes = FALSE)
    } else if (!is.null(grp_nm)) {
      p <- p + geom_point(data = bg_df, aes(x = .data[[x_nm]], y = .data[[y_nm]], colour = .data[[grp_nm]]), alpha = alpha.point, size = size.point, inherit.aes = FALSE)
    } else {
      p <- p + geom_point(data = bg_df, aes(x = .data[[x_nm]], y = .data[[y_nm]]), colour = 'grey50', alpha = alpha.point, size = size.point, inherit.aes = FALSE)
    }
  }
  
  if (!is.null(grp_nm)) {
    p <- p + aes(color = .data[[grp_nm]], fill = .data[[grp_nm]]) + geom_ribbon(data = ce_df, aes(ymin = lower__, ymax = upper__), alpha = 0.15, colour = NA) + geom_line(linewidth = 1.1) + scale_color_manual(values = pal, name = if (!is.null(group_label)) group_label else grp_nm) + scale_fill_manual(values = pal, guide = 'none')
  } else {
    p <- p + geom_ribbon(aes(ymin = lower__, ymax = upper__), alpha = 0.15, fill = 'steelblue', colour = NA) + geom_line(linewidth = 1.1, color = 'steelblue')
  }
  
  p + theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank(), legend.position = 'bottom') + labs(x = if (!is.null(x_label)) x_label else x_nm, y = y_label, title = title, subtitle = subtitle)
}

# other functions:
safe_bold_label <- function(title) {
  expr_txt <- paste0('bold(', title, ')')
  ok <- tryCatch({ parse(text = expr_txt); TRUE }, error = function(e) FALSE)
  if (!ok) expr_txt <- paste0("bold('", gsub("'", '', title), "')")
  expr_txt
}

response_var <- function(model) { as.character(formula(model)$formula[[2]]) }

ce_line <- function(model, var) { conditional_effects(model, effects = var, plot = FALSE)[[var]] }

mean_ci <- function(x) { x <- na.omit(x); m <- mean(x); se <- sd(x) / sqrt(length(x)); ci <- 1.96 * se; tibble(mean = m, lo = m - ci, hi = m + ci, sd = sd(x)) }

brms_name <- function(model_name, where = pth2models){ file.path(where, model_name) }






