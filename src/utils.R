################################################################################
# Script: utils.R
# Author: Gabriele Midolo
# Description: Helper functions for posterior plotting, custom themes, and
#              summary statistics.

# NOTE: The functions in section #2 were generated with Claude (AI) (Sonnet 5.5) 
#       but manually checked by the author of the R code (Gabriele Midolo)

################################################################################

# 1. FUNCTIONS FOR PLOTTING ####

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
    labs(x = paste0('Posterior median [', widths[1] * 100, '% and ', widths[2] * 100, '% CI]'), y = NULL, title = title)
}


# Combined multi-model multi-panel coefficient plot
plot_multi_brms_coefs <- function(
    full_A = NULL, dry_A = NULL, mesic_A = NULL, wet_A = NULL,
    title_A = '**A** Species richness change',
    full_B = NULL, dry_B = NULL, mesic_B = NULL, wet_B = NULL,
    title_B = '**B** Compositional dissimilarity',
    full_C = NULL, dry_C = NULL, mesic_C = NULL, wet_C = NULL,
    title_C = '**C** Mean nutrient indicator change',
    full_D = NULL, dry_D = NULL, mesic_D = NULL, wet_D = NULL,
    title_D = '**D** Mean moisture indicator change',
    exclude_intercept = TRUE, exclude_pattern = NULL, rename_labels = NULL,
    ref_line = 0, widths = c(0.50, 0.95), point_size = 2.5,
    title_size = 11.5, r2_size = 9,
    color_dry = '#E69F00', color_mesic = '#009E73', color_wet = '#0072B2',
    ncol = 2
) {
  term_lut <- c(
    'delta_CA' = 'ΔCore Area',
    'delta_NP' = 'ΔNo. Patches',
    'protected_restrictedprotected' = 'Protected site',
    'protectedprotected' = 'Protected site\n(all designations)',
    'gs_temp_change_decade' = 'Warming',
    'countryCZSK' = 'Country (CZSK)',
    'elevation' = 'Elevation',
    'timespan' = 'Timespan',
    'dist_meters' = 'Relocation distance',
    'historic_plot_size_log' = 'Base plot size',
    'log_area_ratio' = 'ΔPlot size',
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
    paste(sides, collapse = ' × ')
  }
  
  display_order <- c(
    'Timespan', 'ΔCore Area', 'ΔNo. Patches', 'Protected site',
    'Protected site\n(all designations)', 'Warming', 'Country (CZSK)',
    'Elevation', 'Relocation distance', 'Base plot size',
    'ΔPlot size', 'Timespan × ΔCore Area', 'Timespan × ΔNo. Patches',
    'Timespan × Protected site', 'Timespan × Protected site\n(all designations)',
    'Timespan × Warming', 'Grassland: Dry', 'Grassland: Mesic', 'Grassland: Wet'
  )
  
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
    
    if (exclude_intercept) {
      summ <- summ %>% filter(!str_detect(parameter, 'Intercept'))
    }
    
    if (!is.null(exclude_pattern)) {
      summ <- summ %>% filter(!str_detect(parameter, exclude_pattern))
    }
    
    summ <- summ %>%
      mutate(
        label = vapply(parameter, clean_param, character(1)),
        is_sig = pd >= 0.95,
        habitat = hab_name,
        r2 = r2_val
      )
    
    if (!is.null(rename_labels)) {
      summ <- summ %>%
        mutate(label = ifelse(label %in% names(rename_labels), rename_labels[label], label))
    }
    
    summ
  }
  
  panel_def <- list(
    A = list(
      title = title_A,
      xlab = bquote(log[10](S[resurvey] / S[historical])~'['*.(widths[1] * 100)*'% and '*.(widths[2] * 100)*'% CI]'),
      paths = list(Full = full_A, Dry = dry_A, Mesic = mesic_A, Wet = wet_A)
    ),
    B = list(
      title = title_B,
      xlab = bquote('logit(Jaccard)'~'['*.(widths[1] * 100)*'% and '*.(widths[2] * 100)*'% CI]'),
      paths = list(Full = full_B, Dry = dry_B, Mesic = mesic_B, Wet = wet_B)
    ),
    C = list(
      title = title_C,
      xlab = bquote(Delta*CM[N]~'['*.(widths[1] * 100)*'% and '*.(widths[2] * 100)*'% CI]'),
      paths = list(Full = full_C, Dry = dry_C, Mesic = mesic_C, Wet = wet_C)
    ),
    D = list(
      title = title_D,
      xlab = bquote(Delta*CM[M]~'['*.(widths[1] * 100)*'% and '*.(widths[2] * 100)*'% CI]'),
      paths = list(Full = full_D, Dry = dry_D, Mesic = mesic_D, Wet = wet_D)
    )
  )
  
  color_dry_light <- colorspace::desaturate(color_dry, amount = 0.5) %>% colorspace::lighten(amount = 0.5)
  color_mesic_light <- colorspace::desaturate(color_mesic, amount = 0.5) %>% colorspace::lighten(amount = 0.5)
  color_wet_light <- colorspace::desaturate(color_wet, amount = 0.5) %>% colorspace::lighten(amount = 0.5)
  
  cols <- c(
    'Full.TRUE' = '#000000', 'Dry.TRUE' = color_dry, 'Mesic.TRUE' = color_mesic, 'Wet.TRUE' = color_wet,
    'Full.FALSE' = '#ababab', 'Dry.FALSE' = color_dry_light, 'Mesic.FALSE' = color_mesic_light, 'Wet.FALSE' = color_wet_light
  )
  
  fills <- c(
    'Full.TRUE' = 'white', 'Dry.TRUE' = 'white', 'Mesic.TRUE' = 'white', 'Wet.TRUE' = 'white',
    'Full.FALSE' = '#ababab', 'Dry.FALSE' = color_dry_light, 'Mesic.FALSE' = color_mesic_light, 'Wet.FALSE' = color_wet_light,
    'grid1' = 'grey85', 'grid2' = 'grey80'
  )
  
  make_panel <- function(p, show_legend = FALSE) {
    panel_data <- imap(p$paths, ~ process_model(.x, .y)) %>% compact() %>% bind_rows()
    if (nrow(panel_data) == 0) return(NULL)
    
    r2_label <- panel_data %>%
      distinct(habitat, r2) %>%
      arrange(match(habitat, c('Full', 'Dry', 'Mesic', 'Wet'))) %>%
      transmute(x = paste0(habitat, '=', r2)) %>%
      pull(x) %>%
      paste(collapse = ', ') %>%
      paste0('R²: ', .)
    
    labels_present <- display_order[display_order %in% unique(panel_data$label)]
    unknown_labels <- setdiff(unique(panel_data$label), labels_present)
    labels_present <- c(labels_present, unknown_labels)
    
    panel_data <- panel_data %>%
      mutate(
        label = factor(label, levels = rev(labels_present)),
        habitat = factor(habitat, levels = rev(c('Full', 'Dry', 'Mesic', 'Wet'))),
        hab_sig = interaction(habitat, is_sig, sep = '.')
      )
    
    bg_df <- tibble(
      label = factor(levels(panel_data$label), levels = levels(panel_data$label)),
      y_num = seq_along(levels(panel_data$label))
    ) %>% mutate(bg_fill = ifelse(y_num %% 2 == 0, 'grid1', 'grid2'))
    
    n_labels <- nlevels(panel_data$label)
    
    ggplot(panel_data, aes(y = label, group = habitat)) +
      geom_tile(
        data = bg_df, aes(y = label, x = ref_line, fill = bg_fill),
        width = Inf, height = 1, inherit.aes = FALSE, color = NA, alpha = 0.35
      ) +
      geom_rect(xmin = -Inf, xmax = Inf, ymin = n_labels + 0.5, ymax = Inf, fill = 'white', color = NA, inherit.aes = FALSE) +
      geom_segment(x = ref_line, xend = ref_line, y = 0.4, yend = n_labels + 0.5, color = 'grey40', linewidth = 0.5, inherit.aes = FALSE) +
      geom_linerange(aes(xmin = lo_wide, xmax = hi_wide, color = hab_sig), position = position_dodge(width = 0.9), linewidth = 0.7) +
      geom_linerange(aes(xmin = lo_narrow, xmax = hi_narrow, color = hab_sig), position = position_dodge(width = 0.9), linewidth = 1.8) +
      geom_point(aes(x = median, color = hab_sig, fill = hab_sig), position = position_dodge(width = 0.9), size = point_size, shape = 21, stroke = 1.2) +
      annotate('text', x = -Inf, y = Inf, label = r2_label, hjust = -0.05, vjust = 1.4, size = r2_size, size.unit = 'pt', color = 'grey25') +
      scale_color_manual(values = cols, breaks = c('Full.TRUE', 'Dry.TRUE', 'Mesic.TRUE', 'Wet.TRUE'), labels = c('Full', 'Dry', 'Mesic', 'Wet'), name = 'Model set:') +
      scale_fill_manual(values = fills, breaks = c('Full.TRUE', 'Dry.TRUE', 'Mesic.TRUE', 'Wet.TRUE'), labels = c('Full', 'Dry', 'Mesic', 'Wet'), name = 'Model set:') +
      scale_y_discrete(expand = expansion(add = c(0.6, 1.2))) +
      scale_x_continuous(breaks = breaks_pretty(n = 4)) +
      labs(title = p$title, x = p$xlab, y = NULL) +
      theme_minimal(base_size = 12) +
      theme(
        panel.ontop = FALSE,
        panel.background = element_rect(fill = NA, color = NA),
        panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.5),
        panel.grid.major.x = element_line(colour = 'grey60', linewidth = 0.5, linetype = 2),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_markdown(size = title_size, hjust = 0, margin = margin(b = 6)),
        axis.title.x = element_text(size = 10, color = 'black', margin = margin(t = 1)),
        axis.text.x = element_text(color = 'black'),
        axis.text.y = element_text(size = 10, color = 'black'),
        legend.position = if (show_legend) 'bottom' else 'none',
        legend.box.spacing = unit(0, 'pt')
      )
  }
  
  plots <- compact(list(
    make_panel(panel_def$A, show_legend = TRUE),
    make_panel(panel_def$B, show_legend = TRUE),
    make_panel(panel_def$C, show_legend = TRUE),
    make_panel(panel_def$D, show_legend = TRUE)
  ))
  
  if (length(plots) == 0) return(NULL)
  if (length(plots) == 1) return(plots[[1]])
  
  ncol_eff <- min(ncol, length(plots))
  plots <- imap(plots, function(p, i) {
    if ((i - 1) %% ncol_eff != 0) {
      p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    }
    p
  })
  
  patchwork::wrap_plots(plots, ncol = ncol_eff) +
    patchwork::plot_layout(guides = 'collect') +
    patchwork::plot_annotation(
      theme = theme(plot.margin = margin(t = 5.5, r = 5.5, b = 2, l = 5.5))
    ) &
    theme(
      legend.position    = 'bottom',
      legend.box         = 'horizontal',
      legend.margin      = margin(0, 0, 0, 0),     # no padding around the legend
      legend.box.margin  = margin(0, 0, 0, 0),
      legend.box.spacing = unit(3, 'pt'),          # gap between panels and legend
      legend.title       = element_text(size = 10),
      legend.text        = element_text(size = 10),
      legend.key.height  = unit(10, 'pt'),
      legend.key.width   = unit(16, 'pt')
    )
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
    # assign each observation to its nearest quantile value
    q_raw  <- quantile(dat[[grp_nm]], group_quantiles, na.rm = TRUE)
    bin_id <- max.col(-abs(outer(dat[[grp_nm]], q_raw, '-')), ties.method = 'first')
    rng <- split(dat[[grp_nm]], factor(bin_id, levels = seq_along(q_raw)))
    q_labels <- paste0(round(q_raw), ' (', vapply(rng, min, numeric(1)), '–',
                       vapply(rng, max, numeric(1)), ')')
    
    ce_df[[grp_nm]] <- factor(round(ce_df[[grp_nm]], 8),
                              levels = round(sort(as.numeric(q_raw)), 8),
                              labels = q_labels)
  }
  
  n_grp <- if (!is.null(grp_nm)) nlevels(factor(ce_df[[grp_nm]])) else 0
  pal <- if (is.null(new_pal)) c('brown1', 'grey20', 'blue')[seq_len(max(n_grp, 1))] else new_pal
  
  p <- ggplot(ce_df, aes(x = .data[[x_nm]], y = estimate__))
  
  if (add_bg_points) {
    y_nm <- as.character(as.formula(model$formula$formula)[[2]])
    bg_df <- dat
    if (grp_is_continuous) {
      bg_df[[grp_nm]] <- factor(q_labels[bin_id], levels = q_labels)
      p <- p + geom_point(data = bg_df, aes(x = .data[[x_nm]], y = .data[[y_nm]], colour = .data[[grp_nm]]), alpha = alpha.point, size = size.point, inherit.aes = FALSE, shape = 16)
    } else if (!is.null(grp_nm)) {
      p <- p + geom_point(data = bg_df, aes(x = .data[[x_nm]], y = .data[[y_nm]], colour = .data[[grp_nm]]), alpha = alpha.point, size = size.point, inherit.aes = FALSE, shape = 16)
    } else {
      p <- p + geom_point(data = bg_df, aes(x = .data[[x_nm]], y = .data[[y_nm]]), colour = 'grey50', alpha = alpha.point, size = size.point, inherit.aes = FALSE, shape = 16)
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


# 2. HELPER FUNCTIONS FOR PLOTTING ####

# NOTE: the following functions were generated with Claude (AI) (Sonnet 5.5)
# but checked by the author of the R code (Gabriele Midolo)

# clean coefficient names between model.matrix and brms 
clean_term <- function(x) {
  x <- gsub('[^[:alnum:]_.:]', '', x)
  vapply(strsplit(x, ':', fixed = TRUE), function(s) paste(sort(s), collapse = ':'), character(1))
}

# environment in which scale() uses fixed center/scale from the reference data
fixed_scale_env <- function(ref) {
  env <- new.env(parent = globalenv())
  env$scale <- function(x, ...) {
    nm <- deparse(substitute(x))
    (x - mean(ref[[nm]])) / sd(ref[[nm]])
  }
  env
}

# get linear predictor (plots x draws)
linpred_draws <- function(m, newdat, ref = dat) {
  f <- m$formula$formula
  environment(f) <- fixed_scale_env(ref)
  X <- model.matrix(delete.response(terms(f)), data = newdat)
  colnames(X) <- clean_term(colnames(X))
  d <- as_draws_df(m)
  bcols <- grep('^b_', names(d), value = TRUE)
  B <- as.matrix(as.data.frame(d)[, bcols])
  colnames(B) <- clean_term(sub('^b_', '', bcols))
  stopifnot(all(colnames(X) %in% colnames(B)), nrow(X) == nrow(newdat))
  list(eta = X %*% t(B[, colnames(X), drop = FALSE]),
       zoi = if ('zoi' %in% names(d)) d$zoi else NULL,
       coi = if ('coi' %in% names(d)) d$coi else NULL)
}

# expected response (plots x draws)
expected <- function(lp, family = c('gaussian', 'zoib')) {
  family <- match.arg(family)
  if (family == 'gaussian') return(lp$eta)
  mu <- sweep(plogis(lp$eta), 2, 1 - lp$zoi, '*')
  sweep(mu, 2, lp$zoi * lp$coi, '+')
}

# posterior draws of the average contrast between two scenarios
contrast <- function(m, family, scenario1, scenario0 = identity, ref = dat) {
  E1 <- expected(linpred_draws(m, scenario1(ref), ref), family)
  E0 <- expected(linpred_draws(m, scenario0(ref), ref), family)
  colMeans(E1) - colMeans(E0)
}

# scenario builders
add <- function(var, delta) function(d) { d[[var]] <- d[[var]] + delta; d }
set_fac <- function(var, level) function(d) {
  d[[var]] <- factor(rep(level, nrow(d)), levels = levels(dat[[var]])); d }
then    <- function(f, g) function(d) g(f(d))   # apply f, then g

# percentage point converter
pct <- function(x) (10^x - 1) * 100

# summary function
summ <- function(x, label, unit, scale = 1) {
  x <- x * scale
  h <- bayestestR::hdi(x, ci = 0.95)
  tibble(quantity = label, unit = unit, median = median(x),
         hdi_low = h$CI_low, hdi_high = h$CI_high,
         pd = max(mean(x > 0), mean(x < 0)))
}