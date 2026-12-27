model_index <- function(models, model) {
  nm <- vapply(models, `[[`, "", "name")
  i <- which(nm == model | startsWith(nm, paste0(model, "_")))
  if (length(i) != 1) stop("model '", model, "' found ", length(i), " times. Available: ", paste(nm, collapse = ", "))
  i
}

model_comparison <- function(models) {
  dplyr::bind_rows(lapply(models, function(m) {
    s <- summary(m$fit)
    data.frame(
      model = m$name, hypothesis = m$hypothesis, response = all.vars(m$fit$formula)[1],
      n = s$n,
      df_ML = attr(stats::logLik(m$fit_ml), "df"),
      AIC_ML = stats::AIC(m$fit_ml),
      r2_adj_REML = s$r.sq,
      deviance_explained_REML = s$dev.expl,
      formula = m$formula
    )
  })) |>
    dplyr::mutate(delta_AIC = AIC_ML - min(AIC_ML), .after = AIC_ML, .by = response) |>
    dplyr::arrange(response, AIC_ML)
}

model_terms <- function(models) {
  dplyr::bind_rows(lapply(models, function(m) {
    s <- summary(m$fit)
    p <- data.frame(model = m$name, type = "parametric", term = rownames(s$p.table),
                    estimate = s$p.table[, 1], se = s$p.table[, 2], statistic = s$p.table[, 3],
                    p_value = s$p.table[, 4], row.names = NULL)
    sm <- data.frame(model = m$name, type = "smooth", term = rownames(s$s.table),
                     edf = s$s.table[, "edf"], ref_df = s$s.table[, "Ref.df"],
                     statistic = s$s.table[, 3], p_value = s$s.table[, 4], row.names = NULL)
    dplyr::bind_rows(p, sm)
  }))
}


# readable names for model terms -----------------------------------------------

term_labels <- c(
  "treeage" = "Tree age", "ACSage" = "ACS age", "PC1_c" = "PC1 climate",
  "PC1_s" = "PC1 soil", "l_contag" = "Contagion", "l_ed" = "Edge density", "sd_slope" = "Slope SD",
  "l_shdi" = "Shannon diversity",
  "s(swf_beyond)" = "SWF mean", "s(l_shdi)" = "Shannon diversity",
  "s(prop_swf_within)" = "In-field complexity", "s(R):SWF" = "SWF by distance from field boundary (functional)",
  "s(distance_to_tree_strip)" = "Distance", "ti(distance_to_tree_strip,treeage)" = "Distance x tree age",
  "ti(swf_beyond,prop_swf_within)" = "SWF mean x in-field complexity",
  "ti(l_shdi,prop_swf_within)" = "Shannon x in-field complexity", "s(key34)" = "Random: field x year x crop"
)

nice_term <- function(x) {
  out <- ifelse(x %in% names(term_labels), term_labels[x], x)
  out <- sub("^crop_unified", "Crop: ", out)
  out <- sub("^s\\(distance_to_tree_strip\\):crop_unified", "Distance: ", out)
  unname(out)
}

sig_class <- function(p) {
  cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("p < 0.001", "p < 0.01", "p < 0.05", "n.s."))
}

# parametric effects of all models as % change in yield with 95% CI -----------
plot_coef_forest <- function(models, file) {
  lv <- vapply(models, `[[`, "", "name")
  d <- model_terms(models) |>
    dplyr::filter(type == "parametric", term != "(Intercept)") |>
    dplyr::mutate(
      effect = 100 * (exp(estimate) - 1),
      lwr = 100 * (exp(estimate - 1.96 * se) - 1),
      upr = 100 * (exp(estimate + 1.96 * se) - 1),
      significant = ifelse(p_value < 0.05, "p < 0.05", "n.s."),
      term = nice_term(term),
      model = factor(model, levels = rev(lv))
    )
  p <- ggplot(d, aes(effect, model, colour = significant)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = lwr, xmax = upr), width = 0.2, orientation = "y") +
    geom_point(size = 2) +
    facet_wrap(~ term, scales = "free_x", ncol = 5) +
    scale_colour_manual(values = c("p < 0.05" = "#3C5488", "n.s." = "grey65")) +
    labs(x = "Effect on yield (%) with 95% CI", y = NULL, colour = NULL) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(size = 18)
    )
  print(p)  # shows it in the plot pane when run interactively
  save_plot(p, file, 18, 7)
}

# smooth terms of all models: significance and edf ---------------------------
plot_smooth_heatmap <- function(models, file) {
  lv <- vapply(models, `[[`, "", "name")
  d <- model_terms(models) |>
    dplyr::filter(type == "smooth") |>
    dplyr::mutate(term = nice_term(term), significance = sig_class(p_value),
                  model = factor(model, levels = lv))
  order_terms <- unique(d$term)
  order_terms <- rev(c(setdiff(order_terms, "Random: field x year x crop"), "Random: field x year x crop"))
  d$term <- factor(d$term, levels = order_terms)
  p <- ggplot(d, aes(model, term, fill = significance)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.1f", edf)), size = 14 / ggplot2::.pt) +
    scale_fill_manual(values = c("p < 0.001" = "#3C5488", "p < 0.01" = "#7E8FB8",
                                 "p < 0.05" = "#BEC7DC", "n.s." = "grey95"), drop = FALSE) +
    labs(x = NULL, y = NULL, fill = NULL, caption = "Numbers = effective degrees of freedom (1 = linear)") +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid = element_blank())
  save_plot(p, file, 9, 7)
}

model_kcheck <- function(models) {
  dplyr::bind_rows(lapply(models, function(m) {
    k <- mgcv::k.check(m$fit)
    data.frame(model = m$name, term = rownames(k), k, row.names = NULL, check.names = FALSE)
  }))
}

save_model_tables <- function(models, dir) {
  c(save_table(model_comparison(models), file.path(dir, "model_comparison_aic.csv")),
    save_table(model_terms(models), file.path(dir, "model_terms.csv")),
    save_table(model_kcheck(models), file.path(dir, "model_kcheck.csv")))
}

save_model_figures <- function(models, dir) {
  unlist(lapply(models, function(m) {
    f_check <- file.path(dir, paste0(m$name, "_diagnostics.png"))
    tmp <- png_open(width = 2400, height = 2400, res = 300)
    graphics::par(mfrow = c(2, 2))
    utils::capture.output(mgcv::gam.check(m$fit, pch = 16, cex = 0.5))
    png_close(tmp, f_check)
    
    f_smooth <- file.path(dir, paste0(m$name, "_smooths.png"))
    tmp <- png_open(width = 3000, height = 3000, res = 300)
    plot(m$fit, pages = 1, shade = TRUE, shade.col = "lightblue", seWithMean = TRUE,
         scale = 0, residuals = TRUE, pch = 16, cex = 0.3, col = "grey50")
    png_close(tmp, f_smooth)
    
    c(f_check, f_smooth)
  }))
}

plot_distance_crop_yield <- function(moddata, file, y = "yield_tha", ylab = "Yield (t/ha)") {
  moddata$yield_plot <- moddata[[y]]
  okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                 "#0072B2", "#D55E00", "#CC79A7", "#999999")
  p <- ggplot(moddata, aes(distance_to_tree_strip, yield_plot)) +
    geom_jitter(aes(colour = field), width = 0.3, height = 0, alpha = 0.45, size = 1.2) +
    stat_summary(fun.data = mean_se, geom = "pointrange", colour = "black", size = 0.35) +
    facet_wrap(~ crop_unified, scales = "free_y") +
    scale_colour_manual(values = okabe_ito) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3))) +
    labs(x = "Distance to tree strip (m)", y = ylab, colour = "Field") +
    theme_bw(base_size = 12) +
    theme(legend.position = "right",
          legend.title = element_text(size = 15),
          legend.text = element_text(size = 13),
          strip.background = element_rect(fill = "white", colour = "grey30"),
          strip.text = element_text(size = 20))
  save_plot(p, file, 11, 7)
}


# typical-value row: numeric covariates at their median, other columns from the first row
typical_rows <- function(data, n) {
  nd <- data[rep(1, n), ]
  for (v in names(data)) {
    if (is.numeric(data[[v]]) && !is.matrix(data[[v]])) nd[[v]] <- stats::median(data[[v]], na.rm = TRUE)
  }
  nd
}

random_labels <- function(m) {
  grep("key34|field|year|crop_season", vapply(m$smooth, `[[`, "", "label"), value = TRUE)
}

plot_distance_by_crop <- function(models, data, file, model = "m01c", ylab = "Predicted yield (t/ha)") {
  m <- models[[model_index(models, model)]]$fit
  grid <- expand.grid(distance_to_tree_strip = seq(min(data$distance_to_tree_strip),
                                                   max(data$distance_to_tree_strip), length.out = 100),
                      crop_unified = levels(data$crop_unified))
  nd <- typical_rows(data, nrow(grid))
  nd$distance_to_tree_strip <- grid$distance_to_tree_strip
  nd$crop_unified <- factor(grid$crop_unified, levels = levels(data$crop_unified))
  pr <- stats::predict(m, nd, type = "link", se.fit = TRUE, exclude = random_labels(m))
  grid$fit <- exp(pr$fit)
  grid$lwr <- exp(pr$fit - 1.96 * pr$se.fit)
  grid$upr <- exp(pr$fit + 1.96 * pr$se.fit)
  rng <- dplyr::summarise(data, lo = min(distance_to_tree_strip), hi = max(distance_to_tree_strip), .by = crop_unified)
  grid <- dplyr::left_join(grid, rng, by = "crop_unified") |>
    dplyr::filter(distance_to_tree_strip >= lo, distance_to_tree_strip <= hi)
  p <- ggplot(grid, aes(distance_to_tree_strip, fit)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = col_system[["agroforestry"]], alpha = 0.25) +
    geom_line(colour = col_system[["agroforestry"]]) +
    facet_wrap(~ crop_unified, scales = "free_y") +
    labs(x = "Distance to tree strip (m)", y = paste0(ylab, ", ", model, ", other covariates at median")) +
    theme_bw()
  save_plot(p, file, 9, 6)
}

plot_aic <- function(models, file) {
  d <- model_comparison(models) |>
    dplyr::mutate(model = factor(model, levels = rev(vapply(models, `[[`, "", "name"))),
                  hypothesis_group = factor(dplyr::case_when(
                    grepl("^m00", model)  ~ "Baseline",
                    grepl("^m01d", model) ~ "H1: functional SWF effect",
                    grepl("^m01", model)  ~ "H1: beyond the field",
                    grepl("^m02", model)  ~ "H2: + in-field complexity"),
                    levels = c("Baseline", "H1: beyond the field", "H1: functional SWF effect",
                               "H2: + in-field complexity")))
  p <- ggplot(d, aes(delta_AIC, model, fill = hypothesis_group)) +
    geom_col() +
    ggsci::scale_fill_npg() +
    geom_vline(xintercept = 2, linetype = "dashed", colour = "grey40") +
    labs(x = expression(Delta * "AIC (ML) relative to the best model"), y = NULL, fill = NULL) +
    theme_bw() +
    theme(legend.position = "bottom")
  save_plot(p, file, 13, 0.3 * nrow(d) + 2)
}

# functional SWF effect beta(r) as a ggplot object (purple for agroforestry, yellow for control)
# functional SWF effect as % yield change per +step woody share at a distance from the field boundary
swf_function_data <- function(models, data, model = "m01d", step = 0.1) {
  m <- models[[model_index(models, model)]]$fit
  r <- seq(min(data$R), max(data$R), length.out = 100)
  nd <- typical_rows(data, length(r))
  nd$R <- matrix(r, ncol = 1)
  nd$SWF <- matrix(1, nrow = length(r), ncol = 1)
  X <- stats::predict(m, nd, type = "lpmatrix")
  sm <- m$smooth[[which(vapply(m$smooth, `[[`, "", "label") == "s(R):SWF")]]
  cols <- sm$first.para:sm$last.para
  beta <- drop(X[, cols] %*% stats::coef(m)[cols])
  se <- sqrt(rowSums((X[, cols] %*% m$Vp[cols, cols]) * X[, cols]))
  data.frame(r = r,
             eff = 100 * (exp(step * beta) - 1),
             lwr = 100 * (exp(step * (beta - 1.96 * se)) - 1),
             upr = 100 * (exp(step * (beta + 1.96 * se)) - 1))
}

swf_ylab <- "Yield change (%) per +10 %\nSWF increase at the distance"

plot_swf_function <- function(models, data, file, model = "m01d",
                              system = as.character(unique(data$control_field))[1]) {
  colr <- col_system[[system]]
  p <- ggplot(swf_function_data(models, data, model), aes(r, eff)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = colr, alpha = 0.25) +
    geom_line(colour = colr, linewidth = 0.9) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    labs(x = "Distance from the field boundary (m)", y = swf_ylab) +
    theme_bw()
  save_plot(p, file, 7, 4.5)
}
# H2 -------------------------------------------------------------------------

plot_heterogeneity_space <- function(moddata, beyond, infield, file) {
  d <- dplyr::distinct(moddata, field, year, .data[[beyond]], .data[[infield]])
  p <- ggplot(d, aes(.data[[beyond]], .data[[infield]], colour = field)) +
    geom_point(size = 3) +
    ggsci::scale_colour_npg() +
    labs(x = paste("Beyond-field heterogeneity:", beyond),
         y = paste("In-field complexity:", infield), colour = "field") +
    theme_bw()
  save_plot(p, file, 7, 5)
}

plot_interaction_raw <- function(moddata, beyond, infield, file) {
  d <- moddata |>
    dplyr::mutate(yield_crop = yield_tha / mean(yield_tha), .by = crop_unified) |>
    dplyr::summarise(yield_crop = mean(yield_crop),
                     .by = c(field, year, crop_unified, dplyr::all_of(c(beyond, infield)))) |>
    dplyr::mutate(infield_class = ifelse(.data[[infield]] > stats::median(.data[[infield]]),
                                         "high in-field complexity", "low in-field complexity"))
  p <- ggplot(d, aes(.data[[beyond]], yield_crop, colour = infield_class)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_point(alpha = 0.7) +
    geom_smooth(method = "lm", formula = y ~ poly(x, 2), se = TRUE) +
    ggsci::scale_colour_npg() +
    labs(x = paste("Beyond-field heterogeneity:", beyond),
         y = "Yield relative to crop mean (field x year x crop means)", colour = NULL) +
    theme_bw() +
    theme(legend.position = "bottom")
  save_plot(p, file, 7, 5)
}

plot_interaction_model <- function(models, data, beyond, infield, file, model = "m02d_c.s.b.d.bc.bt.int_swf.int_shdi") {
  m <- models[[model_index(models, model)]]$fit
  q <- stats::quantile(data[[infield]], c(0.1, 0.5, 0.9), na.rm = TRUE)
  grid <- expand.grid(b = seq(min(data[[beyond]]), max(data[[beyond]]), length.out = 100), i = q)
  nd <- typical_rows(data, nrow(grid))
  nd[[beyond]] <- grid$b
  nd[[infield]] <- grid$i
  X <- stats::predict(m, nd, type = "lpmatrix")
  labs_s <- vapply(m$smooth, `[[`, "", "label")
  keep <- labs_s[grepl(beyond, labs_s, fixed = TRUE) | labs_s == paste0("s(", infield, ")")]
  cols <- unlist(lapply(m$smooth[labs_s %in% keep], function(s) s$first.para:s$last.para))
  eta <- drop(X[, cols] %*% stats::coef(m)[cols])
  se <- sqrt(rowSums((X[, cols] %*% m$Vp[cols, cols]) * X[, cols]))
  grid$level <- factor(grid$i, labels = c("low (10th percentile)", "median", "high (90th percentile)"))
  grid$fit <- exp(eta)
  grid$lwr <- exp(eta - 1.96 * se)
  grid$upr <- exp(eta + 1.96 * se)
  peaks <- dplyr::slice_max(grid, fit, n = 1, by = level)
  p <- ggplot(grid, aes(b, fit, colour = level, fill = level)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1) +
    geom_point(data = peaks, size = 3, shape = 21, colour = "black") +
    geom_rug(data = data.frame(b = unique(data[[beyond]])), aes(b), inherit.aes = FALSE) +
    ggsci::scale_colour_npg() + ggsci::scale_fill_npg() +
    labs(x = paste("Beyond-field heterogeneity:", beyond), y = paste("Multiplicative effect on yield,", model),
         colour = "In-field complexity", fill = "In-field complexity") +
    theme_bw() +
    theme(legend.position = "bottom")
  save_plot(p, file, 7, 5)
}

significantterms <- function(models){
  df <- model_terms(models)
  df |> 
    dplyr::filter()
}


# SWF profile around each field: distance 100-1000 m from the field boundary, in-field share plotted at "within field" --------

plot_swf_profiles <- function(swf, file) {
  sys_lab <- c(agroforestry = "Agroforestry", control = "Control")
  add_panel <- function(d) {
    d$panel <- paste0(sys_lab[as.character(d$control_field)], ": ", d$field)
    lv <- unique(d$panel[order(d$control_field, d$field)])
    d$panel <- factor(d$panel, levels = lv)
    d
  }
  profiles <- swf |>
    tidyr::pivot_longer(dplyr::starts_with("swf_d"), names_to = "dist_col", values_to = "prop") |>
    dplyr::mutate(distance = as.numeric(sub("swf_d", "", dist_col))) |>
    add_panel()
  within <- add_panel(dplyr::mutate(swf, distance = 0, prop = prop_swf_within))
  profiles$group <- paste(profiles$control_field, profiles$swf_year)
  within$group <- paste(within$control_field, within$swf_year)
  shades <- c(stats::setNames(col_acs_shades, paste("agroforestry", c(2015, 2018, 2021))),
              stats::setNames(col_ctrl_shades, paste("control", c(2015, 2018, 2021))))
  p <- ggplot(profiles, aes(distance, prop, colour = group)) +
    geom_vline(xintercept = 50, linetype = "dotted", colour = "grey50") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.5) +
    geom_point(data = within, shape = 17, size = 3.5) +
    facet_wrap(~ panel, ncol = 4) +
    scale_x_continuous(breaks = c(0, seq(200, 1000, 200)),
                       labels = c("within\nfield", seq(200, 1000, 200))) +
    scale_colour_manual(values = shades, labels = function(x) sub("^(\\w)", "\\U\\1", x, perl = TRUE)) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = "Distance from field boundary (m)", y = "Proportion of small woody features",
         colour = "SWF reference year") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = col_strip, colour = "grey30"),
          strip.text = element_text(size = 13),
          panel.spacing.x = grid::unit(1.2, "lines"))
  save_plot(p, file, 12, 11)
}


# yield along the distance gradient per field: colour = crop, line --------
plot_yield_by_field <- function(moddata, file, y = "yield_tha", ylab = "Yield (t/ha)") {
  infield <- moddata |>
    dplyr::summarise(lo = min(prop_swf_within), hi = max(prop_swf_within), .by = field) |>
    dplyr::mutate(title = ifelse(abs(hi - lo) < 0.005,
                                 sprintf("%s\nin-field SWF = %.2f", field, lo),
                                 sprintf("%s\nin-field SWF = %.2f-%.2f", field, lo, hi)))
  
  d <- moddata |>
    dplyr::summarise(yield = mean(.data[[y]]), .by = c(field, year, crop_unified, distance_to_tree_strip)) |>
    dplyr::left_join(dplyr::select(infield, field, title), by = "field")
  
  p <- ggplot(d, aes(distance_to_tree_strip, yield,
                     colour   = crop_unified,
                     linetype = factor(year),
                     shape    = factor(year),
                     group    = interaction(year, crop_unified))) +
    scale_shape_manual(values = c(16, 17, 15, 18, 1, 2, 0, 5)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    facet_wrap(~ title, ncol = 4, scales = "free_y") +
    ggsci::scale_colour_npg() +
    labs(x = "Distance to tree strip (m)", y = ylab, colour = "Crop", linetype = "Year") +
    theme_bw(base_size = 12) +
    theme(legend.position = "right",
          legend.key.width = grid::unit(1.5, "cm"),
          strip.background = element_rect(fill = col_strip, colour = "grey30"),
          strip.text = element_text(size = 12))
  
  save_plot(p, file, 14,8)
}

# ACS vs control --------------------------------------------------------------

# field profiles: raw data, mean, SD and 95% CI per distance (agroforestry)
# and for the control field, one panel per field
plot_field_profiles <- function(moddata_all, file, y = "yield_tha", ylab = "Yield (t/ha)") {
  d <- moddata_all
  d$value <- d[[y]]
  d$position <- ifelse(d$control_field == "control", "control",
                       format(d$distance_to_tree_strip, trim = TRUE, drop0trailing = TRUE))
  lv <- c(as.character(sort(unique(d$distance_to_tree_strip))), "control")
  d$position <- factor(d$position, levels = lv[lv %in% d$position])
  s <- d |>
    dplyr::summarise(mean = mean(value), sd = stats::sd(value), n = dplyr::n(),
                     .by = c(field, control_field, position)) |>
    dplyr::mutate(ci = stats::qt(0.975, pmax(n - 1, 1)) * sd / sqrt(n))
  p <- ggplot(d, aes(position, value, colour = control_field)) +
    geom_jitter(width = 0.15, height = 0, alpha = 0.25, size = 1) +
    geom_errorbar(data = s, aes(y = mean, ymin = mean - sd, ymax = mean + sd), width = 0, linewidth = 0.5) +
    geom_errorbar(data = s, aes(y = mean, ymin = mean - ci, ymax = mean + ci), width = 0.3, linewidth = 1.1) +
    geom_point(data = s, aes(y = mean), size = 2.5) +
    facet_wrap(~ field, ncol = 4, scales = "free") +
    scale_colour_manual(values = col_system) +
    labs(x = "Distance to tree strip (m) / control field", y = ylab, colour = NULL,
         caption = "Points: raw data; thin bar: mean \u00b1 SD; thick bar: 95% CI of the mean") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = col_strip, colour = "grey30"),
          strip.text = element_text(size = 13))
  save_plot(p, file, 14, 8)
}


# field profile of one site, split into two periods (before / from split_year)
add_period <- function(d, split_year) {
  yr <- as.numeric(as.character(d$year))
  lab <- function(x, txt) sprintf("%s (%d\u2013%d)", txt, min(x), max(x))
  before <- yr[yr < split_year]
  after <- yr[yr >= split_year]
  lv <- c(lab(before, paste("before", split_year)), lab(after, paste("from", split_year)))
  d$period <- factor(ifelse(yr < split_year, lv[1], lv[2]), levels = lv)
  d
}

plot_field_profiles_period <- function(moddata_all, file, site = "Wendhausen", split_year = 2021,
                                       y = "yield_tha", ylab = "Yield (t/ha)") {
  d <- add_period(dplyr::filter(moddata_all, field == site), split_year)
  d$value <- d[[y]]
  d$position <- ifelse(d$control_field == "control", "control",
                       format(d$distance_to_tree_strip, trim = TRUE, drop0trailing = TRUE))
  lv <- c(as.character(sort(unique(d$distance_to_tree_strip))), "control")
  d$position <- factor(d$position, levels = lv[lv %in% d$position])
  s <- d |>
    dplyr::summarise(mean = mean(value), sd = stats::sd(value), n = dplyr::n(),
                     .by = c(period, control_field, position)) |>
    dplyr::mutate(ci = stats::qt(0.975, pmax(n - 1, 1)) * sd / sqrt(n))
  crops <- d |>
    dplyr::summarise(crops = paste(sort(unique(as.character(crop_unified))), collapse = ", "), .by = period)
  p <- ggplot(d, aes(position, value, colour = control_field)) +
    geom_jitter(width = 0.15, height = 0, alpha = 0.25, size = 1) +
    geom_errorbar(data = s, aes(y = mean, ymin = mean - sd, ymax = mean + sd), width = 0, linewidth = 0.5) +
    geom_errorbar(data = s, aes(y = mean, ymin = mean - ci, ymax = mean + ci), width = 0.3, linewidth = 1.1) +
    geom_point(data = s, aes(y = mean), size = 2.5) +
    geom_text(data = crops, aes(x = -Inf, y = Inf, label = crops), inherit.aes = FALSE,
              hjust = -0.05, vjust = 1.5, size = 14 / ggplot2::.pt, colour = "grey30") +
    facet_wrap(~ period, nrow = 1) +
    scale_colour_manual(values = col_system) +
    labs(title = site, x = "Distance to tree strip (m) / control field", y = ylab, colour = NULL,
         caption = "Points: raw data; thin bar: mean \u00b1 SD; thick bar: 95% CI of the mean") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = col_strip, colour = "grey30"))
  save_plot(p, file, 12, 6)
}

# does the distance gradient differ between the periods? two-way ANOVA on ACS plots,
# distance (factor) x period; the interaction term tests a change of the gradient
gradient_period_test <- function(moddata_all, file, site = "Wendhausen", split_year = 2021, y = "yield_rel") {
  d <- add_period(dplyr::filter(moddata_all, field == site, control_field == "agroforestry"), split_year)
  d$value <- d[[y]]
  d$distance <- factor(d$distance_to_tree_strip)
  a <- summary(stats::aov(value ~ distance * period, data = d))[[1]]
  data.frame(site = site, response = y, term = trimws(rownames(a)), df = a[["Df"]],
             F = round(a[["F value"]], 2), p = signif(a[["Pr(>F)"]], 3), row.names = NULL) |>
    save_table(file)
}


# parametric effects of one model, fitted separately for agroforestry and control,
# as % change in yield with 95% CI
plot_effects_compare <- function(models_acs, models_ctrl, file, model = "m02d_c.s.b.d.bc.bt.int_swf.int_shdi") {
  pick <- function(models, system) {
    m <- models[model_index(models, model)]
    model_terms(m) |> dplyr::mutate(control_field = system)
  }
  d <- dplyr::bind_rows(pick(models_acs, "agroforestry"), pick(models_ctrl, "control")) |>
    dplyr::filter(type == "parametric", term != "(Intercept)") |>
    dplyr::mutate(effect = 100 * (exp(estimate) - 1),
                  lwr = 100 * (exp(estimate - 1.96 * se) - 1),
                  upr = 100 * (exp(estimate + 1.96 * se) - 1),
                  significant = ifelse(p_value < 0.05, "p < 0.05", "n.s."),
                  term = nice_term(term))
  p <- ggplot(d, aes(effect, control_field, colour = control_field)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = lwr, xmax = upr), width = 0.2, orientation = "y") +
    geom_point(aes(shape = significant), size = 2.5) +
    scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 1)) +
    scale_colour_manual(values = col_system, guide = "none") +
    facet_wrap(~ term, scales = "free_x", ncol = 4) +
    labs(x = paste("Effect on yield (%) with 95% CI,", model), y = NULL, shape = NULL) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          strip.background = element_rect(fill = col_strip, colour = "grey30"))
  save_plot(p, file, 12, 8)
}


# parametric effects of all models of several model sets (e.g. yield, relative yield, control)
# in one forest plot: one row per model, one bar per set, % change with 95% CI;
# CIs wider than `cap` % are cut at `cap` so one unstable estimate does not squash a panel
plot_coef_forest_sets <- function(model_sets, file,
                                  colours = c("#6A3D9A", "#3C5488", "#FF9F1C"), cap = 200) {
  lv <- unique(unlist(lapply(model_sets, function(ms) vapply(ms, `[[`, "", "name"))))
  d <- dplyr::bind_rows(lapply(names(model_sets), function(s) {
    dplyr::mutate(model_terms(model_sets[[s]]), set = s)
  })) |>
    dplyr::filter(type == "parametric", term != "(Intercept)") |>
    dplyr::mutate(
      effect = 100 * (exp(estimate) - 1),
      lwr = 100 * (exp(estimate - 1.96 * se) - 1),
      upr = pmin(100 * (exp(estimate + 1.96 * se) - 1), cap),
      effect = pmin(effect, cap),
      significant = ifelse(p_value < 0.05, "p < 0.05", "n.s."),
      term = nice_term(term),
      set = factor(set, levels = names(model_sets)),
      y = match(model, rev(lv)) + (length(model_sets) + 1) / 2 * 0.25 - as.numeric(set) * 0.25
    )
  p <- ggplot(d, aes(effect, y, colour = set)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = lwr, xmax = upr), width = 0.15, orientation = "y") +
    geom_point(aes(shape = significant), size = 1.8, fill = "white") +
    facet_wrap(~ term, scales = "free_x", ncol = 5) +
    scale_y_continuous(breaks = seq_along(lv), labels = rev(lv)) +
    scale_colour_manual(values = stats::setNames(colours[seq_along(model_sets)], names(model_sets))) +
    scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 21)) +
    labs(x = "Effect (%) with 95% CI", y = NULL, colour = NULL, shape = NULL,
         caption = paste0("Confidence intervals above +", cap, "% are cut at ", cap, "%")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom",
          panel.grid.minor.y = element_blank(),
          strip.background = element_rect(fill = col_strip, colour = "grey30"),
          strip.text = element_text(size = 12))
  print(p)
  save_plot(p, file, 18, 18)
}



# Field maps: satellite image, agroforestry and control field outlines, scale, north arrow, Germany inset ----

# polygon layer, kept in ETRS89-LAEA (EPSG:3035); shapefiles cut column names to
# 10 characters, so the system column may be called "control_fi"
read_fields <- function(path, field_col = "field", crs = 3035) {
  fields <- sf::st_read(path, quiet = TRUE) |> sf::st_make_valid() |> sf::st_transform(crs)
  sys_col <- grep("^control", names(fields), value = TRUE)[1]
  if (!field_col %in% names(fields) || is.na(sys_col)) {
    stop("read_fields: need a '", field_col, "' and a 'control_field' column; found: ",
         paste(names(fields), collapse = ", "))
  }
  fields$field <- short_field_name(fields[[field_col]])
  fields$control_field <- factor(tolower(trimws(fields[[sys_col]])), levels = names(col_system))
  if (anyNA(fields$control_field)) stop("read_fields: control_field must be 'agroforestry' or 'control'")
  fields
}

# which fields have which system (Gladbacherhof and IhingerHof: agroforestry only)
summarise_fields <- function(fields) {
  as.data.frame.matrix(table(fields$field, fields$control_field))
}


expand_bbox <- function(bb, dist) {
  bb[c("xmin", "ymin")] <- bb[c("xmin", "ymin")] - dist
  bb[c("xmax", "ymax")] <- bb[c("xmax", "ymax")] + dist
  bb
}

# outline colours for the satellite maps (high contrast on green/brown imagery)
map_colours  <- c(agroforestry = "#6A3D9A",   # purple
                  control      = "#FF9F1C")   # tangerine
field_labels <- c(agroforestry = "Agroforestry", control = "Control")

# one map per site: agroforestry and control field on the satellite image
plot_field_map <- function(fields, site, out_dir,
                           buffer_m = 150, zoom = 17, provider = "Esri.WorldImagery",
                           cachedir = file.path(tempdir(), "maptiles"),
                           width_cm = 16, dpi = 300) {
  site_fields <- fields[fields$field == site, ]
  plot_bb <- expand_bbox(sf::st_bbox(site_fields), buffer_m)
  tile_area <- sf::st_as_sfc(expand_bbox(plot_bb, buffer_m))   # larger, so no empty corners after reprojection
  dir.create(cachedir, recursive = TRUE, showWarnings = FALSE)
  img <- maptiles::get_tiles(tile_area, provider = provider, zoom = zoom,
                             crop = TRUE, project = TRUE, cachedir = cachedir)
  
  p <- ggplot() +
    tidyterra::geom_spatraster_rgb(data = img) +
    geom_sf(data = site_fields, fill = NA, colour = "white", linewidth = 2.2) +   # halo for contrast
    geom_sf(data = site_fields, aes(colour = control_field), fill = NA, linewidth = 1) +
    scale_colour_manual(values = map_colours, labels = field_labels, name = NULL, drop = TRUE) +
    ggspatial::annotation_scale(location = "bl", width_hint = 0.25, style = "bar",
                                text_col = "white", line_col = "white", text_cex = 0.8) +
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      height = grid::unit(1.2, "cm"), width = grid::unit(1.2, "cm"),
      style = ggspatial::north_arrow_fancy_orienteering(text_col = "white", line_col = "white",
                                                        fill = c("white", "white"))) +
    coord_sf(crs = 3035, xlim = plot_bb[c("xmin", "xmax")], ylim = plot_bb[c("ymin", "ymax")],
             expand = FALSE, datum = NA) +
    labs(title = site, caption = maptiles::get_credit(provider)) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", size = 13),
          plot.caption = element_text(size = 6, colour = "grey30"),
          legend.position = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification = c(0, 1),
          legend.background = element_rect(fill = scales::alpha("white", 0.85), colour = NA),
          legend.margin = margin(4, 6, 4, 6))
  
  asp <- (plot_bb[["ymax"]] - plot_bb[["ymin"]]) / (plot_bb[["xmax"]] - plot_bb[["xmin"]])
  height_cm <- min(width_cm * asp + 1.5, 24)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(out_dir, paste0("map_", gsub("[^A-Za-z0-9_-]", "_", site), ".png"))
  ggplot2::ggsave(file, with_paper_text(p), width = width_cm, height = height_cm, units = "cm", dpi = dpi, bg = "white")
  file
}

# Grid of all site maps for the paper ------------------------------------------

# extent around the fields of one site with a fixed height/width ratio, so all panels match
site_extent <- function(site_fields, buffer_m = 150, asp = 0.62) {
  bb <- expand_bbox(sf::st_bbox(site_fields), buffer_m)
  w <- bb[["xmax"]] - bb[["xmin"]]
  h <- bb[["ymax"]] - bb[["ymin"]]
  if (h / w < asp) {
    d <- (w * asp - h) / 2
    bb[c("ymin", "ymax")] <- bb[c("ymin", "ymax")] + c(-d, d)
  } else {
    d <- (h / asp - w) / 2
    bb[c("xmin", "xmax")] <- bb[c("xmin", "xmax")] + c(-d, d)
  }
  bb
}

# one panel of the grid: imagery, field outlines, scale bar; north arrow only if asked
field_map_panel <- function(fields, site, bb, north = FALSE, zoom = 17,
                            provider = "Esri.WorldImagery",
                            cachedir = file.path(tempdir(), "maptiles")) {
  site_fields <- fields[fields$field == site, ]
  dir.create(cachedir, recursive = TRUE, showWarnings = FALSE)
  img <- maptiles::get_tiles(sf::st_as_sfc(expand_bbox(bb, 100)), provider = provider, zoom = zoom,
                             crop = TRUE, project = TRUE, cachedir = cachedir)
  p <- ggplot() +
    tidyterra::geom_spatraster_rgb(data = img) +
    geom_sf(data = site_fields, fill = NA, colour = "white", linewidth = 1.8) +
    geom_sf(data = site_fields, aes(colour = control_field), fill = NA, linewidth = 0.9,
            key_glyph = "path", show.legend = TRUE) +
    scale_colour_manual(values = map_colours, labels = field_labels,
                        limits = names(map_colours), drop = FALSE, name = NULL) +
    ggspatial::annotation_scale(location = "bl", width_hint = 0.3, style = "bar",
                                height = grid::unit(0.25, "cm"), text_cex = 1.1, text_face = "bold",
                                text_col = "white", line_col = "white",
                                pad_x = grid::unit(0.3, "cm"), pad_y = grid::unit(0.3, "cm")) +
    coord_sf(crs = 3035, xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")],
             expand = FALSE, datum = NA) +
    labs(title = site) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", size = 12, margin = margin(b = 3)))
  if (north) {
    p <- p + ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      height = grid::unit(1.1, "cm"), width = grid::unit(1.1, "cm"),
      pad_x = grid::unit(0.25, "cm"), pad_y = grid::unit(0.25, "cm"),
      style = ggspatial::north_arrow_fancy_orienteering(text_col = "white", line_col = "white",
                                                        fill = c("white", "white")))
  }
  p
}

# all sites in one figure: 2 columns x 4 rows, one legend, one north arrow
plot_field_map_grid <- function(fields, file, ncol = 2, asp = 0.62,
                                width_cm = 17, height_cm = 23, dpi = 600,
                                provider = "Esri.WorldImagery") {
  sites <- sort(unique(fields$field))
  both <- vapply(sites, function(s) all(names(map_colours) %in% fields$control_field[fields$field == s]), logical(1))
  leg <- which(both)[1]   # the legend is taken from a site that has both field types
  panels <- lapply(seq_along(sites), function(i) {
    site_fields <- fields[fields$field == sites[i], ]
    p <- field_map_panel(fields, sites[i], site_extent(site_fields, asp = asp),
                         north = i == 1, provider = provider)
    if (i == leg) {
      p + guides(colour = guide_legend(override.aes = list(linewidth = 2.5)))
    } else {
      p + guides(colour = "none")
    }
  })
  p <- patchwork::wrap_plots(panels, ncol = ncol) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(caption = maptiles::get_credit(provider)) &
    theme(legend.position = "bottom",
          legend.text = element_text(size = 14),
          legend.key.width = grid::unit(1.6, "cm"),
          legend.key.height = grid::unit(0.6, "cm"),
          plot.caption = element_text(size = 7, colour = "grey30"),
          plot.margin = margin(t = 8, r = 10, b = 20, l = 10))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file, with_paper_text(p), width = width_cm, height = height_cm, units = "cm", dpi = dpi, bg = "white")
  file
}


# one model (default m02d_c.s.b.d.bc.bt.int_swf.int_shdi) for agroforestry and control, absolute and relative yield:
# top row parametric effects (% change, 95% CI), bottom row smooth terms (edf, significance)
# left: parametric effects of one model (agroforestry vs control);
# right: functional SWF effect of the SWF model for agroforestry (top) and control (bottom)
plot_model_grid <- function(models, models_ctrl, data, data_ctrl, file,
                            model = "m01d", swf_model = "m01d", cap = 200) {
  pick <- function(ms, system) {
    model_terms(ms[model_index(ms, model)]) |> dplyr::mutate(system = system)
  }
  par <- dplyr::bind_rows(pick(models, "agroforestry"), pick(models_ctrl, "control")) |>
    dplyr::filter(type == "parametric", term != "(Intercept)") |>
    dplyr::mutate(
      term = nice_term(term),
      system = factor(system, levels = c("agroforestry", "control")),
      significant = factor(ifelse(p_value < 0.05, "p < 0.05", "n.s."), levels = c("p < 0.05", "n.s.")),
      effect = pmin(100 * (exp(estimate) - 1), cap),
      lwr = 100 * (exp(estimate - 1.96 * se) - 1),
      upr = pmin(100 * (exp(estimate + 1.96 * se) - 1), cap)
    )
  lv <- rev(unique(par$term))
  par$y <- match(par$term, lv) + ifelse(par$system == "agroforestry", 0.15, -0.15)
  
  p_par <- ggplot(par, aes(effect, y, colour = system)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = lwr, xmax = upr), width = 0.15, orientation = "y") +
    geom_point(aes(shape = significant), size = 2.3, fill = "white", stroke = 0.9) +
    scale_y_continuous(breaks = seq_along(lv), labels = lv) +
    scale_colour_manual(values = col_system, labels = c(agroforestry = "Agroforestry", control = "Control"),
                        name = NULL, drop = FALSE) +
    scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 21), name = NULL, drop = FALSE) +
    labs(title = "Parametric effects", x = "Effect on yield (%) with 95% CI", y = NULL) +
    theme_bw() +
    theme(panel.grid.minor = element_blank())
  
  sw <- dplyr::bind_rows(
    dplyr::mutate(swf_function_data(models, data, swf_model), system = "agroforestry"),
    dplyr::mutate(swf_function_data(models_ctrl, data_ctrl, swf_model), system = "control")
  ) |>
    dplyr::mutate(panel = factor(system, levels = c("agroforestry", "control"),
                                 labels = c("Agroforestry", "Control")))
  
  p_swf <- ggplot(sw, aes(r, eff, colour = system, fill = system)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.25, colour = NA) +
    geom_line(linewidth = 0.9) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = col_system, guide = "none") +
    scale_fill_manual(values = col_system, guide = "none") +
    labs(title = "Functional SWF effect", x = "Distance from the field boundary (m)", y = swf_ylab) +
    theme_bw() +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 12, face = "plain", hjust = 0))
  
  p <- patchwork::wrap_plots(p_par, p_swf, ncol = 2, widths = c(1.3, 1)) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = list(c("a)", "b)"))) &
    theme(legend.position = "bottom",
          legend.text = element_text(size = 14),
          axis.text = element_text(size = 14),
          axis.title = element_text(size = 18),
          plot.title = element_text(size = 18, face = "bold"),
          plot.tag = element_text(size = 18, face = "bold"))
  print(p)
  save_plot(p, file, 14, 8)
}
# SWF maps of all sites and years: 6 columns x 4 rows ----------------------------

# binary SWF map of one year, cut to a site extent (EPSG:3035), as a factor raster
swf_site_raster <- function(r_all, yr, bb) {
  area <- sf::st_transform(sf::st_as_sfc(expand_bbox(bb, 50)), terra::crs(r_all))
  r <- swf_binary(terra::crop(r_all, terra::vect(area)), yr)
  r[r > 1] <- NA
  if (!terra::same.crs(r, "EPSG:3035")) r <- terra::project(r, "EPSG:3035", method = "near")
  r <- terra::as.int(r)
  levels(r) <- data.frame(id = c(0, 1), swf = c("Open land", "Small woody features"))
  r
}

# one panel: SWF raster and field outlines; scale bar and north arrow only if asked
swf_map_panel <- function(fields, site, r, bb, title, scale = FALSE, north = FALSE) {
  site_fields <- fields[fields$field == site, ]
  p <- ggplot() +
    tidyterra::geom_spatraster(data = r) +
    scale_fill_manual(values = c("Open land" = "grey93", "Small woody features" = "#2E7D32"),
                      limits = c("Open land", "Small woody features"),
                      na.translate = FALSE, drop = FALSE, name = NULL) +
    geom_sf(data = site_fields, aes(colour = control_field), fill = NA, linewidth = 0.8,
            key_glyph = "path", show.legend = TRUE) +
    scale_colour_manual(values = map_colours, labels = field_labels,
                        limits = names(map_colours), drop = FALSE, name = NULL) +
    coord_sf(crs = 3035, xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")],
             expand = FALSE, datum = NA) +
    labs(title = title) +
    theme_void() +
    theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5, margin = margin(b = 2)),
          panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3))
  if (scale) {
    p <- p + ggspatial::annotation_scale(location = "bl", width_hint = 0.35, style = "bar",
                                         height = grid::unit(0.15, "cm"), text_cex = 0.7, text_face = "bold",
                                         pad_x = grid::unit(0.15, "cm"), pad_y = grid::unit(0.15, "cm"))
  }
  if (north) {
    p <- p + ggspatial::annotation_north_arrow(location = "tr", which_north = "true",
                                               height = grid::unit(0.7, "cm"), width = grid::unit(0.7, "cm"),
                                               pad_x = grid::unit(0.1, "cm"), pad_y = grid::unit(0.1, "cm"),
                                               style = ggspatial::north_arrow_fancy_orienteering())
  }
  p
}

plot_swf_map_grid <- function(fields, swf_raw_files, file, years = c("2015", "2018", "2021"),
                              ncol = 6, asp = 0.75, width_cm = 32, height_cm = 22, dpi = 600) {
  sites <- sort(unique(fields$field))
  rasters <- stats::setNames(lapply(years, function(yr) swf_raw_raster(swf_raw_files, yr)), years)
  both <- vapply(sites, function(s) all(names(map_colours) %in% fields$control_field[fields$field == s]), logical(1))
  leg <- which(both)[1]   # legend from a site with both field types
  panels <- list()
  for (s in seq_along(sites)) {
    bb <- site_extent(fields[fields$field == sites[s], ], asp = asp)
    for (yr in years) {
      p <- swf_map_panel(fields, sites[s], swf_site_raster(rasters[[yr]], yr, bb), bb,
                         title = paste(sites[s], yr), scale = yr == years[1],
                         north = length(panels) == 0)
      p <- if (s == leg && yr == years[1]) {
        p + guides(fill = guide_legend(order = 1),
                   colour = guide_legend(order = 2, override.aes = list(linewidth = 2)))
      } else {
        p + guides(fill = "none", colour = "none")
      }
      panels[[length(panels) + 1]] <- p
    }
  }
  p <- patchwork::wrap_plots(panels, ncol = ncol) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(caption = "Small woody features: Copernicus Land Monitoring Service (2015, 2018, 2021)") &
    theme(legend.position = "bottom",
          legend.text = element_text(size = 11),
          legend.key.width = grid::unit(1.2, "cm"),
          plot.margin = margin(3, 4, 3, 4),
          plot.caption = element_text(size = 7, colour = "grey30"))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file, with_paper_text(p, title = 14), width = width_cm, height = height_cm, units = "cm", dpi = dpi, bg = "white")
  file
}



# model building blocks read from the formula ---------------------------------
term_component <- function(t) {
  dplyr::case_when(
    t == "crop_unified" ~ "Crop",
    t %in% c("treeage", "ACSage", "PC1_c", "PC1_s", "sd_slope") ~ "Environmental",
    grepl("^s\\(R,by=SWF", t) ~ "SWF by distance from field boundary",
    grepl("^ti\\(swf_beyond,prop_swf_within", t) ~ "SWF beyond \u00d7 in-field",
    grepl("^ti\\(l_shdi,prop_swf_within", t) ~ "Shannon \u00d7 in-field",
    grepl("^ti\\(distance_to_tree_strip,treeage", t) ~ "Distance \u00d7 tree age",
    grepl("distance_to_tree_strip.*by=crop_unified", t) ~ "Distance by crop",
    grepl("distance_to_tree_strip", t) ~ "Distance",
    grepl("swf_beyond", t) ~ "SWF beyond",
    grepl("l_shdi", t) ~ "Shannon diversity",
    t %in% c("l_contag", "l_ed") ~ "Contagion, edge density",
    grepl("prop_swf_within", t) ~ "In-field complexity",
    .default = NA_character_   # random effect s(key34) and anything else
  )
}
# building block of a term label in summary(gam) (pTerms.table and s.table)
label_component <- function(lab) {
  dplyr::case_when(
    lab == "crop_unified" ~ "Crop",
    lab %in% c("treeage", "ACSage", "PC1_c", "PC1_s", "sd_slope") ~ "Environmental",
    lab == "s(R):SWF" ~ "SWF by distance from field boundary",
    grepl("^ti\\(swf_beyond,prop_swf_within", lab) ~ "SWF beyond \u00d7 in-field",
    grepl("^ti\\(l_shdi,prop_swf_within", lab) ~ "Shannon \u00d7 in-field",
    grepl("^ti\\(distance_to_tree_strip,treeage", lab) ~ "Distance \u00d7 tree age",
    grepl("^s\\(distance_to_tree_strip\\):crop_unified", lab) ~ "Distance by crop",
    grepl("distance_to_tree_strip", lab) ~ "Distance",
    grepl("swf_beyond", lab) ~ "SWF beyond",
    grepl("l_shdi", lab) ~ "Shannon diversity",
    lab %in% c("l_contag", "l_ed") ~ "Contagion, edge density",
    grepl("prop_swf_within", lab) ~ "In-field complexity",
    .default = NA_character_
  )
}

# smallest p-value of the terms of each building block (Wald tests of the REML fit)
component_pvalues <- function(models) {
  dplyr::bind_rows(lapply(models, function(m) {
    s <- summary(m$fit)
    pt <- s$pTerms.table
    d <- dplyr::bind_rows(
      if (!is.null(pt) && nrow(pt)) data.frame(term = rownames(pt), p = pt[, ncol(pt)]),
      data.frame(term = rownames(s$s.table), p = s$s.table[, ncol(s$s.table)])
    )
    d$component <- label_component(d$term)
    d |>
      dplyr::filter(!is.na(component)) |>
      dplyr::summarise(p = min(p), .by = component) |>
      dplyr::mutate(model = m$name)
  }))
}

term_form <- function(t) ifelse(grepl("^s\\(R,", t), "f", ifelse(grepl("^(s|ti|te)\\(", t), "s", "l"))

component_order <- c("Crop", "Environmental", "SWF beyond", "SWF by distance from field boundary", "Shannon diversity", "Contagion, edge density",
                     "Distance", "Distance by crop", "Distance \u00d7 tree age", "In-field complexity",
                     "SWF beyond \u00d7 in-field", "Shannon \u00d7 in-field")

# matrix of models x building blocks, coloured by AIC, with AIC and deviance explained;
# * = at least one term of the component significant (p < 0.05)
plot_model_matrix <- function(models, file, title = NULL) {
  nm <- vapply(models, `[[`, "", "name")
  ylab <- stringr::str_wrap(vapply(models, `[[`, "", "hypothesis"), width = 60)
  key <- data.frame(model = nm, row = factor(ylab, levels = rev(ylab)))
  cmp <- model_comparison(models)
  
  comp <- dplyr::bind_rows(lapply(models, function(m) {
    t <- strsplit(sub("^[^~]*~", "", gsub("\\s+", "", m$formula)), "+", fixed = TRUE)[[1]]
    data.frame(model = m$name, component = term_component(t), form = term_form(t))
  })) |>
    dplyr::filter(!is.na(component)) |>
    dplyr::summarise(form = paste(sort(unique(form)), collapse = "/"), .by = c(model, component)) |>
    dplyr::left_join(dplyr::select(cmp, model, AIC_ML), by = "model") |>
    dplyr::left_join(component_pvalues(models), by = c("model", "component")) |>
    dplyr::mutate(sig = !is.na(p) & p < 0.05,
                  label = paste0(form, dplyr::case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", .default = "")),
                  light = (AIC_ML - min(AIC_ML)) / max(diff(range(AIC_ML)), 1e-9) < 0.5,
                  text_col = ifelse(light, "grey10", "white")) |>
    dplyr::left_join(key, by = "model")
  
  comps <- component_order[component_order %in% comp$component]
  stat_cols <- c("AIC (ML)", "Dev. expl.")
  xlv <- c(comps, "   ", stat_cols)
  grid <- merge(key, data.frame(component = comps))
  stats <- cmp |>
    dplyr::transmute(model, "AIC (ML)" = sprintf("%.0f", AIC_ML),
                     "Dev. expl." = sprintf("%.1f %%", 100 * deviance_explained_REML)) |>
    tidyr::pivot_longer(-model, names_to = "component", values_to = "label") |>
    dplyr::left_join(key, by = "model")
  best <- dplyr::filter(stats, model == cmp$model[which.min(cmp$AIC_ML)])
  
  p <- ggplot(mapping = aes(factor(component, levels = xlv), row)) +
    geom_tile(data = grid, fill = "grey95", colour = "white", linewidth = 0.8) +
    geom_tile(data = comp, aes(fill = AIC_ML), colour = "white", linewidth = 0.8) +
    geom_text(data = comp, aes(label = label, colour = text_col), size = 14 / ggplot2::.pt, fontface = "bold") +
    geom_text(data = stats, aes(label = label), size = 14 / ggplot2::.pt) +
    geom_text(data = best, aes(label = label), size = 14 / ggplot2::.pt, fontface = "bold") +
    scale_x_discrete(drop = FALSE, position = "top") +
    scale_fill_viridis_c(option = "mako", end = 0.8, direction = -1, name = "AIC (ML)") +
    scale_colour_identity() +
    labs(x = NULL, y = NULL,
         caption = "Filled cell = component in the model, coloured by AIC (ML), lighter = lower AIC (better); s = smooth, l = linear, f = functional.\n* = at least one term of the component significant (p < 0.05, REML fit). Deviance explained from the REML fit,\nincluding the random intercept field \u00d7 year \u00d7 crop. Best model in bold.") +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(),
          axis.text.x.top = element_text(angle = 40, hjust = 0, vjust = 0),
          plot.caption = element_text(size = 8, colour = "grey30", hjust = 0),
          legend.position = "right")
  save_plot(p, file, 15, 0.5 * length(models) + 3.5)
}


# distance x tree age interaction ti(distance_to_tree_strip, treeage) on its own, as % yield change
plot_dist_age_interaction <- function(models, data, file, model = "m01c", too_far = 0.1,
                                      ages = stats::quantile(unique(data$treeage), c(0.1, 0.5, 0.9), names = FALSE)) {
  m <- models[[model_index(models, model)]]$fit
  sm <- m$smooth[[which(vapply(m$smooth, `[[`, "", "label") == "ti(distance_to_tree_strip,treeage)")]]
  cols <- sm$first.para:sm$last.para
  term_eff <- function(dist, age) {
    nd <- typical_rows(data, length(dist))
    nd$distance_to_tree_strip <- dist
    nd$treeage <- age
    X <- stats::predict(m, nd, type = "lpmatrix")[, cols, drop = FALSE]
    f <- drop(X %*% stats::coef(m)[cols])
    se <- sqrt(rowSums((X %*% m$Vp[cols, cols]) * X))
    data.frame(distance = dist, treeage = age, eff = 100 * (exp(f) - 1),
               lwr = 100 * (exp(f - 1.96 * se) - 1), upr = 100 * (exp(f + 1.96 * se) - 1))
  }
  dr <- range(data$distance_to_tree_strip)
  g <- expand.grid(dist = seq(dr[1], dr[2], length.out = 100),
                   age = seq(min(data$treeage), max(data$treeage), length.out = 100))
  surf <- term_eff(g$dist, g$age)
  obs <- dplyr::distinct(data, distance_to_tree_strip, treeage)
  surf$eff[mgcv::exclude.too.far(surf$distance, surf$treeage, obs$distance_to_tree_strip, obs$treeage,
                                 dist = too_far)] <- NA
  
  p_surf <- ggplot(surf, aes(distance, treeage)) +
    geom_raster(aes(fill = eff), interpolate = TRUE) +
    geom_contour(aes(z = eff), colour = "grey30", linewidth = 0.3, bins = 8, na.rm = TRUE) +
    geom_point(data = obs, aes(distance_to_tree_strip, treeage), inherit.aes = FALSE,
               size = 1.2, colour = "grey20") +
    scale_fill_gradient2(low = "#E64B35", mid = "white", high = "#3C5488", midpoint = 0,
                         na.value = NA, name = "Yield change (%)") +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Distance to tree strip (m)", y = "Tree age (years)") +
    theme_bw() + theme(panel.grid = element_blank())
  
  ln <- dplyr::bind_rows(lapply(ages, function(a)
    term_eff(seq(dr[1], dr[2], length.out = 100), rep(a, 100)))) |>
    dplyr::mutate(age = factor(paste(round(treeage), "years"), levels = paste(round(ages), "years")))
  age_cols <- stats::setNames(col_acs_shades, levels(ln$age))
  p_line <- ggplot(ln, aes(distance, eff, colour = age, fill = age)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = age_cols, name = "Tree age") +
    scale_fill_manual(values = age_cols, name = "Tree age") +
    labs(x = "Distance to tree strip (m)", y = "Yield change (%)") +
    theme_bw()
  
  p <- patchwork::wrap_plots(p_surf, p_line, ncol = 2) +
    patchwork::plot_annotation(
      tag_levels = list(c("a)", "b)")),
      caption = paste0("Partial effect of ti(distance, tree age) in ", model,
                       "; main effects of distance (by crop) not included. Points: observed combinations."))
  save_plot(p, file, 7, 6)
}

# distance x tree age interaction ti(distance_to_tree_strip, treeage) on its own, as % yield change
# ti(distance, tree age) of one model: surface on a grid (masked far from data) and curves at given tree ages
dist_age_effects <- function(models, data, model = "m01c", ages, too_far = 0.1) {
  m <- models[[model_index(models, model)]]$fit
  sm <- m$smooth[[which(vapply(m$smooth, `[[`, "", "label") == "ti(distance_to_tree_strip,treeage)")]]
  cols <- sm$first.para:sm$last.para
  term_eff <- function(dist, age) {
    nd <- typical_rows(data, length(dist))
    nd$distance_to_tree_strip <- dist
    nd$treeage <- age
    X <- stats::predict(m, nd, type = "lpmatrix")[, cols, drop = FALSE]
    f <- drop(X %*% stats::coef(m)[cols])
    se <- sqrt(rowSums((X %*% m$Vp[cols, cols]) * X))
    data.frame(distance = dist, treeage = age, eff = 100 * (exp(f) - 1),
               lwr = 100 * (exp(f - 1.96 * se) - 1), upr = 100 * (exp(f + 1.96 * se) - 1))
  }
  dr <- range(data$distance_to_tree_strip)
  g <- expand.grid(dist = seq(dr[1], dr[2], length.out = 100),
                   age = seq(min(data$treeage), max(data$treeage), length.out = 100))
  surf <- term_eff(g$dist, g$age)
  obs <- dplyr::distinct(data, distance_to_tree_strip, treeage)
  surf$eff[mgcv::exclude.too.far(surf$distance, surf$treeage, obs$distance_to_tree_strip, obs$treeage,
                                 dist = too_far)] <- NA
  lines <- dplyr::bind_rows(lapply(ages, function(a) term_eff(seq(dr[1], dr[2], length.out = 100), rep(a, 100))))
  list(surf = surf, lines = lines, obs = obs)
}

# a) surfaces for absolute and relative yield side by side, b) curves at three tree ages (dashed = relative)
plot_dist_age_grid <- function(models, models_rel, data, file, model = "m01c", too_far = 0.1,
                               ages = stats::quantile(unique(data$treeage), c(0.1, 0.5, 0.9), names = FALSE)) {
  resp <- c("Absolute yield (t/ha)", "Relative yield")
  ab <- dist_age_effects(models, data, model, ages, too_far)
  re <- dist_age_effects(models_rel, data, model, ages, too_far)
  surf <- dplyr::bind_rows(dplyr::mutate(ab$surf, response = resp[1]),
                           dplyr::mutate(re$surf, response = resp[2])) |>
    dplyr::mutate(response = factor(response, levels = resp))
  lim <- max(abs(surf$eff), na.rm = TRUE)
  
  p_surf <- ggplot(surf, aes(distance, treeage)) +
    geom_raster(aes(fill = eff), interpolate = TRUE) +
    geom_contour(aes(z = eff), colour = "grey30", linewidth = 0.3, bins = 8, na.rm = TRUE) +
    geom_point(data = ab$obs, aes(distance_to_tree_strip, treeage), inherit.aes = FALSE,
               size = 1.2, colour = "grey20") +
    facet_wrap(~ response, nrow = 1) +
    scale_fill_gradient2(low = "#E64B35", mid = "white", high = "#3C5488", midpoint = 0,
                         limits = c(-lim, lim), na.value = NA, name = "Yield change (%)") +
    guides(fill = guide_colourbar(barwidth = grid::unit(7, "cm"), title.vjust = 0.8)) +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Distance to tree strip (m)", y = "Tree age (years)") +
    theme_bw() +
    theme(panel.grid = element_blank(), aspect.ratio = 1,
          strip.background = element_rect(fill = "white", colour = "grey30"))
  
  age_text <- function(a) paste(round(a), ifelse(round(a) == 1, "year", "years"))
  age_lab <- age_text(ages)
  ln <- dplyr::bind_rows(dplyr::mutate(ab$lines, response = resp[1]),
                         dplyr::mutate(re$lines, response = resp[2])) |>
    dplyr::mutate(age = factor(age_text(treeage), levels = age_lab),
                  response = factor(response, levels = resp))
  age_cols <- stats::setNames(col_acs_shades, age_lab)
  
  p_line <- ggplot(ln, aes(distance, eff, colour = age, linetype = response,
                           group = interaction(age, response))) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40") +
    geom_ribbon(aes(ymin = lwr, ymax = upr, fill = age), alpha = 0.10, colour = NA) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = age_cols, name = "Tree age") +
    scale_fill_manual(values = age_cols, name = "Tree age") +
    scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
    labs(x = "Distance to tree strip (m)", y = "Yield change (%)") +
    theme_bw() +
    theme(aspect.ratio = 1)
  
  p <- patchwork::wrap_plots(p_surf, p_line, ncol = 2, widths = c(2, 1)) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = list(c("a)", "b)"))) &
    theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left")
  save_plot(p, file, 11, 7.5)
}