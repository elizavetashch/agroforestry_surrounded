# Data exploration protocol after Zuur, Ieno & Elphick (2010),
# Methods Ecol Evol 1: 3-14. One function per step; each saves its figures and
# tables to `dir` and returns the file paths.

numeric_cols <- function(df, cols) cols[vapply(df[cols], is.numeric, logical(1))]

# Step 1: outliers in Y and X (Cleveland dotplots)
zuur_step1_outliers <- function(df, y, covariates, dir) {
  vars <- numeric_cols(df, c(y, covariates))
  long <- df |>
    dplyr::mutate(.row = dplyr::row_number()) |>
    dplyr::select(.row, dplyr::all_of(vars)) |>
    tidyr::pivot_longer(-.row, names_to = "variable", values_to = "value")

  p <- ggplot(long, aes(value, .row)) +
    geom_point(colour = "#3C5488", size = 0.8) +
    facet_wrap(~ variable, scales = "free_x") +
    labs(x = "Value", y = "Order of the data") +
    theme_bw()

  tab <- long |>
    dplyr::summarise(
      n = sum(!is.na(value)),
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      min = min(value, na.rm = TRUE),
      max = max(value, na.rm = TRUE),
      n_beyond_3sd = sum(abs(value - mean) > 3 * sd, na.rm = TRUE),
      .by = variable
    )

  c(save_plot(p, file.path(dir, "step1_dotplots.png"), 10, 8),
    save_table(tab, file.path(dir, "step1_outlier_summary.csv")))
}

# Step 2: homogeneity of variance (conditional boxplots, Levene test centred on the median)
levene <- function(y, g) {
  g <- factor(g)
  dev <- abs(y - stats::ave(y, g, FUN = function(x) stats::median(x, na.rm = TRUE)))
  a <- stats::anova(stats::lm(dev ~ g))
  c(df1 = a$Df[1], df2 = a$Df[2], F = a$`F value`[1], p_value = a$`Pr(>F)`[1])
}

zuur_step2_variance <- function(df, y, groups, dir) {
  plots <- vapply(groups, function(g) {
    p <- ggplot(df, aes(factor(.data[[g]]), .data[[y]])) +
      geom_boxplot(fill = "grey85", outlier.colour = "red") +
      labs(x = g, y = y) +
      theme_bw()
    save_plot(p, file.path(dir, paste0("step2_boxplot_", g, ".png")))
  }, character(1))

  tab <- dplyr::bind_rows(lapply(groups, function(g) {
    data.frame(group = g, t(levene(df[[y]], df[[g]])))
  }))

  c(plots, save_table(tab, file.path(dir, "step2_levene.csv")))
}

# Step 3: normality of Y, overall and within groups
shapiro <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3 || length(x) > 5000 || length(unique(x)) < 2) return(c(W = NA, p_value = NA))
  t <- stats::shapiro.test(x)
  c(W = unname(t$statistic), p_value = t$p.value)
}

zuur_step3_normality <- function(df, y, groups, dir) {
  p_hist <- ggplot(df, aes(.data[[y]])) +
    geom_histogram(bins = 30, fill = "#3C5488", colour = "white") +
    theme_bw()
  p_qq <- ggplot(df, aes(sample = .data[[y]])) +
    stat_qq(colour = "#3C5488") +
    stat_qq_line(colour = "#E64B35") +
    labs(x = "Theoretical quantiles", y = y) +
    theme_bw()

  plots <- vapply(groups, function(g) {
    p <- ggplot(df, aes(.data[[y]])) +
      geom_histogram(bins = 20, fill = "#3C5488", colour = "white") +
      facet_wrap(vars(.data[[g]]), scales = "free_y") +
      theme_bw()
    save_plot(p, file.path(dir, paste0("step3_histogram_by_", g, ".png")), 10, 7)
  }, character(1))

  tab <- dplyr::bind_rows(
    data.frame(group = "all", level = "all", n = sum(!is.na(df[[y]])), t(shapiro(df[[y]]))),
    lapply(groups, function(g) {
      dplyr::bind_rows(lapply(split(df[[y]], df[[g]]), function(x) {
        data.frame(n = sum(!is.na(x)), t(shapiro(x)))
      }), .id = "level") |>
        dplyr::mutate(group = g, .before = 1)
    })
  )

  c(save_plot(p_hist, file.path(dir, "step3_histogram.png")),
    save_plot(p_qq, file.path(dir, "step3_qqplot.png")),
    plots,
    save_table(tab, file.path(dir, "step3_shapiro.csv")))
}

# Step 4: zeros in Y
zuur_step4_zeros <- function(df, y, groups, dir) {
  tab <- dplyr::bind_rows(
    data.frame(group = "all", level = "all", n = nrow(df), n_zero = sum(df[[y]] == 0, na.rm = TRUE)),
    lapply(groups, function(g) {
      df |>
        dplyr::summarise(n = dplyr::n(), n_zero = sum(.data[[y]] == 0, na.rm = TRUE), .by = dplyr::all_of(g)) |>
        dplyr::transmute(group = g, level = as.character(.data[[g]]), n, n_zero)
    })
  ) |>
    dplyr::mutate(pct_zero = round(100 * n_zero / n, 1))

  save_table(tab, file.path(dir, "step4_zeros.csv"))
}

# Step 5: collinearity among covariates
vif <- function(df, vars) {
  d <- stats::na.omit(df[vars])
  vapply(vars, function(v) {
    r2 <- summary(stats::lm(stats::reformulate(setdiff(vars, v), v), data = d))$r.squared
    1 / (1 - r2)
  }, numeric(1))
}

zuur_step5_collinearity <- function(df, covariates, dir) {
  vars <- numeric_cols(df, covariates)
  cor_tab <- round(stats::cor(df[vars], use = "pairwise.complete.obs"), 2)
  cor_tab <- data.frame(variable = rownames(cor_tab), cor_tab, row.names = NULL)
  vif_tab <- data.frame(variable = vars, vif = round(vif(df, vars), 2), row.names = NULL)

  f_pairs <- file.path(dir, "step5_pairs.png")
  tmp <- png_open(width = 3000, height = 3000, res = 200)
  graphics::pairs(df[vars], panel = graphics::panel.smooth, pch = 16, cex = 0.4, col = "grey40")
  png_close(tmp, f_pairs)

  c(f_pairs,
    save_table(cor_tab, file.path(dir, "step5_correlation.csv")),
    save_table(vif_tab, file.path(dir, "step5_vif.csv")))
}

# Step 6: relationships Y ~ X, conditioned on a grouping factor
zuur_step6_relationships <- function(df, y, covariates, condition, dir) {
  vapply(numeric_cols(df, covariates), function(x) {
    p <- ggplot(df, aes(.data[[x]], .data[[y]])) +
      geom_point(alpha = 0.4, size = 1) +
      geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#3C5488") +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#E64B35", linetype = "dashed") +
      facet_wrap(vars(.data[[condition]])) +
      labs(x = x, y = y) +
      theme_bw()
    save_plot(p, file.path(dir, paste0("step6_", y, "_vs_", x, ".png")))
  }, character(1))
}

# Step 7: interactions (non-parallel lines suggest an interaction)
zuur_step7_interactions <- function(df, y, covariates, groups, dir) {
  combos <- expand.grid(x = numeric_cols(df, covariates), g = groups, stringsAsFactors = FALSE)
  mapply(function(x, g) {
    p <- ggplot(df, aes(.data[[x]], .data[[y]], colour = factor(.data[[g]]), fill = factor(.data[[g]]))) +
      geom_smooth(method = "lm", formula = y ~ x, alpha = 0.15) +
      ggsci::scale_colour_npg() + ggsci::scale_fill_npg() +
      labs(x = x, y = y, colour = g, fill = g) +
      theme_bw()
    save_plot(p, file.path(dir, paste0("step7_", x, "_x_", g, ".png")))
  }, combos$x, combos$g, USE.NAMES = FALSE)
}

# Step 8: independence (residuals of a naive model by group, ACF, variance components)
zuur_step8_independence <- function(df, naive_formula, random, order_by, dir) {
  m <- stats::lm(stats::as.formula(naive_formula), data = df, na.action = stats::na.exclude)
  d <- dplyr::mutate(df, .resid = stats::resid(m))

  plots <- vapply(random, function(g) {
    p <- ggplot(d, aes(factor(.data[[g]]), .resid)) +
      geom_boxplot(fill = "grey85") +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "#E64B35") +
      labs(x = g, y = "Residual (naive model)") +
      theme_bw()
    save_plot(p, file.path(dir, paste0("step8_residuals_by_", g, ".png")))
  }, character(1))

  res <- stats::na.omit(dplyr::arrange(d, dplyr::across(dplyr::all_of(order_by)))$.resid)
  a <- stats::acf(res, plot = FALSE)
  ci <- stats::qnorm(0.975) / sqrt(length(res))
  p_acf <- ggplot(data.frame(lag = drop(a$lag), acf = drop(a$acf)), aes(lag, acf)) +
    geom_hline(yintercept = 0) +
    geom_hline(yintercept = c(-ci, ci), linetype = "dashed", colour = "#3C5488") +
    geom_segment(aes(xend = lag, yend = 0)) +
    labs(x = "Lag", y = "ACF of naive residuals") +
    theme_bw()

  re_terms <- paste0("s(", random, ", bs = \"re\")", collapse = " + ")
  dd <- dplyr::mutate(df, dplyr::across(dplyr::all_of(random), as.factor))
  g <- mgcv::gam(stats::as.formula(paste(naive_formula, "+", re_terms)), data = dd, method = "REML")
  utils::capture.output(vc <- mgcv::gam.vcomp(g, rescale = FALSE))
  
  sd <- if (is.matrix(vc)) vc[, "std.dev"] else if (is.list(vc)) vc$all else vc
  labs <- c(vapply(g$smooth, function(s) s$label, ""), "scale")
  comp <- if (!is.null(names(sd))) names(sd) else if (length(labs) == length(sd)) labs else paste0("component_", seq_along(sd))
  vc_tab <- data.frame(component = comp, variance = unname(sd)^2, row.names = NULL) |>
    dplyr::mutate(pct_variance = round(100 * variance / sum(variance), 1))
  
  c(plots,
    save_plot(p_acf, file.path(dir, "step8_acf.png")),
    save_table(vc_tab, file.path(dir, "step8_variance_components.csv")))
}



# Further Investigations behind Zuur --------------------------------------


# (1) What crops are winter crops what crops are summer crops  ------------

season_croptype <- function(df, dir){
  seasontab <- table(df$crop_unified, df$crop_season)
  save_table(seasontab, file.path(dir, "add_season_croptype.csv"))
}


# (2) Distribution choice -------------------------------------------------

# Step 9: which distribution fits the response?

family_qq <- function(df, y, dir) {
  x <- df[[y]]
  x <- x[!is.na(x) & x > 0]
  p <- stats::ppoints(length(x))
  m <- mean(x)
  g <- MASS::fitdistr(x / m, "gamma")$estimate
  ln <- MASS::fitdistr(x, "lognormal")$estimate
  w <- suppressWarnings(MASS::fitdistr(x / m, "weibull")$estimate)
  dists <- list(
    Normal    = list(q = stats::qnorm(p, m, stats::sd(x)), ll = sum(stats::dnorm(x, m, stats::sd(x), log = TRUE))),
    Lognormal = list(q = stats::qlnorm(p, ln[1], ln[2]), ll = sum(stats::dlnorm(x, ln[1], ln[2], log = TRUE))),
    Gamma     = list(q = stats::qgamma(p, g[1], g[2] / m), ll = sum(stats::dgamma(x, g[1], g[2] / m, log = TRUE))),
    Weibull   = list(q = stats::qweibull(p, w[1], w[2] * m), ll = sum(stats::dweibull(x, w[1], w[2] * m, log = TRUE)))
  )
  qq <- dplyr::bind_rows(lapply(names(dists), function(d) {
    data.frame(distribution = d, theoretical = dists[[d]]$q, observed = sort(x))
  }))
  p_qq <- ggplot(qq, aes(theoretical, observed)) +
    geom_abline(colour = "#E64B35") +
    geom_point(size = 0.8, alpha = 0.5) +
    facet_wrap(~ distribution, scales = "free") +
    labs(x = "Theoretical quantiles", y = paste("Observed", y)) +
    theme_bw()
  tab <- data.frame(distribution = names(dists), logLik = vapply(dists, `[[`, 0, "ll")) |>
    dplyr::mutate(AIC = -2 * logLik + 2 * 2, delta_AIC = AIC - min(AIC)) |>
    dplyr::arrange(AIC)
  c(save_plot(p_qq, file.path(dir, "step9_qq_distributions.png"), 8, 7),
    save_table(tab, file.path(dir, "step9_distribution_fit.csv")))
}

family_compare <- function(data, formula, dir) {
  f <- stats::as.formula(formula)
  y <- data[[all.vars(f)[1]]]
  fits <- list(
    Gaussian  = mgcv::gam(f, data = data, family = gaussian(), method = "ML"),
    Gamma_log = mgcv::gam(f, data = data, family = Gamma(link = "log"), method = "ML"),
    Tweedie   = mgcv::gam(f, data = data, family = mgcv::tw(), method = "ML"),
    Lognormal = mgcv::gam(stats::update(f, log(.) ~ .), data = data, family = gaussian(), method = "ML")
  )
  tab <- dplyr::bind_rows(lapply(names(fits), function(n) {
    a <- stats::AIC(fits[[n]])
    if (n == "Lognormal") a <- a + 2 * sum(log(y))   # puts the log-scale model on the yield scale
    data.frame(family = n, AIC = a, deviance_explained = summary(fits[[n]])$dev.expl)
  })) |>
    dplyr::mutate(delta_AIC = AIC - min(AIC), .after = AIC) |>
    dplyr::arrange(AIC)
  
  f_png <- file.path(dir, "family_residuals.png")
  tmp <- png_open(width = 4000, height = 2000, res = 300)
  graphics::par(mfrow = c(2, 4))
  for (n in names(fits)) mgcv::qq.gam(fits[[n]], pch = 16, cex = 0.4, main = paste("QQ:", n))
  for (n in names(fits)) {
    plot(stats::fitted(fits[[n]]), stats::residuals(fits[[n]], type = "deviance"), pch = 16, cex = 0.4,
         col = "grey40", xlab = "Fitted values", ylab = "Deviance residuals", main = paste("Residuals:", n))
    graphics::abline(h = 0, col = "red", lty = 2)
  }
  png_close(tmp, f_png)
  
  c(save_table(tab, file.path(dir, "step9_family_comparison_aic.csv")), f_png)
}


mean_sd_compare <- function(df, dir){
    meansdtab <- 
      df |> 
      dplyr::summarise(n = dplyr::n(), 
                     mean = mean(yield_tha), 
                     sd = sd(yield_tha),
                     cv = sd / mean, .by = crop_unified) |>
    dplyr::arrange(mean)
  save_table(meansdtab, file.path(dir, "step9_mean_sd_compare.csv"))
}


# (3) German map visualisation  -------------------------------------------

# map of the study sites, point size = number of observations
plot_site_map <- function(moddata, dffinal, file) {
  coords <- dffinal |>
    dplyr::summarise(lat = mean(lat, na.rm = TRUE), lon = mean(lon, na.rm = TRUE), .by = field)
  d <- moddata |>
    dplyr::mutate(field = as.character(field)) |>
    dplyr::count(field) |>
    dplyr::left_join(coords, by = "field")
  germany <- ggplot2::map_data("world", region = "Germany")
  
  p <- ggplot() +
    geom_polygon(data = germany, aes(long, lat, group = group),
                 fill = "#d4d4d4", colour = "grey30", linewidth = 0.4) +
    geom_point(data = d, aes(lon, lat, size = n), colour = col_system[["agroforestry"]], alpha = 0.7) +
    geom_text(data = d, aes(lon + 0.35, lat, label = paste0(field)),
             hjust = 0, size = 14 / ggplot2::.pt) +
    scale_size(range = c(2, 9)) +
    coord_quickmap(xlim = c(5.8, 17.5)) +
    theme_void() +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "white", colour = NA))
  save_plot(p, file, 7, 7.5)
}


# (4) Add crop season without maize ---------------------------------------

# yield of summer vs winter crops, maize excluded
plot_season_yield <- function(moddata, dir, exclude = "maize") {
  d <- moddata |>
    dplyr::filter(!crop_unified %in% exclude, !is.na(crop_season)) |>
    dplyr::mutate(crop_unified = droplevels(crop_unified))
  n_lab <- dplyr::count(d, crop_season)
  p <- ggplot(d, aes(crop_season, yield_tha)) +
    geom_boxplot(fill = col_strip, outlier.shape = NA, width = 0.5) +
    geom_jitter(aes(colour = crop_unified), width = 0.15, height = 0, alpha = 0.4, size = 1.2) +
    ggsci::scale_colour_npg() +
    geom_text(data = n_lab, aes(crop_season, -Inf, label = paste0("n = ", n)), vjust = -0.5, size = 14 / ggplot2::.pt) +
    labs(x = "Crop season", y = expression(Yield~(t~ha^-1)), colour = "Crop",
         caption = paste("Excluded:", paste(exclude, collapse = ", "))) +
    theme_bw(base_size = 14)
  tab <- d |>
    dplyr::summarise(n = dplyr::n(), mean = mean(yield_tha), sd = stats::sd(yield_tha),
                     median = stats::median(yield_tha), .by = c(crop_season, crop_unified)) |>
    dplyr::arrange(crop_season, crop_unified)
  c(save_plot(p, file.path(dir, "season_yield_without_maize.png"), 7, 6),
    save_table(tab, file.path(dir, "season_yield_without_maize.csv")))
}

# share of small woody features within the field: agroforestry vs control
# (one value per field and SWF reference year; grey lines join the two fields of a site)
plot_swf_within_system <- function(swf, file) {
  d <- swf |>
    dplyr::mutate(system = factor(control_field, levels = c("agroforestry", "control"),
                                  labels = c("Agroforestry", "Control")))
  n_lab <- dplyr::count(d, system)
  p <- ggplot(d, aes(system, prop_swf_within)) +
    geom_line(aes(group = interaction(field, swf_year)), colour = "grey75", linewidth = 0.4) +
    geom_boxplot(aes(fill = system), width = 0.45, alpha = 0.35, outlier.shape = NA, colour = "grey30") +
    geom_point(aes(colour = system, shape = factor(swf_year)), size = 2.4,
               position = position_jitter(width = 0.06, height = 0, seed = 1)) +
    geom_text(data = n_lab, aes(system, -Inf, label = paste0("n = ", n)), vjust = -0.6, size = 14 / ggplot2::.pt) +
    scale_fill_manual(values = unname(col_system), guide = "none") +
    scale_colour_manual(values = unname(col_system), guide = "none") +
    labs(x = NULL, y = "Proportion of small woody features within the field", shape = "SWF year") +
    theme_bw(base_size = 13) +
    theme(legend.position = "bottom", panel.grid.major.x = element_blank())
  save_plot(p, file, 5.5, 5.5)
}


# table: share of small woody features within the field, agroforestry and control
swf_within_table <- function(swf, dir) {
  d <- dplyr::select(swf, field, control_field, swf_year, prop_swf_within) |>
    dplyr::mutate(swf_year = as.character(swf_year))
  by_field <- d |>
    dplyr::mutate(column = paste(control_field, swf_year, sep = "_"),
                  prop_swf_within = round(prop_swf_within, 3)) |>
    dplyr::select(field, column, prop_swf_within) |>
    tidyr::pivot_wider(names_from = column, values_from = prop_swf_within) |>
    dplyr::arrange(field)
  stats_fun <- function(x, by) {
    dplyr::summarise(x, n = dplyr::n(), mean = mean(prop_swf_within), sd = stats::sd(prop_swf_within),
                     min = min(prop_swf_within), max = max(prop_swf_within), .by = dplyr::all_of(by))
  }
  by_system <- dplyr::bind_rows(
    stats_fun(d, c("control_field", "swf_year")),
    dplyr::mutate(stats_fun(d, "control_field"), swf_year = "all years")
  ) |>
    dplyr::mutate(dplyr::across(c(mean, sd, min, max), \(x) round(x, 3))) |>
    dplyr::arrange(control_field, swf_year)
  c(save_table(by_field, file.path(dir, "swf_within_by_field.csv")),
    save_table(by_system, file.path(dir, "swf_within_by_system.csv")))
}

# heatmap: in-field complexity (y) x SWF beyond the field (x), colour = yield;
# surface = descriptive GAM smooth of field x system x year x crop means, points = fields
plot_heterogeneity_heatmap <- function(moddata_all, file, y = "yield_rel_crop",
                                       ylab = "Relative yield", too_far = 0.2) {
  d <- moddata_all |>
    dplyr::summarise(value = mean(.data[[y]]), n = dplyr::n(),
                     .by = c(field, control_field, year, crop_unified, swf_beyond, prop_swf_within))
  m <- mgcv::gam(value ~ te(swf_beyond, prop_swf_within, k = c(3, 3)), data = d,
                 weights = n / mean(n), family = Gamma(link = "log"), method = "REML")
  g <- expand.grid(swf_beyond = seq(min(d$swf_beyond), max(d$swf_beyond), length.out = 120),
                   prop_swf_within = seq(min(d$prop_swf_within), max(d$prop_swf_within), length.out = 120))
  g$fit <- as.numeric(stats::predict(m, g, type = "response"))
  g$fit[mgcv::exclude.too.far(g$swf_beyond, g$prop_swf_within, d$swf_beyond, d$prop_swf_within,
                              dist = too_far)] <- NA
  pts <- d |>
    dplyr::summarise(value = stats::weighted.mean(value, n),
                     .by = c(field, control_field, swf_beyond, prop_swf_within)) |>
    dplyr::mutate(system = factor(control_field, levels = c("agroforestry", "control"),
                                  labels = c("Agroforestry", "Control")))
  p <- ggplot(g, aes(swf_beyond, prop_swf_within)) +
    geom_raster(aes(fill = fit), interpolate = TRUE) +
    geom_point(data = pts, aes(fill = value, shape = system), size = 3.2, colour = "black", stroke = 0.7) +
    scale_fill_viridis_c(name = ylab, na.value = NA) +
    scale_shape_manual(values = c(Agroforestry = 21, Control = 24), name = NULL) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Small woody features beyond the field (proportion)",
         y = "In-field complexity (proportion of small woody features within the field)",
         caption = "Surface: descriptive GAM smooth of field \u00d7 year \u00d7 crop means; blank = no data nearby.\nPoints: fields (mean over years and crops).") +
    theme_bw(base_size = 12) +
    theme(legend.position = "right", panel.grid = element_blank(),
          plot.caption = element_text(size = 8, colour = "grey30"))
  save_plot(p, file, 8, 6)
}

# heatmap of Pearson correlations (lower triangle), |r| >= threshold in bold
plot_cor_heatmap <- function(df, vars, file, threshold = 0.7) {
  vars <- numeric_cols(df, vars)
  r <- stats::cor(df[vars], use = "pairwise.complete.obs")
  lab <- c(treeage = "Tree age", ACSage = "ACS age", l_shdi = "Shannon diversity",
           l_contag = "Contagion", l_ed = "Edge density", l_np = "Number of patches",
           mean_slope = "Slope mean", sd_slope = "Slope SD",
           prop_swf_within = "SWF within field", swf_beyond = "SWF beyond field",
           temp_C_mean = "Temperature", precip_mm_sum = "Precipitation", sun_h_mean = "Sunshine duration",
           clay = "Clay", sand = "Sand", silt = "Silt", PC1_c = "PC1 climate", PC1_s = "PC1 soil")
  nice <- unname(ifelse(vars %in% names(lab), lab[vars], vars))
  d <- as.data.frame(as.table(r), stringsAsFactors = FALSE)
  d$i <- match(d$Var1, vars)
  d$j <- match(d$Var2, vars)
  d <- d[d$i > d$j, ]
  d$x <- factor(nice[d$j], levels = nice[-length(nice)])
  d$y <- factor(nice[d$i], levels = rev(nice[-1]))
  d$face <- ifelse(abs(d$Freq) >= threshold, "bold", "plain")
  p <- ggplot(d, aes(x, y, fill = Freq)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf("%.2f", Freq), fontface = face), size = 14 / ggplot2::.pt) +
    scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0,
                         limits = c(-1, 1), name = "Pearson r") +
    coord_fixed() +
    labs(x = NULL, y = NULL, caption = paste0("Bold: |r| \u2265 ", threshold)) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank(),
          plot.caption = element_text(size = 9, colour = "grey30"))
  save_plot(p, file, 13, 12)
}


# yield time series per site (dots = crops, lines = mean per year and system),
# growing-season climate as bars in the background (% of the maximum of each variable)
plot_yield_climate_timeseries <- function(moddata_all, file, y = "yield_tha", ylab = "Yield (t/ha)",
                                          clim = c(precip_mm_sum  = "Precipitation",
                                                   temp_C_mean    = "Temperature",
                                                   sun_h_mean = "Sunshine duration")) {
  clim_labels <- clim
  d <- moddata_all |>
    dplyr::mutate(year = as.numeric(as.character(year)), value = .data[[y]],
                  system = factor(control_field, levels = c("agroforestry", "control"),
                                  labels = c("Agroforestry", "Control")))
  pts <- dplyr::summarise(d, value = mean(value, na.rm = TRUE), .by = c(field, system, year, crop_unified))
  lns <- dplyr::summarise(pts, value = mean(value), .by = c(field, system, year))
  ymax <- max(pts$value, na.rm = TRUE)
  
  # climate per site and year: agroforestry field, mean over the crops of that year
  cl <- d |>
    dplyr::filter(system == "Agroforestry") |>
    dplyr::select(field, year, crop_unified, dplyr::all_of(names(clim))) |>
    dplyr::distinct() |>
    dplyr::summarise(dplyr::across(dplyr::all_of(names(clim)), \(x) mean(x, na.rm = TRUE)), .by = c(field, year)) |>
    tidyr::pivot_longer(dplyr::all_of(names(clim)), names_to = "var", values_to = "val") |>
    dplyr::mutate(rel = val / max(val, na.rm = TRUE), .by = var) |>
    dplyr::mutate(var = factor(clim_labels[var], levels = clim_labels),
                  x = year + c(-0.27, 0, 0.27)[as.integer(var)],
                  h = rel * ymax)
  sys_col <- stats::setNames(unname(col_system), c("Agroforestry", "Control"))
  p <- ggplot() +
    geom_col(data = cl, aes(x, h, fill = var), width = 0.25, alpha = 0.35) +
    geom_line(data = dplyr::filter(lns, system == "Agroforestry"), aes(year, value, linetype = system),
              colour = sys_col[["Agroforestry"]], alpha = 0.5, linewidth = 0.9) +
    geom_line(data = dplyr::filter(lns, system == "Control"), aes(year, value, linetype = system),
              colour = sys_col[["Control"]], alpha = 0.5, linewidth = 0.9) +
    geom_point(data = pts, aes(year, value, colour = crop_unified), size = 2.8) +
    facet_wrap(~ field, ncol = 2, scales = "free_x") +
    scale_fill_manual(values = c(Precipitation = "#3182BD", Temperature = "#E6550D", "Sunshine duration" = "#F2C14E"),
                      name = "Growing-season climate") +
    scale_linetype_manual(values = c(Agroforestry = "solid", Control = "dashed"), name = NULL,
                          guide = guide_legend(override.aes = list(colour = unname(sys_col), alpha = 1))) +
    ggsci::scale_colour_npg(name = "Crop") +
    scale_x_continuous(breaks = function(l) seq(ceiling(l[1]), floor(l[2]), 1)) +
    scale_y_continuous(name = ylab, expand = expansion(mult = c(0, 0.05)),
                       sec.axis = sec_axis(~ . / ymax * 100, name = "Climate (% of maximum)")) +
    labs(x = "Year",
         caption = "Bars: growing-season precipitation sum, mean temperature and mean monthly sunshine duration,\neach in % of its maximum across sites and years") +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "white", colour = "grey30"),
          legend.position = "right")
  save_plot(p, file, 15, 14)
}

# supplementary table: site-level predictor values, one row per site x field type;
# year-dependent predictors are averaged over field x year x crop combinations (not over plots)
site_predictor_table <- function(moddata_all, file, clim_vars, soil_vars) {
  vars_const <- c("mean_slope", "sd_slope", soil_vars)
  vars_year  <- c("l_shdi", "l_contag", "l_ed", "l_np", "prop_swf_within", "swf_beyond", clim_vars)
  rng <- function(x) if (min(x) == max(x)) as.character(min(x)) else paste0(min(x), "\u2013", max(x))
  d <- dplyr::mutate(moddata_all, year = as.numeric(as.character(year)))
  n_plots <- dplyr::summarise(d, n_plots = dplyr::n_distinct(plot), n_obs = dplyr::n(),
                              .by = c(field, control_field))
  tab <- d |>
    dplyr::select(field, control_field, year, crop_unified, treeage, ACSage,
                  dplyr::all_of(c(vars_const, vars_year))) |>
    dplyr::distinct() |>
    dplyr::summarise(
      years = rng(year),
      crops = paste(sort(unique(as.character(crop_unified))), collapse = ", "),
      tree_age = rng(round(treeage)),
      acs_age = rng(round(ACSage)),
      dplyr::across(dplyr::all_of(c(vars_const, vars_year)), \(x) round(mean(x, na.rm = TRUE), 2)),
      .by = c(field, control_field)
    ) |>
    dplyr::mutate(tree_age = ifelse(control_field == "control", NA, tree_age),
                  acs_age = ifelse(control_field == "control", NA, acs_age)) |>
    dplyr::left_join(n_plots, by = c("field", "control_field")) |>
    dplyr::relocate(n_plots, n_obs, .after = crops) |>
    dplyr::arrange(field, control_field)
  
  labels <- c(field = "Site", control_field = "Field type", years = "Years", crops = "Crops",
              n_plots = "Plots", n_obs = "Observations", tree_age = "Tree age (years)",
              acs_age = "ACS age (years)", mean_slope = "Slope mean (\u00b0)", sd_slope = "Slope SD (\u00b0)",
              clay = "Clay (g/kg)", sand = "Sand (g/kg)", silt = "Silt (g/kg)",
              l_shdi = "Shannon diversity", l_contag = "Contagion (%)", l_ed = "Edge density (m/ha)",
              l_np = "Number of patches", prop_swf_within = "SWF within field",
              swf_beyond = "SWF beyond field (mean 100\u20131000 m)",
              temp_C_mean = "Temperature (\u00b0C)", precip_mm_sum = "Precipitation (mm)",
              sun_h_mean = "Sunshine duration (h/month)")
  names(tab) <- ifelse(names(tab) %in% names(labels), labels[names(tab)], names(tab))
  save_table(tab, file)
}

# one combined figure of the Zuur et al. (2010) data exploration for one field type (panels a-e)
plot_zuur_overview <- function(df, df_collin, y, covariates, groups, collin_vars, file, threshold = 0.7) {
  lab <- c(yield_tha = "Yield (t/ha)", yield_rel_crop = "Relative yield",
           distance_to_tree_strip = "Distance to tree strip", treeage = "Tree age", ACSage = "ACS age",
           l_shdi = "Shannon diversity", l_contag = "Contagion", l_ed = "Edge density", l_np = "Number of patches",
           mean_slope = "Slope mean", sd_slope = "Slope SD", prop_swf_within = "SWF within field",
           swf_beyond = "SWF beyond field", PC1_c = "PC1 climate", PC1_s = "PC1 soil",
           temp_C_mean = "Temperature", precip_mm_sum = "Precipitation", sun_h_mean = "Sunshine duration",
           clay = "Clay", sand = "Sand", silt = "Silt", field = "Site", year = "Year",
           crop_unified = "Crop", crop_season = "Sowing season")
  nice <- function(v) unname(ifelse(v %in% names(lab), lab[v], v))
  covs <- numeric_cols(df, covariates)
  col1 <- col_system[[as.character(unique(df$control_field))[1]]]
  base <- theme_bw() + theme(panel.grid.minor = element_blank(),
                             strip.background = element_rect(fill = "white", colour = "grey30"))
  
  # a) outliers: Cleveland dotplots of the response and the covariates
  pa <- df |>
    dplyr::mutate(.obs = dplyr::row_number()) |>
    dplyr::select(.obs, dplyr::all_of(c(y, covs))) |>
    tidyr::pivot_longer(-.obs, names_to = "var", values_to = "value") |>
    dplyr::mutate(var = factor(nice(var), levels = nice(c(y, covs)))) |>
    ggplot(aes(value, .obs)) +
    geom_point(size = 0.6, colour = col1, alpha = 0.6) +
    facet_wrap(~ var, scales = "free_x", nrow = 2) +
    labs(title = "Outliers", x = "Value", y = "Order of observation") + base
  
  # b) homogeneity of variance: boxplots per group
  gb <- dplyr::bind_rows(lapply(groups, function(g)
    data.frame(group = nice(g), level = as.character(df[[g]]), value = df[[y]])))
  gb$level <- factor(gb$level, levels = unique(gb$level[order(suppressWarnings(as.numeric(gb$level)), gb$level)]))
  gb$group <- factor(gb$group, levels = nice(groups))
  pb <- ggplot(gb, aes(level, value)) +
    geom_boxplot(fill = col1, alpha = 0.35, outlier.size = 0.6) +
    facet_wrap(~ group, scales = "free_x", nrow = 1) +
    labs(title = "Homogeneity of variance", x = NULL, y = nice(y)) + base +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # c) distribution and zeros, d) distribution within crops
  nz <- sum(df[[y]] == 0, na.rm = TRUE)
  pc <- ggplot(df, aes(.data[[y]])) +
    geom_histogram(bins = 30, fill = col1, colour = "white") +
    labs(title = "Distribution", subtitle = sprintf("Zero yields: %d (%.1f %%)", nz, 100 * nz / nrow(df)),
         x = nice(y), y = "Count") + base
  pd <- ggplot(df, aes(.data[[y]])) +
    geom_histogram(bins = 20, fill = col1, colour = "white") +
    facet_wrap(~ crop_unified, scales = "free") +
    labs(title = "Distribution within crops", x = nice(y), y = "Count") + base
  
  # e) collinearity of the raw covariates (before PCA)
  cv <- numeric_cols(df_collin, collin_vars)
  r <- stats::cor(df_collin[cv], use = "pairwise.complete.obs")
  cr <- as.data.frame(as.table(r), stringsAsFactors = FALSE)
  cr <- cr[match(cr$Var1, cv) > match(cr$Var2, cv), ]
  cr$x <- factor(nice(cr$Var2), levels = nice(cv)[-length(cv)])
  cr$y <- factor(nice(cr$Var1), levels = rev(nice(cv)[-1]))
  pe <- ggplot(cr, aes(x, y, fill = Freq)) +
    geom_tile(colour = "white") +
    geom_text(data = cr[abs(cr$Freq) >= threshold, ], aes(label = sprintf("%.2f", Freq)),
              size = 12 / ggplot2::.pt, fontface = "bold") +
    scale_fill_gradient2(low = "#3C5488", mid = "white", high = "#E64B35", midpoint = 0,
                         limits = c(-1, 1), name = "Pearson r") +
    coord_fixed() +
    labs(title = "Collinearity", x = NULL, y = NULL) +
    base + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  
  design <- "
AAAAAA
BBBBBB
CCCEEE
DDDEEE"
  p <- patchwork::wrap_plots(A = pa, B = pb, C = pc, D = pd, E = pe, design = design) +
    patchwork::plot_layout(heights = c(1.1, 1, 1.1, 1.3)) +
    patchwork::plot_annotation(tag_levels = list(paste0(letters[1:5], ")")))
  save_plot(p, file, 20, 24)
}
