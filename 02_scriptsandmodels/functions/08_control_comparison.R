# ---- helpers ---------------------------------------------------------------

control_field_colours <- col_system

summarise_yield <- function(d, groups) {
  d |>
    dplyr::filter(!is.na(yield_tha)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(
      mean = mean(yield_tha),
      n    = dplyr::n(),
      se   = dplyr::if_else(n > 1, stats::sd(yield_tha) / sqrt(n), NA_real_),
      .groups = "drop"
    )
}

# keep only field-year-crop combinations that have both control and agroforestry
keep_paired <- function(s) {
  s |>
    dplyr::group_by(field, year, crop_unified) |>
    dplyr::filter(dplyr::n_distinct(control_field) == 2) |>
    dplyr::ungroup()
}



# ---- (3) all fields in one graph: control yield ---------------------------

control_yield <- function(d) {
  summarise_yield(d, c("field", "year", "crop_unified", "control_field")) |>
    keep_paired() |>
    dplyr::select(field, year, crop_unified, control_field, mean) |>
    tidyr::pivot_wider(names_from = control_field, values_from = mean) |>
    dplyr::mutate(rel_yield = agroforestry / control * 100)
}

plot_control_yield <- function(rel) {
  ggplot2::ggplot(rel, ggplot2::aes(field, rel_yield)) +
    ggplot2::geom_hline(yintercept = 100, linetype = "dashed") +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "grey90") +
    ggplot2::geom_jitter(ggplot2::aes(colour = crop_unified),
                         width = 0.15, height = 0, size = 2) +
    ggsci::scale_colour_npg() +
    ggplot2::labs(x = NULL,
                  y = "Agroforestry yield control to control (%)",
                  colour = "Crop") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}


plot_yield_timeseries <- function(d, file) {
  s <- summarise_yield(d, c("field", "year", "crop_unified", "control_field"))
  
  crops <- s |>
    dplyr::group_by(field, year) |>
    dplyr::summarise(crop = paste(sort(unique(crop_unified)), collapse = "/"),
                     .groups = "drop")
  
  pd <- position_dodge(width = 0.3)
  
  p <- ggplot(s, aes(year, mean, colour = control_field, group = control_field)) +
    geom_line(position = pd) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.2, position = pd, na.rm = TRUE) +
    geom_point(size = 2, position = pd) +
    geom_text(data = crops, aes(x = year, y = -Inf, label = crop),
              inherit.aes = FALSE, angle = 90, hjust = -0.1, size = 14 / ggplot2::.pt) +
    facet_wrap(~ field, scales = "free") +
    scale_colour_manual(values = control_field_colours) +
    scale_x_continuous(breaks = function(x) seq(ceiling(x[1]), floor(x[2]), by = 1)) +
    labs(x = "Year", y = "Yield (t/ha), mean ± SE", colour = NULL) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(size = 14)
    )
  print(p)
  save_plot(p, file, 14, 9)
}

plot_yield_bars <- function(d, file) {
  s <- summarise_yield(d, c("field", "year", "crop_unified", "control_field")) |>
    keep_paired() |>
    dplyr::mutate(label = paste0(year, "\n", crop_unified))
  
  dodge <- position_dodge(width = 0.8)
  
  p <- ggplot(s, aes(label, mean, fill = control_field)) +
    geom_col(position = dodge, width = 0.7) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  position = dodge, width = 0.2, na.rm = TRUE) +
    facet_wrap(~ field, scales = "free") +
    scale_fill_manual(values = control_field_colours) +
    labs(x = NULL, y = "Yield (t/ha), mean ± SE", fill = NULL) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(size = 14)
    )
  print(p)
  save_plot(p, file, 14, 9)
}

plot_control_yield <- function(rel, file) {
  p <- ggplot(rel, aes(field, rel_yield)) +
    geom_hline(yintercept = 100, linetype = "dashed", colour = "grey50") +
    geom_boxplot(outlier.shape = NA, fill = "grey90") +
    geom_jitter(aes(colour = crop_unified), width = 0.15, height = 0, size = 2) +
    ggsci::scale_colour_npg() +
    labs(x = NULL, y = "Agroforestry yield control to control (%)", colour = "Crop") +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  print(p)
  save_plot(p, file, 10, 7)
}

# agroforestry vs control as two groups ----------------------------------------

# yield per plot with a system label; paired_only = TRUE keeps only sites that have both field types
system_yield_data <- function(moddata_all, y = "yield_tha", paired_only = FALSE) {
  d <- moddata_all |>
    dplyr::mutate(value = .data[[y]],
                  system = factor(control_field, levels = c("agroforestry", "control"),
                                  labels = c("Agroforestry", "Control"))) |>
    dplyr::filter(!is.na(value))
  if (paired_only) {
    both <- d |> dplyr::distinct(field, system) |> dplyr::count(field) |> dplyr::filter(n == 2)
    d <- dplyr::filter(d, field %in% both$field)
  }
  d
}

# one-way ANOVA (F-test) of yield between the two groups
system_anova <- function(d) {
  a <- summary(stats::aov(value ~ system, data = d))[[1]]
  data.frame(F = a[1, "F value"], df1 = a[1, "Df"], df2 = a[2, "Df"], p = a[1, "Pr(>F)"])
}

# table: n, mean, SD, min, max per group, plus the F-test
yield_system_table <- function(moddata_all, file, y = "yield_tha", paired_only = FALSE) {
  d <- system_yield_data(moddata_all, y, paired_only)
  tab <- d |>
    dplyr::summarise(n = dplyr::n(), mean = mean(value), sd = stats::sd(value),
                     min = min(value), max = max(value), .by = system) |>
    dplyr::mutate(dplyr::across(c(mean, sd, min, max), \(x) round(x, 2)))
  test <- system_anova(d) |> dplyr::mutate(F = round(F, 2), p = signif(p, 3))
  c(save_table(tab, file),
    save_table(test, sub("\\.csv$", "_anova.csv", file)))
}

# figure: boxplot with raw data and mean +- SD per group, F-test in the subtitle
plot_yield_system <- function(moddata_all, file, y = "yield_tha", ylab = "Yield (t/ha)",
                              paired_only = FALSE) {
  d <- system_yield_data(moddata_all, y, paired_only)
  s <- dplyr::summarise(d, mean = mean(value), sd = stats::sd(value), n = dplyr::n(), .by = system)
  a <- system_anova(d)
  p_lab <- if (a$p < 0.001) "p < 0.001" else paste0("p = ", signif(a$p, 2))
  cols <- stats::setNames(unname(col_system), c("Agroforestry", "Control"))
  p <- ggplot(d, aes(system, value)) +
    geom_jitter(aes(colour = system), width = 0.15, height = 0, alpha = 0.3, size = 1.2) +
    geom_boxplot(fill = NA, width = 0.45, outlier.shape = NA, colour = "grey30") +
    geom_pointrange(data = s, aes(y = mean, ymin = mean - sd, ymax = mean + sd),
                    colour = "black", shape = 18, size = 0.9, position = position_nudge(x = 0.32)) +
    geom_text(data = s, aes(y = -Inf, label = paste0("n = ", n)), vjust = -0.6, size = 14 / ggplot2::.pt) +
    scale_colour_manual(values = cols, guide = "none") +
    labs(x = NULL, y = ylab,
         subtitle = sprintf("One-way ANOVA: F(%d, %d) = %.2f, %s", a$df1, a$df2, a$F, p_lab),
         caption = "Box: median and quartiles; diamond: mean \u00b1 SD; points: plots") +
    theme_bw() +
    theme(panel.grid.major.x = element_blank())
  save_plot(p, file, 6.5, 6.5)
}
# justt jitter 
plot_yield_system_jitter <- function(moddata_all, file, y = "yield_tha", ylab = "Yield (t/ha)",
                              paired_only = FALSE) {
  d <- system_yield_data(moddata_all, y, paired_only)
  s <- dplyr::summarise(d, mean = mean(value), sd = stats::sd(value), n = dplyr::n(), .by = system)
  a <- system_anova(d)
  p_lab <- if (a$p < 0.001) "p < 0.001" else paste0("p = ", signif(a$p, 2))
  cols <- stats::setNames(unname(col_system), c("Agroforestry", "Control"))
  p <- ggplot(d, aes(system, value)) +
    geom_jitter(aes(colour = system), width = 0.15, height = 0, alpha = 0.3, size = 1.5) +
    geom_boxplot(fill = "white", width = 0.3, outlier.shape = NA,
                 colour = "black", linewidth = 0.94)+
    scale_colour_manual(values = cols, guide = "none") +
        theme_void()
  save_plot(p, file, 6.5, 6.5)
}


# 3) table: n, mean, SD, min, max per site x crop x system ----------------------
yield_site_crop_table <- function(moddata_all, file, y = "yield_tha") {
  system_yield_data(moddata_all, y) |>
    dplyr::summarise(n = dplyr::n(), mean = mean(value), sd = stats::sd(value),
                     min = min(value), max = max(value), .by = c(field, crop_unified, system)) |>
    dplyr::mutate(dplyr::across(c(mean, sd, min, max), \(x) round(x, 2))) |>
    dplyr::arrange(field, crop_unified, system) |>
    save_table(file)
}

# 1) one-way ANOVA ACS vs control within every site x crop that has both systems
#    (years pooled), with Holm correction for the number of tests
yield_site_crop_tests <- function(moddata_all, file, y = "yield_tha", min_n = 2) {
  d <- system_yield_data(moddata_all, y)
  lv <- levels(d$system)
  d |>
    dplyr::group_by(field, crop_unified) |>
    dplyr::filter(all(table(system) >= min_n)) |>
    dplyr::group_modify(function(g, key) {
      a <- summary(stats::aov(value ~ system, data = g))[[1]]
      m <- tapply(g$value, g$system, mean)
      data.frame(n_acs = sum(g$system == lv[1]), n_control = sum(g$system == lv[2]),
                 mean_acs = m[[lv[1]]], mean_control = m[[lv[2]]],
                 diff_pct = 100 * (m[[lv[1]]] / m[[lv[2]]] - 1),
                 F = a[1, "F value"], df1 = a[1, "Df"], df2 = a[2, "Df"], p = a[1, "Pr(>F)"])
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(p_holm = stats::p.adjust(p, method = "holm"),
                  sig = dplyr::case_when(p_holm < 0.001 ~ "***", p_holm < 0.01 ~ "**",
                                         p_holm < 0.05 ~ "*", .default = "n.s."),
                  dplyr::across(c(mean_acs, mean_control, diff_pct, F), \(x) round(x, 2)),
                  dplyr::across(c(p, p_holm), \(x) signif(x, 3))) |>
    save_table(file)
}

# 2) boxplots ACS vs control per site, with the per-site ANOVA p-value (crops pooled)
plot_yield_system_by_site <- function(moddata_all, file, y = "yield_tha", ylab = "Yield (t/ha)") {
  d <- system_yield_data(moddata_all, y)
  s <- dplyr::summarise(d, mean = mean(value), sd = stats::sd(value), .by = c(field, system))
  tests <- d |>
    dplyr::group_by(field) |>
    dplyr::filter(dplyr::n_distinct(system) == 2) |>
    dplyr::group_modify(function(g, key) {
      a <- summary(stats::aov(value ~ system, data = g))[[1]]
      data.frame(p = a[1, "Pr(>F)"])
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(lab = ifelse(p < 0.001, "p < 0.001", paste0("p = ", signif(p, 2))))
  cols <- stats::setNames(unname(col_system), levels(d$system))
  p <- ggplot(d, aes(system, value)) +
    geom_jitter(aes(colour = system), width = 0.15, height = 0, alpha = 0.3, size = 1.1) +
    geom_boxplot(fill = NA, width = 0.45, outlier.shape = NA, colour = "grey30") +
    geom_pointrange(data = s, aes(y = mean, ymin = mean - sd, ymax = mean + sd),
                    colour = "black", shape = 18, size = 0.7, position = position_nudge(x = 0.32)) +
    geom_text(data = tests, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
              vjust = 1.4, size = 14 / ggplot2::.pt) +
    facet_wrap(~ field, ncol = 4, scales = "free_y") +
    scale_colour_manual(values = cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = NULL, y = ylab,
         caption = "Box: median and quartiles; diamond: mean \u00b1 SD; p: one-way ANOVA per site (crops and years pooled)") +
    theme_bw() +
    theme(panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "white", colour = "grey30"))
  save_plot(p, file, 14, 9)
}