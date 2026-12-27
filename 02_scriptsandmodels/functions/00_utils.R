path_in <- function(...) here::here("01_inputdata", ...)

# colours (NPG palette, ggsci): agroforestry vs control and their shades
col_system <- c(agroforestry = "#6a1b9a", control = "#f6c24b")
col_acs_shades   <- c("#b83f7b", "#6a1b9a", "#3d0e39")
col_ctrl_shades <- c("#f7e6a0", "#f6c24b", "#FF9F1C")
col_strip <- "white"
map_colours  <- c(agroforestry = "#6a1b9a",   # purple
                  control      = "#FF9F1C")   # tangerine 
path_out <- function(...) here::here("03_outputdata", ...)

res_dir <- function(...) {
  p <- here::here("04_resultsfigurestables", ...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

# accepts all spellings, e.g. "Ihinger Hof Field", "Ihinger Hof", "IhingerHof", "Ihinger"
short_field_name <- function(x) {
  s <- gsub("\\s+", "", sub("\\s*field\\s*$", "", trimws(x), ignore.case = TRUE))
  s <- ifelse(tolower(s) %in% c("ihingerhof", "ihinger"), "IhingerHof", s)
  paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s)))
}

# field polygons incl. control fields (fieldpolygons_with_control.csv),
# renamed to the column names used in the rest of the pipeline
read_fieldpolygons <- function(file) {
  readr::read_csv(file, show_col_types = FALSE) |>
    dplyr::transmute(
      field = short_field_name(field), control_field,
      Latitude = cent_lat, Longitude = cent_long,
      minLatitude = min_lat, minLongitude = min_long,
      maxLatitude = max_lat, maxLongitude = max_long,
      Area = area_ha, mean_slope = MEAN, sd_slope = STD
    ) |>
    as.data.frame()
}

# same formula and earth radius as geosphere::distHaversine
haversine <- function(lon1, lat1, lon2, lat2, r = 6378137) {
  rad <- pi / 180
  dlat <- (lat2 - lat1) * rad
  dlon <- (lon2 - lon1) * rad
  a <- sin(dlat / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(dlon / 2)^2
  a <- pmin(a, 1)
  2 * atan2(sqrt(a), sqrt(1 - a)) * r
}

rename_col <- function(df, old, new) {
  names(df)[names(df) == old] <- new
  df
}

dist_from_id <- function(x) as.numeric(stringr::str_extract(x, "\\d+(?=m)"))

pick_file <- function(files, pattern) {
  f <- files[grepl(pattern, basename(files))]
  if (length(f) != 1) stop("Expected one file matching '", pattern, "', found ", length(f))
  f
}

# gives each column the type read_csv() would guess after write.csv(),
# as in the old script-based pipeline
as_csv_types <- function(df) {
  df <- as.data.frame(dplyr::ungroup(df))
  df[] <- lapply(df, as.character)
  tibble::as_tibble(readr::type_convert(df, col_types = readr::cols()))
}

save_table <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  readr::write_excel_csv(as.data.frame(x), file)
  file
}

# text sizes for all figures: labels at least 14 pt, titles 18 pt
paper_text <- function(title = 18) {
  ggplot2::theme(
    axis.text     = ggplot2::element_text(size = 14),
    axis.title    = ggplot2::element_text(size = 18),
    legend.text   = ggplot2::element_text(size = 14),
    legend.title  = ggplot2::element_text(size = 16),
    strip.text    = ggplot2::element_text(size = 16),
    plot.title    = ggplot2::element_text(size = title, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 14),
    plot.caption  = ggplot2::element_text(size = 14),
    plot.tag      = ggplot2::element_text(size = 18, face = "bold")
  )
}
with_paper_text <- function(p, title = 18) {
  if (inherits(p, "patchwork")) p & paper_text(title) else p + paper_text(title)
}

save_plot <- function(p, file, width = 8, height = 5) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file, with_paper_text(p), width = width, height = height, dpi = 300)
  file
}

# base-graphics PNGs are drawn into a temporary file and then copied
png_open <- function(...) {
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp, ...)
  tmp
}

png_close <- function(tmp, file) {
  grDevices::dev.off()
  file.copy(tmp, file, overwrite = TRUE)
  invisible(file)
}
