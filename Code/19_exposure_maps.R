# 19_exposure_maps.R
# Maps of the exposure for every definition of the study: one map for each
# percentile and each way of computing the temperature thresholds, the
# heatwave days, the ozone cut-offs and the days with both exposures.
#
# Each map shows the 33 study municipalities, coloured, over the other
# municipalities of the Metropolitan Region in grey. A map can be limited to
# the urban sector of each municipality (config/urban_sectors.geojson): its
# value is the same, only the area it is painted on changes. The map is drawn
# once per group and area, as a picture (SVG) whose colours the report changes
# when the reader chooses a definition, with or without the abbreviation of
# each study municipality; the other municipalities are never labelled. The
# report saves the map on screen as a PNG at the resolution of config$figures,
# and lists its values in a table.
#
# Inputs
#   Data/Derived/exposure_2009_2020.csv                    from Code/13
#   Output/Tables/temperature_thresholds.csv               from Code/10
#   Output/Tables/ozone_cutoffs.csv                        from Code/13
#   Output/Tables/compound_frequency_by_municipality.csv   from Code/13
#   config/metropolitan_region.geojson      polygons, see Code/06_region_polygons.R
#   config/urban_sectors.geojson            urban sectors, see Code/09_urban_sectors.R
#   config/municipality_abbreviations.csv   labels of the study municipalities
# Outputs, in Output/Tables
#   map_catalogue.csv   one row per map: what it shows, its unit and its classes
#   map_values.csv      one row per map and municipality: the value, the value
#                       as the map shows it, and its class
#   urban_sector_areas.csv   one row per municipality: its area and the area
#                       of its urban sector, as the polygons of the maps give them
# Outputs, in Output/Figures
#   map_study_area      the study municipalities with their abbreviations and
#                       their urban sectors (PDF, PNG)
#   maps_temperature.html, maps_heatwave.html, maps_ozone.html, maps_compound.html
#                       the picture and the values of each group of maps, which
#                       docs/deliverable_1_exposure.qmd includes

suppressPackageStartupMessages(library(sf))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
source(here::here("Code", "02_plot_style.R"))

rules <- get_param("maps")
figure_rules <- get_param("figures")
study_years <- get_param("study", "years")
n_years <- diff(study_years) + 1
reference_years <- get_param("temperature", "percentile_reference_years")
percentiles <- unlist(get_param("temperature", "percentile_thresholds"))
absolute_c <- get_param("temperature", "absolute_threshold_celsius")
durations <- unlist(get_param("temperature", "min_consecutive_days"))
season_in_use <- get_param("temperature", "percentile_season")
cutoffs <- unlist(get_param("air_pollution", "ozone_percentile_cutoffs"))
methods <- unlist(get_param("air_pollution", "interpolation_methods"))
ozone_main <- get_param("air_pollution", "ozone_series_main")
method_main <- get_param("air_pollution", "interpolation_method_main")
heatwave_main <- get_param("models", "heatwave_main")
cutoff_main <- get_param("models", "ozone_cutoff_main")
stopifnot(isTRUE(get_param("temperature", "include_ehf")))

period_text <- sprintf("Warm seasons of %d to %d", study_years[1], study_years[2])
reference_text <- sprintf("%d to %d", reference_years[1], reference_years[2])

# ---- 1. Municipalities and polygons -------------------------------------------

# The study municipalities with their abbreviation and the place of their
# label, and the polygons and the frame of the maps, in metres
utm <- get_param("interpolation", "crs_epsg")
mapped <- read_map_municipalities(rules, utm)
municipalities <- mapped$municipalities
shapes <- mapped$shapes
study_shapes <- shapes$study
region_outline <- shapes$outline
frame <- shapes$frame
study_outline <- sf::st_union(sf::st_geometry(study_shapes))

# ---- 2. What every map shows --------------------------------------------------

exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8")
days <- exposure[in_study_period == TRUE & warm_season == TRUE]
rm(exposure)
stopifnot(setequal(days$com, municipalities$com))

series_labels <- c(o3 = "Delivered series, 24-hour mean", o3obs = "Rebuilt series, 24-hour mean",
                   o3mda8 = "Rebuilt series, MDA8")
method_labels <- c(idw = "IDW", ok = "Ordinary kriging")
stopifnot(all(methods %in% names(method_labels)), ozone_main %in% names(series_labels))
ordinal <- function(p) paste0(p, "th")
threshold_ids <- c(paste0("p", percentiles), paste0(absolute_c, "c"), "ehf")
threshold_labels <- setNames(c(paste0("P", percentiles), paste0(absolute_c, " °C"), "EHF"),
                             threshold_ids)
duration_ids <- paste0(durations, "d")

# The sentence that defines the days counted, for a threshold and n days
heat_text <- function(threshold, n) {
  if (threshold == "ehf") {
    return(sprintf("Excess heat factor above zero, computed over %d days", n))
  }
  hot <- if (grepl("^p[0-9]+$", threshold)) {
    sprintf("Maximum temperature above the %s percentile of the municipality",
            ordinal(sub("^p", "", threshold)))
  } else {
    sprintf("Maximum temperature above %d °C", absolute_c)
  }
  if (n == 1) hot else sprintf("%s for at least %d consecutive days", hot, n)
}
ozone_text <- function(series, method) sprintf("%s, %s", series_labels[[series]], method_labels[[method]])
lower_first <- function(text) paste0(tolower(substr(text, 1, 1)), substring(text, 2))

# A map is one value per study municipality. `keys` are the choices of the
# reader that show it: one option of each row of buttons, joined by "|".
maps <- new_map_collection(municipalities$com)
add_map <- maps$add
per_year <- function(column) days[, .(value = sum(get(column)) / n_years), by = com]

# Temperature: the mean of the warm seasons and the thresholds under both rules
thresholds <- fread(file.path(dir_tables, "temperature_thresholds.csv"), encoding = "UTF-8")
season_rules <- c(all_year = "All the days of the year", warm_season = "Warm-season days")
stopifnot(setequal(thresholds$season_rule, names(season_rules)),
          season_in_use %in% names(season_rules))
add_map("tmax_mean", "temperature", paste("mean", names(season_rules), sep = "|"),
        "Mean of the daily maximum temperature", period_text, "°C", 1, "orange",
        days[, .(value = mean(tmax)), by = com])
for (rule in names(season_rules)) {
  for (p in percentiles) {
    used <- if (rule == season_in_use) "the threshold of the heatwave indicators" else
      "shown for comparison, not used"
    add_map(sprintf("tmax_p%d_%s", p, rule), "temperature", paste(paste0("p", p), rule, sep = "|"),
            sprintf("%s percentile of the daily maximum temperature", ordinal(p)),
            sprintf("%s of %s: %s", season_rules[[rule]], reference_text, used),
            "°C", 1, "orange",
            thresholds[season_rule == rule, .(com, value = get(paste0("p", p)))])
  }
}

# Heatwaves: hot days (no condition on the days before) and heatwave days
for (threshold in threshold_ids) {
  if (threshold != "ehf") {
    add_map(paste0("hot_", threshold), "heatwave", paste(threshold, "1d", sep = "|"),
            "Hot days per year", c(heat_text(threshold, 1), period_text),
            "Days per year", 1, "orange", per_year(paste0("hot_", threshold)))
  }
  for (n in durations) {
    indicator <- sprintf("hw_%s_%dd", threshold, n)
    add_map(indicator, "heatwave", paste(threshold, paste0(n, "d"), sep = "|"),
            "Heatwave days per year", c(heat_text(threshold, n), period_text),
            "Days per year", 1, "orange", per_year(indicator))
  }
}

# Ozone: the mean and the cut-offs of each series and method
ozone_cutoffs <- fread(file.path(dir_tables, "ozone_cutoffs.csv"), encoding = "UTF-8")
stopifnot(all(paste0("p", cutoffs) %in% names(ozone_cutoffs)))
for (series in names(series_labels)) {
  for (method in methods) {
    column <- paste(series, method, sep = "_")
    add_map(paste0(column, "_mean"), "ozone", paste(series, method, "mean", sep = "|"),
            "Mean ozone", c(ozone_text(series, method), period_text), "ppb", 1, "blue",
            days[, .(value = mean(get(column), na.rm = TRUE)), by = com])
    for (p in cutoffs) {
      add_map(sprintf("%s_p%d", column, p), "ozone", paste(series, method, paste0("p", p), sep = "|"),
              sprintf("%s percentile of ozone: the cut-off of the days above P%d", ordinal(p), p),
              c(ozone_text(series, method),
                sprintf("Percentile of the warm-season days of %d to %d in each municipality",
                        study_years[1], study_years[2])),
              "ppb", 1, "blue", ozone_cutoffs[series == column, .(com, value = get(paste0("p", p)))])
    }
  }
}

# Compound exposure: days with a heatwave and high ozone, for every pair of
# definitions, as days per year and as a share of the heatwave days
compound <- fread(file.path(dir_tables, "compound_frequency_by_municipality.csv"), encoding = "UTF-8")
for (threshold in threshold_ids) for (n in durations) {
  indicator <- sprintf("hw_%s_%dd", threshold, n)
  for (series in names(series_labels)) for (method in methods) for (p in cutoffs) {
    flag <- sprintf("%s_%s_gt_p%d", series, method, p)
    counts <- compound[heatwave == indicator & ozone == flag]
    stopifnot(nrow(counts) == nrow(municipalities))
    subtitle <- c(heat_text(threshold, n),
                  sprintf("Ozone above the %s percentile of the municipality: %s. %s",
                          ordinal(p), lower_first(ozone_text(series, method)), period_text))
    choice <- c(threshold, paste0(n, "d"), series, method, paste0("p", p))
    add_map(paste(indicator, flag, "days", sep = "__"), "compound",
            paste(c("days", choice), collapse = "|"),
            "Days per year with a heatwave and high ozone", subtitle, "Days per year", 1,
            "orange", counts[, .(com, value = e11 / n_years)])
    add_map(paste(indicator, flag, "share", sep = "__"), "compound",
            paste(c("share", choice), collapse = "|"),
            "Heatwave days that are also high-ozone days", subtitle, "% of the heatwave days", 0,
            "blue", counts[, .(com, value = ifelse(e10 + e11 > 0, 100 * e11 / (e10 + e11), NA_real_))],
            missing_label = "No heatwave days")
  }
}

# ---- 3. Classes of every map --------------------------------------------------

# classify_maps() of Code/02_plot_style.R: the classes and the colours of each
# map, computed here so that the report only paints them
family_order <- c("temperature", "heatwave", "ozone", "compound")
tables <- classify_maps(maps$collected(), municipalities, rules$classes_of_single_values,
                        rules$classes_target, family_order)
catalogue <- tables$catalogue
values <- tables$values
fwrite(catalogue, file.path(dir_tables, "map_catalogue.csv"))
fwrite(values, file.path(dir_tables, "map_values.csv"))

# ---- 4. The pictures of the map -----------------------------------------------

# map_canvas() of Code/02_plot_style.R draws one for each area a map can be
# limited to (maps$areas of config/config.yml), at the width of config$figures
areas <- unlist(rules$areas)
pictures <- map_pictures(shapes, municipalities, figure_rules$width_double_mm, rules$label_size_pt,
                         areas)

# ---- 5. One file per group of maps --------------------------------------------

# The rows of buttons of each group, and the choice the map opens with: the
# working definitions of the configuration
threshold_options <- map_options(threshold_labels)
duration_labels <- setNames(sprintf("%d days or more", durations), duration_ids)
series_short <- c(o3 = "Delivered, 24-hour mean", o3obs = "Rebuilt, 24-hour mean",
                  o3mda8 = "Rebuilt, MDA8")
cutoff_labels <- setNames(paste0("P", cutoffs), paste0("p", cutoffs))
main_threshold <- sub("^hw_(.*)_[0-9]+d$", "\\1", heatwave_main)
main_duration <- sub("^hw_.*_([0-9]+d)$", "\\1", heatwave_main)
stopifnot(main_threshold %in% threshold_ids, main_duration %in% duration_ids)

groups <- list(
  temperature = list(
    dimensions = list(
      list(id = "statistic", label = "Shown",
           options = map_options(c(mean = "Mean of the warm seasons",
                                  setNames(paste0("P", percentiles), paste0("p", percentiles))))),
      list(id = "rule", label = "Percentile computed over",
           options = map_options(setNames(
             ifelse(names(season_rules) == season_in_use, paste(season_rules, "(in use)"), season_rules),
             names(season_rules))))
    ),
    # The percentile of the working definition, when it is a percentile
    default = c(if (main_threshold %in% paste0("p", percentiles)) main_threshold else "mean",
                season_in_use)
  ),
  heatwave = list(
    dimensions = list(
      list(id = "threshold", label = "Threshold", options = threshold_options),
      list(id = "duration", label = "Consecutive days",
           options = map_options(c("1d" = "Hot days (1 or more)", duration_labels)))
    ),
    default = c(main_threshold, main_duration)
  ),
  ozone = list(
    dimensions = list(
      list(id = "series", label = "Series", options = map_options(series_short)),
      list(id = "method", label = "Interpolation", options = map_options(method_labels[methods])),
      list(id = "statistic", label = "Shown",
           options = map_options(c(mean = "Mean of the warm seasons", cutoff_labels)))
    ),
    default = c(ozone_main, method_main, paste0("p", cutoff_main))
  ),
  compound = list(
    dimensions = list(
      list(id = "measure", label = "Shown",
           options = map_options(c(days = "Days per year", share = "% of the heatwave days"))),
      list(id = "threshold", label = "Heatwave threshold", options = threshold_options),
      list(id = "duration", label = "Consecutive days", options = map_options(duration_labels)),
      list(id = "series", label = "Ozone series", options = map_options(series_short)),
      list(id = "method", label = "Interpolation", options = map_options(method_labels[methods])),
      list(id = "cutoff", label = "Ozone above", options = map_options(cutoff_labels))
    ),
    default = c("days", main_threshold, main_duration, ozone_main, method_main,
                paste0("p", cutoff_main))
  )
)
stopifnot(identical(names(groups), family_order))

# write_map_explorer() of Code/02_plot_style.R: every choice of the reader
# either shows a map or is not offered
for (family_name in names(groups)) {
  n_maps <- write_map_explorer(file.path(dir_figures, paste0("maps_", family_name, ".html")),
                               family_name, groups[[family_name]]$dimensions,
                               groups[[family_name]]$default, tables, pictures, areas,
                               rules$default_area, municipalities, figure_rules$png_dpi)
  message(sprintf("maps_%s.html: %d maps", family_name, n_maps))
}

# ---- 6. The study area, as a figure -------------------------------------------

# The area of each municipality and of its urban sector, from the polygons of
# the maps: simplified outlines, so the areas are approximate
km2 <- function(polygons) as.numeric(sf::st_area(polygons)) / 1e6
sector_areas <- data.table(
  com = municipalities$com, municipality = municipalities$municipality,
  abbreviation = municipalities$abbreviation,
  area_km2 = km2(study_shapes), urban_km2 = km2(shapes$urban)
)
sector_areas[, urban_pct := 100 * urban_km2 / area_km2]
# A municipality inside the urban limit has its whole polygon as its sector
sector_areas[, urban_in_whole := urban_km2 > area_km2 * (1 - 1e-9)]
stopifnot(identical(shapes$urban$com, sector_areas$com), all(sector_areas$urban_km2 > 0),
          all(sector_areas$urban_km2 <= sector_areas$area_km2 * (1 + 1e-9)))
fwrite(sector_areas, file.path(dir_tables, "urban_sector_areas.csv"))

# The same picture drawn with ggplot2 and saved as PDF and PNG: the study
# municipalities with their abbreviations over the other municipalities, and
# the urban sector of each one in a darker blue
study_plot <- merge(study_shapes, municipalities, by = "com")
locator <- ggplot() +
  geom_sf(data = region_outline, fill = map_colours$backdrop, colour = ink$muted, linewidth = 0.15) +
  geom_sf(data = study_outline, fill = ink$secondary, colour = NA) +
  annotate("rect", xmin = frame[["xmin"]], xmax = frame[["xmax"]], ymin = frame[["ymin"]],
           ymax = frame[["ymax"]], fill = NA, colour = ink$primary, linewidth = 0.25) +
  coord_sf(crs = utm, datum = NA) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = ink$axis, linewidth = 0.25))
study_area <- ggplot() +
  map_backdrop(shapes, "whole") +
  geom_sf(data = study_plot, fill = ramp_blue[1], colour = NA) +
  geom_sf(data = shapes$urban, fill = ramp_blue[3], colour = NA) +
  geom_sf(data = study_plot, fill = NA, colour = map_colours$border, linewidth = 0.3) +
  geom_text(data = municipalities, aes(label_x, label_y, label = abbreviation),
            size = rules$label_size_pt / .pt, fontface = "bold", colour = ink$primary) +
  map_frame(shapes, "whole") +
  labs(title = "Study area",
       subtitle = sprintf(paste0("The %d study municipalities, in light blue, and the urban sector of each one, in a darker blue.\n",
                                 "In grey, the other municipalities of the Metropolitan Region."),
                          nrow(municipalities))) +
  theme_publication(8) +
  theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, colour = ink$axis, linewidth = 0.3))
study_area <- study_area +
  patchwork::inset_element(locator, left = 0.006, bottom = 0.79, right = 0.19, top = 0.994,
                           align_to = "panel")
write_figure(study_area, "map_study_area", figure_rules$width_double_mm,
             figure_rules$width_double_mm * (frame[["ymax"]] - frame[["ymin"]]) /
               (frame[["xmax"]] - frame[["xmin"]]) + 17,       # the title and two lines of subtitle
             png_dpi = figure_rules$png_dpi, pdf_device = pdf_figure_device(), folder = dir_figures)

message(sprintf(
  "%d maps of %d municipalities, each on %d areas: Output/Tables/map_catalogue.csv, map_values.csv; %d municipalities urban in whole (urban_sector_areas.csv)",
  nrow(catalogue), nrow(municipalities), length(areas), sum(sector_areas$urban_in_whole)
))
