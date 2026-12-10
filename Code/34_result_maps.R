# 34_result_maps.R
# Maps of the study municipalities for what the models use and for what they
# give: the days of each category of the compound exposure, and the deaths
# that each model attributes to those days. The reports show them with
# docs/_maps.html, like the maps of Code/19 and Code/22: the reader chooses
# the map with buttons.
#
# Inputs
#   Output/Tables/compound_frequency_by_municipality.csv   (script 13) the days of each
#       municipality in each category, for every pair of definitions
#   Output/Tables/burden_estimates.csv                     (script 31) the excess deaths of
#       the working definitions in each municipality, with the model of the plan
#   Output/Tables/selection_causes.csv                     (script 33) the exposure with the
#       best fit in each model, for every cause of death
#   Output/Tables/selection_causes_burden_by_municipality.csv   (script 33) the deaths that
#       each of those models attributes to it in each municipality
#   config/metropolitan_region.geojson, config/urban_sectors.geojson   polygons of the maps
# Outputs
#   Output/Tables/result_maps_catalogue.csv   what each map shows, its unit and its classes
#   Output/Tables/result_maps_values.csv      the value of every municipality on every map
#   Output/Figures/maps_categories.html       the maps of the days of each category
#   Output/Figures/maps_attributable.html     the maps of the attributable deaths
#
# Two exposures are mapped: the working definitions of the configuration
# (models: heatwave_main and ozone_cutoff_main) and the exposure with the best
# fit of script 33.
#
# Days. For each exposure, the days of a municipality that are heatwave days
# without high ozone (E10), high-ozone days without a heatwave (E01), days
# with both (E11), any of the three, every heatwave day (E10 + E11) and every
# high-ozone day (E01 + E11), as days per year and as a share of the
# warm-season days. The ozone cut-off is a percentile of each municipality,
# so the high-ozone days are about the same share of the days in all of them.
#
# Attributable deaths. For municipality m, category c and a model with odds
# ratio OR_c (burden_cells() and attributable_deaths() of Code/01_functions.R):
#   excess deaths         sum over the years of expected_mc x (OR_c - 1), with
#                         expected_mc the deaths expected on the days of the
#                         category at the rate of the days with neither exposure
#   attributable number   observed_mc x (OR_c - 1) / OR_c
#   per 100,000           1e5 x excess / inhabitants of the municipality summed
#                         over the study years (per inhabitants and year)
#   share of the deaths   100 x excess / deaths of the cause in the municipality
# Models:
#   plan     working definitions, case-crossover design of the plan, odds
#            ratios by age group: the burden of script 31, for its outcomes
#   ma, hu, other   the exposure with the best fit in the model of each study
#            and in the model of another type, one odds ratio per category for
#            all ages: script 33, for every cause it draws (an estimate and at
#            least scenarios: min_deaths_per_category deaths in every category)
#
# Every model gives one odds ratio per category for all the municipalities
# (the two-stage model, the mean of the municipalities). A map of attributable
# deaths therefore shows where the exposed days and the deaths of ordinary
# days are, not where the association is stronger. An odds ratio below one
# gives negative numbers: the maps of the deaths are painted orange above
# zero and blue below it.
#
# The script stops if the days of a category differ between the tables of
# scripts 13, 31 and 33, or if the municipalities do not add up to the total
# of script 31.

suppressPackageStartupMessages(library(sf))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
source(here::here("Code", "02_plot_style.R"))

map_rules <- get_param("maps")
figure_rules <- get_param("figures")
study_years <- get_param("study", "years")
n_years <- diff(study_years) + 1
lag_main <- get_param("models", "lag_main")
heatwave_main <- get_param("models", "heatwave_main")
ozone_flag_main <- paste0(get_param("air_pollution", "ozone_series_main"), "_",
                          get_param("air_pollution", "interpolation_method_main"), "_gt_p",
                          get_param("models", "ozone_cutoff_main"))
selection_rules <- get_param("selection")
deciding <- unlist(selection_rules$outcomes)[1]
covariates <- unlist(selection_rules$covariates)
causes <- names(get_param("mortality", "cause_groups"))
burden_outcomes <- unlist(get_param("burden", "outcomes"))
categories <- c("e10", "e01", "e11")
period_text <- sprintf("Warm seasons of %d to %d", study_years[1], study_years[2])
stopifnot(all(causes %in% names(cause_labels)), all(burden_outcomes %in% causes),
          deciding %in% burden_outcomes, identical(sort(names(category_labels)), sort(categories)))

# ---- 1. Municipalities, polygons and the two exposures ---------------------------

mapped <- read_map_municipalities(map_rules, get_param("interpolation", "crs_epsg"))
municipalities <- mapped$municipalities
codes <- municipalities$com

# The exposure with the best fit: the same in every row of the table of script 33.
# A fit that is not the model of a study has no model name: an empty text in the file
cause_fit <- fread(file.path(dir_tables, "selection_causes.csv"), encoding = "UTF-8")
cause_fit[model == "", model := NA_character_]
best_fit <- unique(cause_fit[, .(heatwave, ozone)])
stopifnot(nrow(best_fit) == 1, setequal(cause_fit$outcome, causes))
exposures <- list(working = list(heatwave = heatwave_main, ozone = ozone_flag_main),
                  chosen = list(heatwave = best_fit$heatwave, ozone = best_fit$ozone))
same_exposure <- identical(exposures$working, exposures$chosen)
exposure_ids <- if (same_exposure) "working" else names(exposures)

ozone_cutoff <- function(flag) {
  stopifnot(length(flag) == 1, grepl("_gt_p[0-9]+$", flag))
  as.integer(sub("^.*_gt_p([0-9]+)$", "\\1", flag))
}
# "P95, 2 days, ozone above P75"
exposure_short <- function(pair) {
  sprintf("%s, ozone above P%d", heatwave_label(pair$heatwave), ozone_cutoff(pair$ozone))
}
# The two definitions in a line of a map
exposure_line <- function(pair) {
  sprintf("Heatwave: %s. High ozone: above the %dth percentile of the municipality",
          heatwave_label(pair$heatwave), ozone_cutoff(pair$ozone))
}

# ---- 2. The days of each category --------------------------------------------------

frequency <- fread(file.path(dir_tables, "compound_frequency_by_municipality.csv"), encoding = "UTF-8")
days_of <- function(pair) {
  rows <- frequency[heatwave == pair$heatwave & ozone == pair$ozone][order(com)]
  stopifnot(nrow(rows) == nrow(municipalities), identical(rows$com, codes),
            all(rows$not_classified == 0), rows[, all(e00 + e10 + e01 + e11 == days)])
  rows[, .(com, days, e10, e01, e11, any = e10 + e01 + e11, hw = e10 + e11, oz = e01 + e11)]
}
day_counts <- lapply(exposures[exposure_ids], days_of)

# What is counted, in the order of the buttons: the three categories of the
# models, the three together, and each exposure whatever the other
day_kinds <- list(
  e11 = list(label = category_labels[["e11"]], title = "Days with a heatwave and high ozone",
             hue = "orange"),
  e10 = list(label = category_labels[["e10"]], title = "Heatwave days without high ozone",
             hue = "orange"),
  e01 = list(label = category_labels[["e01"]], title = "High-ozone days without a heatwave",
             hue = "blue"),
  any = list(label = "Any of the three", title = "Days with a heatwave, high ozone or both",
             hue = "orange"),
  hw = list(label = "All heatwave days", title = "Heatwave days, with or without high ozone",
            hue = "orange"),
  oz = list(label = "All high-ozone days", title = "High-ozone days, with or without a heatwave",
            hue = "blue")
)
day_measures <- list(
  days = list(label = "Days per year", title = "per year", unit = "Days per year", digits = 1),
  share = list(label = "% of the days", title = "as a share of the warm-season days",
               unit = "% of the warm-season days", digits = 1)
)
stopifnot(all(names(day_kinds) %in% names(day_counts[[1]])))

# A map is one value per study municipality. `keys` are the choices of the
# reader that show it: one option of each row of buttons, joined by "|". The
# heatwave days do not depend on the ozone cut-off, nor the high-ozone days on
# the heatwave definition: two exposures that share one show the same map.
maps <- new_map_collection(codes)
days_map <- function(kind, pair) {
  switch(kind, hw = paste("days", pair$heatwave, sep = "__"),
         oz = paste("days", pair$ozone, sep = "__"),
         paste("days", pair$heatwave, pair$ozone, kind, sep = "__"))
}
for (kind in names(day_kinds)) for (measure in names(day_measures)) {
  map_ids <- vapply(exposure_ids, function(id) days_map(kind, exposures[[id]]), "")
  for (map_id in unique(map_ids)) {
    shown_by <- exposure_ids[map_ids == map_id]
    pair <- exposures[[shown_by[1]]]
    counts <- day_counts[[shown_by[1]]]
    value <- if (measure == "days") counts[[kind]] / n_years else 100 * counts[[kind]] / counts$days
    definition <- switch(
      kind,
      hw = sprintf("Heatwave: %s", heatwave_label(pair$heatwave)),
      oz = sprintf(paste("High ozone: above the %dth percentile of the municipality,",
                         "so about the same share of the days in each"), ozone_cutoff(pair$ozone)),
      exposure_line(pair)
    )
    maps$add(paste(map_id, measure, sep = "__"), "categories",
             paste(shown_by, kind, measure, sep = "|"),
             sprintf("%s, %s", day_kinds[[kind]]$title, day_measures[[measure]]$title),
             c(definition, period_text), day_measures[[measure]]$unit,
             day_measures[[measure]]$digits, day_kinds[[kind]]$hue,
             data.table(com = counts$com, value = value))
  }
}

# ---- 3. The deaths each model attributes to those days -------------------------------

# Working definitions, model of the plan: the burden of script 31 with its odds
# ratios by age group, at the lag of the models
burden_31 <- fread(file.path(dir_tables, "burden_estimates.csv"), encoding = "UTF-8")[
  lag == lag_main & or_source == "age-specific"]
plan_burden <- burden_31[level == "municipality"]
stopifnot(setequal(plan_burden$outcome, burden_outcomes),
          nrow(plan_burden) == length(burden_outcomes) * nrow(municipalities) * (length(categories) + 1),
          anyDuplicated(plan_burden[, .(outcome, com, category)]) == 0)
# The municipalities add up to the total of script 31
plan_added <- merge(plan_burden[, .(excess = sum(excess), attributable = sum(attributable),
                                    exposure_days = sum(exposure_days)), by = .(outcome, category)],
                    burden_31[level == "total", .(outcome, category, excess_total = excess,
                                                  attributable_total = attributable,
                                                  exposure_days_total = exposure_days)],
                    by = c("outcome", "category"))
stopifnot(nrow(plan_added) == length(burden_outcomes) * (length(categories) + 1),
          plan_added[, all(exposure_days == exposure_days_total)],
          plan_added[, max(abs(excess - excess_total) / pmax(1, abs(excess_total)))] < 1e-8,
          plan_added[, max(abs(attributable - attributable_total) / pmax(1, abs(attributable_total)))] < 1e-8)

# Exposure with the best fit: the model of each study and the model of another
# type (script 33), for the causes that script draws
model_burden <- fread(file.path(dir_tables, "selection_causes_burden_by_municipality.csv"),
                      encoding = "UTF-8")
model_burden[model == "", model := NA_character_]
model_burden <- model_burden[!is.na(model)]
model_order <- c("ma", "hu", "other")
model_table <- unique(cause_fit[!is.na(model), .(model, design, adjustment)])
model_table <- model_table[order(match(model, model_order))]
drawn <- cause_fit[!is.na(model) & estimable == TRUE & enough_deaths == TRUE, .(outcome, model)]
drawn <- drawn[order(match(model, model_order), match(outcome, causes))]
design_text <- c(case_crossover = "Case-crossover design", two_stage = "Two-stage time series",
                 case_time_series = "Case time series")
study_text <- c(ma = "Ma and others; the plan", hu = "Hu and others", other = "a model of another type")
covariate_names <- c(hum = "humidity", pm25 = "PM2.5", no2 = "nitrogen dioxide")
stopifnot(identical(model_table$model, model_order), all(model_table$design %in% names(design_text)),
          all(covariates %in% names(covariate_names)), nrow(drawn) > 0,
          all(model_table$adjustment %in% c("none", paste(covariates, collapse = "_"))))
in_words <- function(x) {
  if (length(x) == 1) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}
model_line <- function(model_id) {
  entry <- model_table[model == model_id]
  with_covariates <- if (entry$adjustment == "none") "without covariates" else
    paste("with", in_words(covariate_names[covariates]))
  sprintf("%s %s (%s)", design_text[[entry$design]], with_covariates, study_text[[model_id]])
}
plan_line <- "Case-crossover design of the plan, odds ratios by age group"

# The days of the two tables are those of the maps of part 2
same_days <- function(burden, counts) {
  long <- melt(counts[, c("com", categories), with = FALSE], id.vars = "com",
               variable.name = "category", value.name = "days_13", variable.factor = FALSE)
  both <- merge(unique(burden[category %in% categories, .(com, category, exposure_days)]), long,
                by = c("com", "category"))
  nrow(both) == nrow(long) && all(both$exposure_days == both$days_13)
}
stopifnot(same_days(plan_burden, day_counts$working),
          same_days(model_burden, day_counts[[exposure_ids[length(exposure_ids)]]]))

death_measures <- list(
  rate = list(label = "Excess deaths per 100,000 inhabitants", column = "excess_per_100k",
              title = "Excess deaths per 100,000 inhabitants and year",
              unit = "Deaths per 100,000 inhabitants and year", digits = 2, missing = ""),
  excess = list(label = "Excess deaths", column = "excess",
                title = sprintf("Excess deaths, %d to %d", study_years[1], study_years[2]),
                unit = "Deaths", digits = 1, missing = ""),
  share = list(label = "% of the deaths of the cause", column = "excess_pct_of_deaths",
               title = "Excess deaths as a share of the deaths of the cause",
               unit = "% of the deaths of the cause", digits = 2, missing = "No deaths of the cause"),
  attributable = list(label = "Attributable number", column = "attributable",
                      title = sprintf("Attributable number of deaths, %d to %d", study_years[1],
                                      study_years[2]),
                      unit = "Deaths", digits = 1, missing = "")
)
death_categories <- list(
  any = list(label = "The three together", title = "the three categories together"),
  e10 = list(label = category_labels[["e10"]], title = "heatwave only"),
  e01 = list(label = category_labels[["e01"]], title = "high ozone only"),
  e11 = list(label = category_labels[["e11"]], title = "heatwave and high ozone")
)
# The maps of one model and cause: every category and measure
add_death_maps <- function(option, cause, rows, model_text, pair) {
  stopifnot(nrow(rows) == nrow(municipalities) * length(death_categories),
            setequal(rows$category, names(death_categories)))
  for (category_id in names(death_categories)) for (measure in names(death_measures)) {
    shown <- death_measures[[measure]]
    by_municipality <- rows[category == category_id][order(com), .(com, value = get(shown$column))]
    by_municipality[!is.finite(value), value := NA_real_]
    maps$add(paste("deaths", option, cause, category_id, measure, sep = "__"), "attributable",
             paste(option, cause, category_id, measure, sep = "|"),
             sprintf("%s: %s", shown$title, death_categories[[category_id]]$title),
             c(sprintf("%s mortality. %s", cause_labels[[cause]], model_text),
               sprintf("%s. %s, lag %d", exposure_line(pair), period_text, lag_main)),
             shown$unit, shown$digits, "signed", by_municipality,
             missing_label = if (anyNA(by_municipality$value)) shown$missing else "")
  }
}
for (cause in burden_outcomes) {
  add_death_maps("plan", cause, plan_burden[outcome == cause], plan_line, exposures$working)
}
for (i in seq_len(nrow(drawn))) {
  add_death_maps(drawn$model[i], drawn$outcome[i],
                 model_burden[outcome == drawn$outcome[i] & model == drawn$model[i]],
                 model_line(drawn$model[i]), exposures$chosen)
}

# ---- 4. Classes of every map, and the pictures -----------------------------------------

# classify_maps() of Code/02_plot_style.R: the classes and the colours of each
# map, computed here so that the report only paints them
family_order <- c("categories", "attributable")
tables <- classify_maps(maps$collected(), municipalities, map_rules$classes_of_single_values,
                        map_rules$classes_target, family_order)
fwrite(tables$catalogue, file.path(dir_tables, "result_maps_catalogue.csv"))
fwrite(tables$values, file.path(dir_tables, "result_maps_values.csv"))

# One picture for each area a map can be limited to: the urban sectors and the
# whole municipalities (maps$areas of config/config.yml)
map_areas <- unlist(map_rules$areas)
pictures <- map_pictures(mapped$shapes, municipalities, figure_rules$width_double_mm,
                         map_rules$label_size_pt, map_areas)

# ---- 5. One file per group of maps ----------------------------------------------------

# write_map_explorer() of Code/02_plot_style.R. Every option of a row of
# buttons shows at least one map: a cause or a model without one is not offered
exposure_options <- if (same_exposure) {
  c(working = sprintf("Working definitions and best fit: %s", exposure_short(exposures$working)))
} else {
  c(working = sprintf("Working definitions: %s", exposure_short(exposures$working)),
    chosen = sprintf("Best fit: %s", exposure_short(exposures$chosen)))
}
n_day_maps <- write_map_explorer(
  file.path(dir_figures, "maps_categories.html"), "categories",
  dimensions = list(
    list(id = "exposure", label = "Exposure", options = map_options(exposure_options)),
    list(id = "days", label = "Days counted",
         options = map_options(vapply(day_kinds, `[[`, "", "label"))),
    list(id = "measure", label = "Shown",
         options = map_options(vapply(day_measures, `[[`, "", "label")))
  ),
  default = c("working", "e11", "days"),
  tables, pictures, map_areas, map_rules$default_area, municipalities, figure_rules$png_dpi
)

model_options <- c(plan = "Working definitions: model of the plan",
                   setNames(sprintf("Best fit: %s", tolower(design_text[model_table$design])),
                            model_table$model))
offered_models <- c("plan", intersect(model_order, drawn$model))
offered_causes <- causes[causes %in% c(burden_outcomes, drawn$outcome)]
n_death_maps <- write_map_explorer(
  file.path(dir_figures, "maps_attributable.html"), "attributable",
  dimensions = list(
    list(id = "model", label = "Exposure and model", options = map_options(model_options[offered_models])),
    list(id = "cause", label = "Cause of death", options = map_options(cause_labels[offered_causes])),
    list(id = "category", label = "Days",
         options = map_options(vapply(death_categories, `[[`, "", "label"))),
    list(id = "measure", label = "Shown",
         options = map_options(vapply(death_measures, `[[`, "", "label")))
  ),
  default = c("plan", deciding, "any", "rate"),
  tables, pictures, map_areas, map_rules$default_area, municipalities, figure_rules$png_dpi
)

stopifnot(n_day_maps + n_death_maps == nrow(tables$catalogue))
message(sprintf(
  "maps_categories.html: %d maps of the days; maps_attributable.html: %d maps of the deaths (%d models and causes)",
  n_day_maps, n_death_maps, length(burden_outcomes) + nrow(drawn)
))
