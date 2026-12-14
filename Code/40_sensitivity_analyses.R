# 40_sensitivity_analyses.R
# Sensitivity analyses of the compound model (headline definitions), for
# every cause of death.
#
# Inputs
#   Data/Derived/case_crossover.csv, exposure_lagged.csv   (script 21)
#   Data/Derived/exposure_2009_2020.csv                    (script 13)
#   Data/Derived/exposure_air_pollution_all.csv            (script 11)
#   Data/Derived/exposure_temperature_alternative.csv      (script 10)
#   Output/Tables/models_grid.csv, models_main_or.csv,
#     models_main_interaction.csv                          (script 30), as checks
#   Output/Tables/burden_estimates.csv                     (script 31), as a check
#   Output/Tables/mortality_deficit_days.csv               (script 22), the days with few records
#   Output/Tables/selection_exposures.csv                  (script 33), the exposure chosen
#   Output/Tables/selection_burden.csv, selection_scenario_causes.csv,
#     selection_scenario_causes_burden.csv                 (script 33), as checks
# Outputs
#   Output/Tables/sensitivity_adjustment_or.csv            odds ratios by adjustment
#   Output/Tables/sensitivity_adjustment_interaction.csv   REOI, AP, S by adjustment
#   Output/Tables/sensitivity_adjustment_burden.csv        attributable deaths by adjustment
#   Output/Tables/sensitivity_reference_or.csv             three ozone levels
#   Output/Tables/sensitivity_reference_interaction.csv
#   Output/Tables/sensitivity_ozone_series.csv             alternative ozone series
#   Output/Tables/sensitivity_temperature_series.csv       alternative temperature series
#   Output/Tables/sensitivity_flagged_days.csv             without the days with few records
#   Output/Tables/sensitivity_period.csv                   without the months of the pandemic
#   Output/Tables/sensitivity_chosen_adjustment_or.csv     analyses 1, 3 and 4 for the exposure
#   Output/Tables/sensitivity_chosen_adjustment_interaction.csv   chosen in deliverable 3
#   Output/Tables/sensitivity_chosen_adjustment_burden.csv
#   Output/Tables/sensitivity_chosen_ozone_series.csv
#   Output/Tables/sensitivity_chosen_temperature_series.csv
#
# 1. Multi-pollutant adjustment. The compound model is refitted with PM2.5,
#    nitrogen dioxide and relative humidity as continuous covariates at the
#    same lag as the exposure, one at a time and together, and (not in the
#    plan) with the temperature of the same day. Every variant uses the same
#    deaths: those whose referent days have all the covariates.
#    The burden of script 31 is computed again with the odds ratios of each
#    variant, one per category for all ages, on the same days and deaths:
#      excess        (deaths on E00 days / E00 days) x (OR - 1) x days in the category
#      attributable  deaths observed on the days of the category x (OR - 1) / OR
#    The days and the observed and expected deaths are those of every
#    warm-season day of the study, whether or not its covariates are known;
#    the script stops if they differ from those of script 31.
# 2. Reference category. Three ozone levels (low, medium, high) instead of two,
#    so that the reference is "no heatwave and low ozone" as worded in the plan.
# 3. Ozone series. The same model with each ozone series of the exposure
#    dataset and with the version "all" of the delivered series.
# 4. Temperature series. The same model with the heatwave indicators computed
#    from each temperature series of the configuration: the main one, which
#    is that of the exposure dataset, and the other one. Every heatwave
#    definition, with the headline ozone flag.
# 5. Days with few death records. Deliverable 2 flags the days whose deaths
#    are far below those of the days around them: records are missing on
#    them. The model is fitted again without the strata (municipality and day
#    of death, with its referent days) that hold one of those days as day of
#    death or as referent day.
# 6. Study period. The model on the deaths before the pandemic: the strata of
#    the warm-season months from sensitivity: pandemic_start on are left out.
#
# One element changes at a time; everything else is the headline model of
# script 30, built with the same functions (Code/01_functions.R).
#
# Every cause of death. Each analysis is fitted for every cause group of
# sensitivity: outcomes. A cause with few deaths can have a category of the
# exposure without deaths on the day of death, which has no odds ratio, or so
# few that the fit fails: the row of that fit is kept, marked as not estimable
# (column estimable), with the deaths of each category (try_compound() and
# compound_wide() of Code/01_functions.R). The column enough_deaths says
# whether every exposed category has at least scenarios:
# min_deaths_per_category deaths: the reports draw only those fits.
#
# The exposure chosen in deliverable 3. Script 33 chooses, among the scenarios
# of the compound exposure, the one with the best fit for its first outcome.
# Analyses 1, 3 and 4 are repeated with that heatwave definition and that
# ozone cut-off in place of the working ones, and written to the tables
# sensitivity_chosen_*; analyses 5 and 6 are fitted for both exposures and
# name each in the column `definition` (working, chosen). Analysis 2 is not
# repeated: it already holds the two cut-offs. The script stops if the days
# and the deaths of the chosen exposure differ from those of script 33, or
# its fits from those of the definition grid and of the headline models of
# script 30.

suppressPackageStartupMessages(library(survival))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

conf_level <- get_param("models", "conf_level")
lags <- unlist(get_param("design", "lags_days"))
outcomes <- unlist(get_param("sensitivity", "outcomes"))
heatwave_main <- get_param("models", "heatwave_main")
series_main <- get_param("air_pollution", "ozone_series_main")
method_main <- get_param("air_pollution", "interpolation_method_main")
cutoff_main <- get_param("models", "ozone_cutoff_main")
cutoffs <- unlist(get_param("air_pollution", "ozone_percentile_cutoffs"))
ozone_flag_main <- paste0(series_main, "_", method_main, "_gt_p", cutoff_main)
age_labels <- unlist(get_param("mortality", "age_labels"))
increments <- get_param("sensitivity", "adjustment_increments")
adjust_for_temperature <- get_param("sensitivity", "adjust_for_temperature")
low_cutoff <- get_param("sensitivity", "low_ozone_cutoff")
temperature <- get_param("temperature_response")
min_deaths <- get_param("scenarios", "min_deaths_per_category")
stopifnot(identical(temperature$scale, "local_percentile"), low_cutoff < cutoff_main,
          low_cutoff %in% cutoffs, anyDuplicated(outcomes) == 0,
          all(outcomes %in% names(get_param("mortality", "cause_groups"))), min_deaths >= 1)
pandemic_start <- as.Date(get_param("sensitivity", "pandemic_start"))
lag_main <- get_param("models", "lag_main")

# The exposure chosen in deliverable 3: the scenario with the best fit for the
# first outcome of the choice (script 33), on the working ozone series
deciding <- unlist(get_param("selection", "outcomes"))[1]
chosen <- fread(file.path(dir_tables, "selection_exposures.csv"), encoding = "UTF-8")[
  outcome == deciding & best == TRUE]
stopifnot(nrow(chosen) == 1, deciding %in% outcomes, !is.na(pandemic_start))
heatwave_chosen <- chosen$heatwave
ozone_flag_chosen <- chosen$ozone
cutoff_chosen <- as.integer(sub("^.*_gt_p", "", ozone_flag_chosen))
stopifnot(cutoff_chosen %in% cutoffs,
          ozone_flag_chosen == paste0(series_main, "_", method_main, "_gt_p", cutoff_chosen))
definitions <- list(
  working = list(heatwave = heatwave_main, ozone = ozone_flag_main),
  chosen = list(heatwave = heatwave_chosen, ozone = ozone_flag_chosen)
)

cc <- fread(derived_path("case_crossover.csv"), encoding = "UTF-8")
cc[, `:=`(date = as.Date(date), case_date = as.Date(case_date))]
lagged <- fread(derived_path("exposure_lagged.csv"), encoding = "UTF-8")
lagged[, date := as.Date(date)]
exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8")
exposure[, date := as.Date(date)]
warm_study <- exposure[in_study_period == TRUE & warm_season == TRUE]

# Temperature of each lagged day as a percentile of the warm-season days of
# its municipality
temperature_reference <- warm_study[, .(com, value = get(temperature$variable))]
for (lag in lags) {
  lagged[, (paste0("tpct_lag", lag)) := local_percentile(
    get(paste0(temperature$variable, "_lag", lag)), com, temperature_reference
  )]
}

model_data <- lapply(setNames(outcomes, outcomes), function(outcome) {
  prepare_model_data(cc, lagged, outcome, "all", age_labels)
})

# Category of the compound exposure of every warm-season day of the study, by
# lag, and the deaths of each day: the cells of the burden (as in script 31)
categories <- c("e10", "e01", "e11")
study_days <- warm_study[, .(com, date, year)]
flag_columns <- unique(c(heatwave_main, ozone_flag_main, heatwave_chosen, ozone_flag_chosen))
day_flags <- merge(study_days,
                   lagged_exposure(exposure[, c("com", "date", flag_columns), with = FALSE],
                                   flag_columns, lags),
                   by = c("com", "date"))
setorder(day_flags, com, date)
stopifnot(nrow(day_flags) == nrow(study_days))
day_category <- function(lag, heatwave = heatwave_main, ozone_flag = ozone_flag_main) {
  tolower(as.character(compound_category(day_flags[[paste0(heatwave, "_lag", lag)]],
                                         day_flags[[paste0(ozone_flag, "_lag", lag)]])))
}
daily_deaths <- lapply(setNames(outcomes, outcomes), function(outcome) {
  case_rows <- cc[select_case_rows(cc, outcome, "all", age_labels) & case == 1]
  x <- merge(day_flags[, .(com, date, year)],
             case_rows[, .(deaths = .N), by = .(com, date = case_date)],
             by = c("com", "date"), all.x = TRUE)
  x[is.na(deaths), deaths := 0L]
  setorder(x, com, date)
  stopifnot(sum(x$deaths) == nrow(case_rows),              # every death falls on a study day
            identical(x$com, day_flags$com), all(x$date == day_flags$date))
  x
})

# ---- 1. Multi-pollutant adjustment -------------------------------------------

covariates <- names(increments)
adjustments <- list("none" = character(0))
for (v in covariates) adjustments[[v]] <- v
adjustments[[paste(covariates, collapse = " + ")]] <- covariates
if (adjust_for_temperature) {
  adjustments[["temperature"]] <- "temperature"
  adjustments[[paste(c(covariates, "temperature"), collapse = " + ")]] <- c(covariates, "temperature")
}
spline_at <- function(percentiles) {
  spline_basis(percentiles, temperature$spline_knots, temperature$spline_boundary, "temp_s")
}
# The rows of a model that is not estimable: the same columns, without estimates
empty_or <- data.table(term = categories, log_or = NA_real_, se = NA_real_, or = NA_real_,
                       or_low = NA_real_, or_high = NA_real_, p_value = NA_real_)
empty_interaction <- data.table(measure = c("REOI", "AP", "S", "multiplicative ratio"),
                                estimate = NA_real_, low = NA_real_, high = NA_real_,
                                null_value = c(0, 0, 1, 1))

run_adjustment <- function(outcome, lag, heatwave = heatwave_main, ozone_flag = ozone_flag_main) {
  d <- attach_compound_exposure(model_data[[outcome]], lagged, heatwave, ozone_flag, lag)
  for (v in covariates) {
    d[, (v) := lagged[[paste0(v, "_", method_main, "_lag", lag)]][exposure_row] / increments[[v]]]
  }
  basis <- spline_at(lagged[[paste0("tpct_lag", lag)]][d$exposure_row])
  temperature_terms <- colnames(basis)
  d[, (temperature_terms) := as.data.table(basis)]
  # The same deaths in every variant: strata complete in all the covariates
  complete <- stats::complete.cases(d[, c(covariates, temperature_terms), with = FALSE])
  keep <- d[, .(ok = all(complete[.I])), by = stratum][ok == TRUE, stratum]
  deaths_before <- d[case == 1, sum(n_deaths)]
  d <- d[stratum %in% keep]
  counts <- category_deaths(d)
  label <- cbind(data.table(outcome = outcome, lag = lag, deaths = counts$deaths,
                            deaths_dropped = deaths_before - counts$deaths),
                 counts[, !"deaths"], compound_flags(counts, min_deaths))
  # Days, observed and expected deaths of each category, the same for every variant
  cells <- burden_cells(cbind(daily_deaths[[outcome]], category = day_category(lag, heatwave, ozone_flag)))
  deaths_total <- sum(daily_deaths[[outcome]]$deaths)
  or_rows <- list()
  interaction_rows <- list()
  burden_rows <- list()
  for (name in names(adjustments)) {
    keys <- adjustments[[name]]
    terms <- c(setdiff(keys, "temperature"), if ("temperature" %in% keys) temperature_terms)
    fitted <- try_compound(d, conf_level, min_deaths, adjust = terms)
    this <- copy(label)[, estimable := fitted$flags$estimable]
    if (!fitted$flags$estimable) {
      or_rows[[name]] <- cbind(this, adjustment = name, empty_or, fit_warnings = fitted$fit_warnings)
      interaction_rows[[name]] <- cbind(this, adjustment = name, empty_interaction,
                                        fit_warnings = fitted$fit_warnings)
      burden <- model_burden(cells, NULL, NULL, conf_level)
    } else {
      result <- fitted$result
      stopifnot(result$fit$n_deaths == label$deaths)
      or <- result$or[!term %in% temperature_terms]
      if ("temperature" %in% keys) {
        # Odds ratio of a day at each contrast percentile against the reference
        weights <- sweep(spline_at(temperature$contrasts), 2, spline_at(temperature$reference)[1, ])
        contrast <- combine_coefficients(result$fit, weights, conf_level)
        contrast[, `:=`(term = paste0("temperature_p", temperature$contrasts),
                        p_value = 2 * stats::pnorm(-abs(log_or / se)))]
        or <- rbind(or, contrast, use.names = TRUE)
      }
      or_rows[[name]] <- cbind(this, adjustment = name, or, fit_warnings = fitted$fit_warnings)
      interaction_rows[[name]] <- cbind(this, adjustment = name, result$interaction,
                                        fit_warnings = fitted$fit_warnings)
      burden <- model_burden(cells, stats::coef(result$fit), stats::vcov(result$fit), conf_level)
    }
    burden[, `:=`(deaths_total = deaths_total,
                  excess_pct_of_deaths = 100 * excess / deaths_total,
                  attributable_pct_of_deaths = 100 * attributable / deaths_total)]
    burden_rows[[name]] <- cbind(this, adjustment = name, burden, fit_warnings = fitted$fit_warnings)
  }
  list(or = rbindlist(or_rows), interaction = rbindlist(interaction_rows),
       burden = rbindlist(burden_rows))
}
jobs <- CJ(outcome = outcomes, lag = lags, sorted = FALSE)
adjusted <- run_parallel(seq_len(nrow(jobs)), function(i) run_adjustment(jobs$outcome[i], jobs$lag[i]),
                         "Adjustment")
adjustment_or <- rbindlist(lapply(adjusted, `[[`, "or"))
increment_of <- function(term) {
  vapply(term, function(x) if (x %in% covariates) as.numeric(increments[[x]]) else NA_real_, numeric(1))
}
adjustment_or[, increment := increment_of(term)]
fwrite(adjustment_or, file.path(dir_tables, "sensitivity_adjustment_or.csv"))
fwrite(rbindlist(lapply(adjusted, `[[`, "interaction")),
       file.path(dir_tables, "sensitivity_adjustment_interaction.csv"))
adjustment_burden <- rbindlist(lapply(adjusted, `[[`, "burden"))
# The same days, observed and expected deaths as the burden of script 31, for
# the outcomes that both scripts cover
reference_burden <- fread(file.path(dir_tables, "burden_estimates.csv"), encoding = "UTF-8")[
  or_source == "all ages" & level == "total" & outcome %in% outcomes]
same_cells <- merge(adjustment_burden[adjustment == "none"], reference_burden,
                    by = c("outcome", "lag", "category"), suffixes = c("", "_31"))
stopifnot(nrow(same_cells) == nrow(reference_burden), nrow(same_cells) > 0,
          all(same_cells$exposure_days == same_cells$exposure_days_31),
          all(same_cells$observed == same_cells$observed_31),
          all(same_cells$deaths_total == same_cells$deaths_total_31),
          max(abs(same_cells$expected - same_cells$expected_31)) < 1e-6)
fwrite(adjustment_burden, file.path(dir_tables, "sensitivity_adjustment_burden.csv"))

# The same adjustments for the exposure chosen in deliverable 3
adjusted_chosen <- run_parallel(seq_len(nrow(jobs)), function(i) {
  run_adjustment(jobs$outcome[i], jobs$lag[i], heatwave_chosen, ozone_flag_chosen)
}, "Adjustment, exposure chosen")
of_chosen <- function(table) cbind(heatwave = heatwave_chosen, ozone = ozone_flag_chosen, table)
chosen_adjustment_or <- rbindlist(lapply(adjusted_chosen, `[[`, "or"))
chosen_adjustment_or[, increment := increment_of(term)]
chosen_adjustment_burden <- rbindlist(lapply(adjusted_chosen, `[[`, "burden"))
# The same days, observed and expected deaths as script 33 gives the scenario,
# at the lag of the choice: for the outcomes of the choice, and for every
# cause of death that script 33 fits
same_cells_as <- function(selection_cells) {
  same <- merge(chosen_adjustment_burden[adjustment == "none" & lag == lag_main], selection_cells,
                by = c("outcome", "category"), suffixes = c("", "_33"))
  stopifnot(nrow(same) == nrow(selection_cells), nrow(same) > 0,
            all(same$exposure_days == same$exposure_days_33), all(same$observed == same$observed_33),
            all(same$deaths_total == same$deaths_total_33), max(abs(same$expected - same$expected_33)) < 1e-6)
  invisible(TRUE)
}
cells_of_script_33 <- function(file) {
  fread(file.path(dir_tables, file), encoding = "UTF-8")[
    design == "case_crossover" & adjustment == "none" & heatwave == heatwave_chosen &
      ozone == ozone_flag_chosen & outcome %in% outcomes,
    .(outcome, category, exposure_days, observed, expected, deaths_total)]
}
same_cells_as(cells_of_script_33("selection_burden.csv"))
same_cells_as(cells_of_script_33("selection_scenario_causes_burden.csv"))
fwrite(of_chosen(chosen_adjustment_or), file.path(dir_tables, "sensitivity_chosen_adjustment_or.csv"))
fwrite(of_chosen(rbindlist(lapply(adjusted_chosen, `[[`, "interaction"))),
       file.path(dir_tables, "sensitivity_chosen_adjustment_interaction.csv"))
fwrite(of_chosen(chosen_adjustment_burden),
       file.path(dir_tables, "sensitivity_chosen_adjustment_burden.csv"))

# ---- 2. Reference category: three ozone levels --------------------------------

high_flag <- ozone_flag_main
low_flag <- paste0(series_main, "_", method_main, "_gt_p", low_cutoff)
level_terms <- c("h0_medium", "h0_high", "h1_low", "h1_medium", "h1_high")
contrasts <- c("high", "medium")

run_reference <- function(outcome, lag) {
  d <- copy(model_data[[outcome]])
  d[, hw := lagged[[paste0(heatwave_main, "_lag", lag)]][exposure_row]]
  d[, above_high := lagged[[paste0(high_flag, "_lag", lag)]][exposure_row]]
  d[, above_low := lagged[[paste0(low_flag, "_lag", lag)]][exposure_row]]
  complete <- d[, .(ok = !anyNA(hw) && !anyNA(above_high) && !anyNA(above_low)),
                by = stratum][ok == TRUE, stratum]
  d <- d[stratum %in% complete]
  stopifnot(d[, all(above_low >= above_high)])
  d[, level := fifelse(above_high == 1, "high", fifelse(above_low == 1, "medium", "low"))]
  for (term in level_terms) {
    parts <- strsplit(term, "_", fixed = TRUE)[[1]]
    d[, (term) := as.integer(hw == as.integer(sub("h", "", parts[1])) & level == parts[2])]
  }
  # Deaths of the six combinations of heatwave and ozone level, those without deaths included
  counts <- merge(CJ(hw = 0:1, level = c("low", "medium", "high")),
                  d[case == 1, .(deaths = sum(n_deaths)), by = .(hw, level)],
                  by = c("hw", "level"), all.x = TRUE)
  counts[is.na(deaths), deaths := 0]
  reference_deaths <- counts[hw == 0 & level == "low", deaths]
  exposed_deaths <- counts[!(hw == 0 & level == "low"), deaths]
  label <- data.table(outcome = outcome, lag = lag, deaths_total = d[case == 1, sum(n_deaths)],
                      deaths_reference = reference_deaths,
                      estimable = all(counts$deaths > 0),
                      enough_deaths = all(exposed_deaths >= min_deaths))
  cells <- data.table(term = level_terms)
  cells[, c("heatwave", "ozone_level") := tstrsplit(sub("^h", "", term), "_", fixed = TRUE)]
  cells <- merge(cells, counts[, .(heatwave = as.character(hw), ozone_level = level, deaths)],
                 by = c("heatwave", "ozone_level"))
  not_estimable <- function(why) {
    label[, `:=`(estimable = FALSE, fit_warnings = why)]
    or <- merge(cells, cbind(term = level_terms, empty_or[rep(1, length(level_terms)), !"term"]),
                by = "term", sort = FALSE)
    setcolorder(or, c("heatwave", "ozone_level", "term"))
    setcolorder(or, c(setdiff(names(or), "deaths"), "deaths"))
    measures <- rbindlist(lapply(contrasts, function(level_value) {
      cbind(contrast = paste(level_value, "against low ozone"),
            empty_interaction[measure != "multiplicative ratio"])
    }))
    list(or = cbind(label, or), interaction = cbind(label, measures))
  }
  if (!label$estimable) return(not_estimable("not estimable: a combination without deaths"))
  logged <- tryCatch(with_warnings(fit_conditional_logit(d, level_terms)),
                     error = function(e) conditionMessage(e))
  if (is.character(logged)) return(not_estimable(paste("not estimable:", logged)))
  fit <- logged$value
  or <- odds_ratios(fit, conf_level)
  if (!all(is.finite(unlist(or[, .(log_or, se)])))) {
    return(not_estimable("not estimable: estimates that are not finite"))
  }
  or[, c("heatwave", "ozone_level") := tstrsplit(sub("^h", "", term), "_", fixed = TRUE)]
  or <- merge(or, counts[, .(heatwave = as.character(hw), ozone_level = level, deaths)],
              by = c("heatwave", "ozone_level"))
  measures <- rbindlist(lapply(contrasts, function(level_value) {
    use <- c("h1_low", paste0("h0_", level_value), paste0("h1_", level_value))
    cbind(contrast = paste(level_value, "against low ozone"),
          additive_interaction(coef(fit)[use], vcov(fit)[use, use], conf_level))
  }))
  stopifnot(fit$n_deaths == label$deaths_total)
  label[, fit_warnings := paste(unique(logged$warnings), collapse = " | ")]
  list(or = cbind(label, or), interaction = cbind(label, measures))
}
reference <- run_parallel(seq_len(nrow(jobs)), function(i) run_reference(jobs$outcome[i], jobs$lag[i]),
                          "Reference category")
fwrite(rbindlist(lapply(reference, `[[`, "or"), use.names = TRUE),
       file.path(dir_tables, "sensitivity_reference_or.csv"))
fwrite(rbindlist(lapply(reference, `[[`, "interaction"), use.names = TRUE),
       file.path(dir_tables, "sensitivity_reference_interaction.csv"))

# ---- 3. Ozone series ----------------------------------------------------------

# Flag of the days above a percentile of the warm-season days of the study
# years in each municipality: the rule of script 13.
flag_above <- function(table, series, percentile) {
  cut <- table[in_study_period == TRUE & warm_season == TRUE & !is.na(get(series)),
               .(cut = stats::quantile(get(series), percentile / 100, type = 7, names = FALSE)),
               by = com]
  as.integer(table[[series]] > cut$cut[match(table$com, cut$com)])
}
# The rule reproduces the flags of the exposure dataset, at the working cut-off
# and at that of the exposure chosen
series_cutoffs <- unique(c(cutoff_main, cutoff_chosen))
for (series in c(paste0(series_main, "_idw"), paste0(series_main, "_ok"))) {
  for (cutoff in series_cutoffs) {
    stopifnot(identical(flag_above(exposure, series, cutoff),
                        exposure[[paste0(series, "_gt_p", cutoff)]]))
  }
}

# Version "all" of the delivered series, flagged and lagged in the same way
version_all <- fread(derived_path("exposure_air_pollution_all.csv"), encoding = "UTF-8",
                     select = c("com", "date", "o3_idw", "o3_ok"))
version_all[, date := as.Date(date)]
setnames(version_all, c("o3_idw", "o3_ok"), c("o3all_idw", "o3all_ok"))
version_all <- merge(version_all, exposure[, .(com, date, in_study_period, warm_season)],
                     by = c("com", "date"))
stopifnot(nrow(version_all) == nrow(exposure))
all_flags <- character(0)
for (series in c("o3all_idw", "o3all_ok")) {
  for (cutoff in series_cutoffs) {
    flag <- paste0(series, "_gt_p", cutoff)
    version_all[, (flag) := flag_above(version_all, series, cutoff)]
    all_flags <- c(all_flags, flag)
  }
}
all_lagged <- lagged_exposure(version_all[, c("com", "date", all_flags), with = FALSE], all_flags, lags)
lagged <- merge(lagged, all_lagged, by = c("com", "date"), all.x = TRUE, sort = FALSE)
# The merge keeps the rows; the positions stored in the model datasets must
# still point at the same municipality-day
model_data <- lapply(setNames(outcomes, outcomes), function(outcome) {
  prepare_model_data(cc, lagged, outcome, "all", age_labels)
})

series_labels <- c(
  o3_idw = "Delivered, operational period, IDW", o3_ok = "Delivered, operational period, kriging",
  o3all_idw = "Delivered, all values, IDW", o3all_ok = "Delivered, all values, kriging",
  o3obs_idw = "Rebuilt 24-hour mean, IDW", o3obs_ok = "Rebuilt 24-hour mean, kriging",
  o3mda8_idw = "Rebuilt MDA8, IDW", o3mda8_ok = "Rebuilt MDA8, kriging"
)
series_jobs <- CJ(outcome = outcomes, series = names(series_labels), lag = lags, sorted = FALSE)
# The compound model with every ozone series, for a heatwave definition and a cut-off
fit_ozone_series <- function(heatwave, cutoff, what) {
  rbindlist(run_parallel(seq_len(nrow(series_jobs)), function(i) {
    job <- series_jobs[i]
    flag <- paste0(job$series, "_gt_p", cutoff)
    d <- attach_compound_exposure(model_data[[job$outcome]], lagged, heatwave, flag, job$lag)
    cbind(job, series_label = series_labels[[job$series]], ozone = flag,
          compound_wide(d, conf_level, min_deaths))
  }, what), use.names = TRUE)
}
series_results <- fit_ozone_series(heatwave_main, cutoff_main, "Ozone series")

# ---- Checks against scripts 30 and 33 -------------------------------------------

# The fits that the definition grid of script 30 also holds give the same
# numbers. The grid covers part of the causes: `n_each` is the number of fits
# of each of its causes.
grid <- fread(file.path(dir_tables, "models_grid.csv"))
grid_outcomes <- intersect(outcomes, unique(grid$outcome))
stopifnot(length(grid_outcomes) > 0)
same_as_grid <- function(results, grid_rows, by, n_each) {
  both <- merge(results[outcome %in% grid_outcomes], grid_rows[outcome %in% grid_outcomes], by = by,
                suffixes = c("", "_grid"))
  stopifnot(nrow(both) == length(grid_outcomes) * n_each,
            all(both$estimable == both$estimable_grid),
            both[estimable == TRUE, max(abs(estimate_reoi - estimate_reoi_grid))] < 1e-8,
            both[estimable == TRUE, max(abs(or_e11 - or_e11_grid))] < 1e-8)
  invisible(TRUE)
}
# For every cause, the working definitions are those of the headline models of
# script 30, lag by lag,
headline_models <- merge(
  fread(file.path(dir_tables, "models_main_or.csv"), encoding = "UTF-8")[
    subgroup == "all" & model == "compound" & term == "e11", .(outcome, lag, or_e11_main = or)],
  fread(file.path(dir_tables, "models_main_interaction.csv"), encoding = "UTF-8")[
    subgroup == "all" & measure == "REOI", .(outcome, lag, reoi_main = estimate)],
  by = c("outcome", "lag"))
same_as_headline <- function(results) {
  both <- merge(results[estimable == TRUE], headline_models, by = c("outcome", "lag"))
  stopifnot(nrow(both) == results[estimable == TRUE, .N], nrow(both) > 0,
            max(abs(both$or_e11 - both$or_e11_main)) < 1e-8,
            max(abs(both$estimate_reoi - both$reoi_main)) < 1e-8)
  invisible(TRUE)
}
# and the exposure chosen is the scenario that script 33 fits for every cause,
# at the lag of the choice. Script 33 fits the same likelihood with another
# algorithm: the two agree to the sixth decimal where every category has
# enough deaths, the fits that the reports draw.
chosen_models <- fread(file.path(dir_tables, "selection_scenario_causes.csv"), encoding = "UTF-8")[
  design == "case_crossover" & adjustment == "none" & heatwave == heatwave_chosen &
    ozone == ozone_flag_chosen & estimable == TRUE,
  .(outcome, or_e11_33 = as.numeric(or_e11), reoi_33 = as.numeric(reoi))]
same_as_chosen <- function(results) {
  ours <- results[estimable == TRUE & enough_deaths == TRUE & lag == lag_main]
  both <- merge(ours, chosen_models, by = "outcome")
  stopifnot(nrow(both) == nrow(ours), nrow(both) > 0, deciding %in% both$outcome,
            max(abs(both$or_e11 - both$or_e11_33)) < 1e-6, max(abs(both$estimate_reoi - both$reoi_33)) < 1e-6)
  invisible(TRUE)
}

same_as_grid(series_results, grid[heatwave == heatwave_main], c("outcome", "ozone", "lag"),
             6 * length(lags))
same_as_headline(series_results[series == paste0(series_main, "_", method_main)])
fwrite(series_results, file.path(dir_tables, "sensitivity_ozone_series.csv"))
# The exposure chosen in deliverable 3: its heatwave definition and its cut-off
chosen_series <- fit_ozone_series(heatwave_chosen, cutoff_chosen, "Ozone series, exposure chosen")
same_as_grid(chosen_series, grid[heatwave == heatwave_chosen], c("outcome", "ozone", "lag"),
             6 * length(lags))
same_as_chosen(chosen_series[series == paste0(series_main, "_", method_main)])
fwrite(cbind(heatwave = heatwave_chosen, chosen_series),
       file.path(dir_tables, "sensitivity_chosen_ozone_series.csv"))

# ---- 4. Temperature series -----------------------------------------------------

# The heatwave indicators of every temperature series: those of the exposure
# dataset (temperature: series_main of config/config.yml) and those that
# script 10 computed from the other series with the same calculation. The
# indicators of another series are lagged like those of the dataset and
# joined to it under the name <series>__<indicator>.
temperature_rules <- get_param("temperature")
temperature_main <- temperature_rules$series_main
heatwaves <- grep("^hw_", names(exposure), value = TRUE)
alternative <- fread(derived_path("exposure_temperature_alternative.csv"), encoding = "UTF-8")
alternative[, date := as.Date(date)]
temperature_other <- unique(alternative$series)
stopifnot(length(temperature_other) >= 1, !temperature_main %in% temperature_other,
          all(c(temperature_main, temperature_other) %in% names(temperature_rules$series)),
          all(heatwaves %in% names(alternative)))
for (other in temperature_other) {
  flags <- alternative[series == other, c("com", "date", heatwaves), with = FALSE]
  stopifnot(nrow(fsetdiff(exposure[, .(com, date)], flags[, .(com, date)])) == 0,
            nrow(flags) == nrow(exposure))                   # the same municipality-days
  other_columns <- paste0(other, "__", heatwaves)
  setnames(flags, heatwaves, other_columns)
  lagged <- merge(lagged, lagged_exposure(flags, other_columns, lags), by = c("com", "date"),
                  all.x = TRUE, sort = FALSE)
}
# The positions stored in the model datasets must point at the rows of the
# table as it is now
model_data <- lapply(setNames(outcomes, outcomes), function(outcome) {
  prepare_model_data(cc, lagged, outcome, "all", age_labels)
})

temperature_jobs <- CJ(outcome = outcomes, series = c(temperature_main, temperature_other),
                       heatwave = heatwaves, lag = lags, sorted = FALSE)
# The compound model with the heatwave indicators of every temperature series, for an ozone flag
fit_temperature_series <- function(ozone_flag, what) {
  rbindlist(run_parallel(seq_len(nrow(temperature_jobs)), function(i) {
    job <- temperature_jobs[i]
    column <- if (job$series == temperature_main) job$heatwave else paste0(job$series, "__", job$heatwave)
    d <- attach_compound_exposure(model_data[[job$outcome]], lagged, column, ozone_flag, job$lag)
    cbind(job, series_label = temperature_rules$series[[job$series]]$label,
          is_main = job$series == temperature_main, ozone = ozone_flag,
          compound_wide(d, conf_level, min_deaths))
  }, what), use.names = TRUE)
}
temperature_results <- fit_temperature_series(ozone_flag_main, "Temperature series")
# The main series is the one of the definition grid of script 30: the same numbers
same_as_grid(temperature_results[is_main == TRUE], grid[ozone == ozone_flag_main],
             c("outcome", "heatwave", "lag"), length(heatwaves) * length(lags))
same_as_headline(temperature_results[is_main == TRUE & heatwave == heatwave_main])
fwrite(temperature_results, file.path(dir_tables, "sensitivity_temperature_series.csv"))
# The ozone cut-off of the exposure chosen in deliverable 3, with every heatwave definition
chosen_temperature <- fit_temperature_series(ozone_flag_chosen, "Temperature series, chosen cut-off")
same_as_grid(chosen_temperature[is_main == TRUE], grid[ozone == ozone_flag_chosen],
             c("outcome", "heatwave", "lag"), length(heatwaves) * length(lags))
same_as_chosen(chosen_temperature[is_main == TRUE & heatwave == heatwave_chosen])
fwrite(chosen_temperature, file.path(dir_tables, "sensitivity_chosen_temperature_series.csv"))

# ---- 5. Days with few death records ---------------------------------------------

# The model of each exposure, outcome and lag on the strata that each variant
# keeps. `variants`: named list of functions that take the model dataset and
# return the rows kept; whole strata must stay or go.
definition_jobs <- CJ(definition = names(definitions), outcome = outcomes, lag = lags, sorted = FALSE)
fit_variants <- function(variants, what) {
  rbindlist(run_parallel(seq_len(nrow(definition_jobs)), function(i) {
    job <- definition_jobs[i]
    definition <- definitions[[job$definition]]
    d <- attach_compound_exposure(model_data[[job$outcome]], lagged, definition$heatwave,
                                  definition$ozone, job$lag)
    rbindlist(lapply(names(variants), function(name) {
      kept <- variants[[name]](d)
      stopifnot(nrow(kept) > 0, d[stratum %in% kept$stratum, .N] == nrow(kept))
      cbind(job, heatwave = definition$heatwave, ozone = definition$ozone, variant = name,
            strata_dropped = uniqueN(d$stratum) - uniqueN(kept$stratum),
            deaths_dropped = d[case == 1, sum(n_deaths)] - kept[case == 1, sum(n_deaths)],
            strata = uniqueN(kept$stratum), compound_wide(kept, conf_level, min_deaths))
    }), use.names = TRUE)
  }, what), use.names = TRUE)
}
# With every stratum, the fits are those of the definition grid and of the
# headline models of script 30, and of script 33 for the exposure chosen
same_as_complete <- function(results) {
  for (name in names(definitions)) {
    same_as_grid(results[definition == name & variant == "all"],
                 grid[heatwave == definitions[[name]]$heatwave & ozone == definitions[[name]]$ozone],
                 c("outcome", "lag"), length(lags))
  }
  same_as_headline(results[definition == "working" & variant == "all"])
  same_as_chosen(results[definition == "chosen" & variant == "all"])
  # A cause with few deaths may lose no stratum; the causes of the grid lose some
  stopifnot(results[variant == "all", all(strata_dropped == 0 & deaths_dropped == 0)],
            results[variant != "all", all(strata_dropped >= 0 & deaths_dropped >= 0)],
            results[variant != "all" & outcome %in% grid_outcomes,
                    all(strata_dropped > 0 & deaths_dropped > 0)])
}

flagged_days <- as.Date(fread(file.path(dir_tables, "mortality_deficit_days.csv"), encoding = "UTF-8")$date)
stopifnot(length(flagged_days) > 0, !anyNA(flagged_days), all(flagged_days %in% cc$date))
flagged_results <- fit_variants(list(
  all = function(d) d,
  # no day of death and no referent day among the flagged days
  without_flagged = function(d) d[!stratum %in% d[date %in% flagged_days, unique(stratum)]]
), "Days with few records")
same_as_complete(flagged_results)
flagged_results[, flagged_days := length(flagged_days)]
fwrite(flagged_results, file.path(dir_tables, "sensitivity_flagged_days.csv"))

# ---- 6. Study period: before the pandemic ---------------------------------------

# A stratum lies within one month, so the date of death places all of it
stopifnot(cc[, all(format(date, "%Y-%m") == format(case_date, "%Y-%m"))],
          cc[case == 1, any(case_date >= pandemic_start)], cc[case == 1, any(case_date < pandemic_start)])
period_results <- fit_variants(list(
  all = function(d) d,
  before_pandemic = function(d) d[case_date < pandemic_start]
), "Period before the pandemic")
same_as_complete(period_results)
period_results[, pandemic_start := pandemic_start]
fwrite(period_results, file.path(dir_tables, "sensitivity_period.csv"))

not_estimable <- sum(!c(series_results$estimable, chosen_series$estimable, temperature_results$estimable,
                        chosen_temperature$estimable, flagged_results$estimable, period_results$estimable))
message("Sensitivity analyses written for ", length(outcomes), " causes of death: ", nrow(adjustment_or),
        " adjusted odds ratios, ", nrow(series_results), " ozone-series fits, ", nrow(temperature_results),
        " temperature-series fits, ", nrow(flagged_results), " fits with and without the days with ",
        "few records, ", nrow(period_results), " fits by period; the same for the exposure chosen (",
        heatwave_chosen, ", ", ozone_flag_chosen, "). Fits that are not estimable: ", not_estimable)
print(adjustment_or[outcome == outcomes[1] & lag == get_param("models", "lag_main") &
                      term %in% c("e10", "e01", "e11"),
                    .(adjustment, term, deaths, or = round(or, 3), or_low = round(or_low, 3),
                      or_high = round(or_high, 3))])
