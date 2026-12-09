# 10_exposure_temperature.R
# Heatwave indicators for the 33 study municipalities from CR2MET v2.5.
#
# Two series of daily temperature are read (temperature: series of
# config/config.yml): the temperature at one point of each municipality and
# the series of the whole territory of each municipality. The main one
# (temperature: series_main) gives the exposure dataset; the other one is kept
# for a sensitivity analysis (Code/40). Both go through the same calculation,
# temperature_indicators() of Code/01_functions.R.
#
# Inputs
#   inputs$cr2met_point_tmax, inputs$cr2met_point_tmin   daily series at one
#                                            point of each municipality, 1980-2025
#   inputs$cr2met_tmax, inputs$cr2met_tmin   daily series of the whole territory
#                                            of each municipality, 1980-2021
# Outputs
#   Data/Derived/exposure_temperature.csv    one row per municipality and day:
#                                            the main series
#   Data/Derived/exposure_temperature_alternative.csv   the same for every
#                                            other series, named in `series`
#   Output/Tables/temperature_thresholds.csv thresholds by municipality, main series
#   Output/Tables/temperature_thresholds_reference.csv   the thresholds published
#                                            in the reference repository against
#                                            the same calculation done here
#   Output/Tables/temperature_series_comparison.csv   the main series against each
#                                            other one, by municipality:
#                                            temperatures and thresholds
#   Output/Tables/temperature_series_agreement.csv    the heatwave indicators of
#                                            the main series against those of
#                                            each other one, by indicator and
#                                            municipality
#
# Definitions (analysis plan): a day is a heatwave day when it is at least the
# n-th consecutive day (n = 2, 3, 4) with maximum temperature above the 90th,
# 95th or 99th percentile of the municipality (reference period 1990-2020) or
# above 30 C, plus the excess heat factor (EHF) for the same three durations:
# 15 indicators in total. A factor within temperature: ehf_zero_tolerance of
# zero is zero, so that the rounding error of the computer does not decide the
# indicator of a day whose factor is exactly zero.
#
# Consecutive days are counted within each municipality on a complete calendar.
#
# The principal investigator refers the calculation of the percentiles to the
# reference article (Blanco and others, 2026) and to its code. They are
# computed here as in that code (HeatWave_PretermBirth_Chile, Code/2.0
# HW_process_data.R): for each municipality, over all the days of the year of
# the reference years, with the default quantile of R (type 7); a day is hot
# when its maximum temperature is strictly above the threshold. Section 2
# checks the calculation against the thresholds published in that repository,
# on the series that the reference study used (temperature:
# series_of_reference_study).

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

municipalities <- study_municipalities()
rules <- get_param("temperature")
percentiles <- unlist(rules$percentile_thresholds)
durations <- unlist(rules$min_consecutive_days)
study_years <- get_param("study", "years")
warm_months <- get_param("study", "warm_season_months")
series_names <- temperature_series_names()
series_main <- series_names[1]
series_other <- series_names[-1]
series_check <- rules$series_of_reference_study

# ---- 1. Every series: complete calendar, thresholds and indicators -----------

computed <- lapply(setNames(nm = series_names), function(series) {
  temperature_indicators(read_temperature_series(series, municipalities), rules, warm_months)
})
main <- computed[[series_main]]

# ---- 2. Thresholds by municipality ------------------------------------------

# The percentiles of the main series under both season rules; the indicators
# use the one set in the configuration.
thresholds_all <- merge(municipalities, main$thresholds, by.x = "code", by.y = "com")
setnames(thresholds_all, c("code", "name"), c("com", "municipality"))
fwrite(thresholds_all, file.path(dir_tables, "temperature_thresholds.csv"))
thresholds <- main$thresholds_in_use

# The reference code computes its thresholds over all the days of the years
# below (the analysis plan of this study sets other reference years), from the
# series of the whole territory. The same calculation on that series over
# those years must give the thresholds published in its repository: if it
# does not, this script is not computing what it says.
published <- fread(here::here(rules$reference_thresholds_file))
article_years <- unlist(rules$reference_thresholds_years)
check_days <- computed[[series_check]]$days
stopifnot(
  identical(names(published), c("com", paste0("p", percentiles))),
  setequal(published$com, municipalities$code),
  min(check_days$year) <= article_years[1], max(check_days$year) >= article_years[2]
)
long <- function(table, value_name) {
  melt(table, id.vars = "com", measure.vars = paste0("p", percentiles),
       variable.name = "percentile", value.name = value_name)
}
reference_check <- Reduce(function(a, b) merge(a, b, by = c("com", "percentile")), list(
  long(published, "published"),
  long(tmax_percentiles(check_days[year >= article_years[1] & year <= article_years[2] & !temp_filled],
                        percentiles), "recomputed"),
  # The same series over the reference years of this study, and the main series
  long(computed[[series_check]]$thresholds_in_use, "reference_series"),
  long(thresholds, "this_study")
))
stopifnot(nrow(reference_check) == nrow(municipalities) * length(percentiles), !anyNA(reference_check))
reference_check[, difference := recomputed - published]
reference_check[, this_study_minus_published := this_study - published]
reference_check <- merge(municipalities, reference_check, by.x = "code", by.y = "com")
setnames(reference_check, c("code", "name"), c("com", "municipality"))
setorder(reference_check, percentile, com)
fwrite(reference_check, file.path(dir_tables, "temperature_thresholds_reference.csv"))
if (max(abs(reference_check$difference)) > rules$reference_thresholds_tolerance) {
  stop("The percentiles over ", paste(article_years, collapse = "-"), " differ from the thresholds ",
       "published in the reference repository by up to ",
       format(max(abs(reference_check$difference)), digits = 3),
       " degrees: see Output/Tables/temperature_thresholds_reference.csv.", call. = FALSE)
}

# ---- 3. Keep the study days and save ----------------------------------------

lag_buffer <- max(unlist(get_param("design", "lags_days")))
keep_dates <- study_dates(buffer_days = lag_buffer)
n_expected <- length(durations) * (length(percentiles) + 1 + isTRUE(rules$include_ehf))
# One row per municipality and day of the study (and of the days before it
# that the lagged exposures need), with the names of the municipalities
study_table <- function(days) {
  out <- merge(municipalities, days[date %in% keep_dates], by.x = "code", by.y = "com")
  setnames(out, c("code", "name"), c("com", "municipality"))
  out[, c("in_reference", paste0("p", percentiles)) := NULL]
  setorder(out, com, date)
  stopifnot(nrow(out) == nrow(municipalities) * length(keep_dates),
            anyDuplicated(out[, .(com, date)]) == 0,
            length(grep("^hw_", names(out))) == n_expected)
  out
}
exposure_temperature <- study_table(main$days)
hw_columns <- grep("^hw_", names(exposure_temperature), value = TRUE)
fwrite(exposure_temperature, file.path(dir_derived, "exposure_temperature.csv"))

alternative <- rbindlist(lapply(series_other, function(series) {
  cbind(series = series, study_table(computed[[series]]$days))
}))
stopifnot(identical(setdiff(names(alternative), "series"), names(exposure_temperature)))
fwrite(alternative, file.path(dir_derived, "exposure_temperature_alternative.csv"))

# ---- 4. The main series against each other series ----------------------------

# On the days of analysis: the warm-season days of the study years
analysis_days <- function(table) {
  table[year >= study_years[1] & year <= study_years[2] & warm_season == TRUE]
}
main_days <- analysis_days(exposure_temperature)
n_study_years <- diff(study_years) + 1
hot_fixed <- paste0("hot_", rules$absolute_threshold_celsius, "c")

comparison <- rbindlist(lapply(series_other, function(series) {
  other_days <- analysis_days(alternative[alternative$series == series])
  both <- merge(main_days[, c("com", "date", "tmax", "tmin", hot_fixed), with = FALSE],
                other_days[, c("com", "date", "tmax", "tmin", hot_fixed), with = FALSE],
                by = c("com", "date"), suffixes = c("_main", "_other"))
  stopifnot(nrow(both) == nrow(main_days), nrow(both) == nrow(other_days))
  by_municipality <- both[, .(
    days = .N,
    tmax_main = mean(tmax_main), tmax_other = mean(tmax_other),
    tmax_difference = mean(tmax_main - tmax_other), tmax_correlation = cor(tmax_main, tmax_other),
    tmin_main = mean(tmin_main), tmin_other = mean(tmin_other),
    tmin_difference = mean(tmin_main - tmin_other), tmin_correlation = cor(tmin_main, tmin_other),
    hot_fixed_per_year_main = sum(get(paste0(hot_fixed, "_main"))) / n_study_years,
    hot_fixed_per_year_other = sum(get(paste0(hot_fixed, "_other"))) / n_study_years
  ), by = com]
  limits <- merge(thresholds, computed[[series]]$thresholds_in_use, by = "com",
                  suffixes = c("_main", "_other"))
  cbind(series_main = series_main, series_other = series,
        merge(by_municipality, limits, by = "com"))
}))
comparison <- merge(municipalities, comparison, by.x = "code", by.y = "com")
setnames(comparison, c("code", "name"), c("com", "municipality"))
setcolorder(comparison, c("series_main", "series_other", "com", "municipality"))
setorder(comparison, series_other, com)
stopifnot(nrow(comparison) == nrow(municipalities) * length(series_other), !anyNA(comparison))
fwrite(comparison, file.path(dir_tables, "temperature_series_comparison.csv"))

# Each heatwave indicator under the two series: the days flagged by each, by
# both and by only one, the share of the days whose flag changes and kappa;
# for every municipality and for the 33 together (com is empty)
agreement_of <- function(flags) {
  flags[, .(days = .N, days_main = sum(main), days_other = sum(other),
            both = sum(main == 1 & other == 1), only_main = sum(main == 1 & other == 0),
            only_other = sum(main == 0 & other == 1),
            pct_changed = 100 * mean(main != other), kappa = cohen_kappa(main, other)),
        by = c(intersect(names(flags), "com"))]
}
agreement <- rbindlist(lapply(series_other, function(series) {
  other_days <- analysis_days(alternative[alternative$series == series])
  rbindlist(lapply(hw_columns, function(indicator) {
    flags <- merge(main_days[, .(com, date, main = get(indicator))],
                   other_days[, .(com, date, other = get(indicator))], by = c("com", "date"))
    stopifnot(nrow(flags) == nrow(main_days), !anyNA(flags))
    cbind(series_main = series_main, series_other = series, indicator = indicator,
          rbind(agreement_of(flags), cbind(com = NA_integer_, agreement_of(flags[, !"com"]))))
  }))
}))
agreement <- merge(agreement, municipalities, by.x = "com", by.y = "code", all.x = TRUE)
setnames(agreement, "name", "municipality")
agreement[is.na(com), municipality := "All municipalities"]
setcolorder(agreement, c("series_main", "series_other", "indicator", "com", "municipality"))
agreement[, indicator := factor(indicator, levels = hw_columns)]
setorder(agreement, series_other, indicator, com, na.last = TRUE)
agreement[, indicator := as.character(indicator)]
stopifnot(nrow(agreement) == length(series_other) * length(hw_columns) * (nrow(municipalities) + 1),
          all(agreement$days_main == agreement$both + agreement$only_main),
          all(agreement$days_other == agreement$both + agreement$only_other))
fwrite(agreement, file.path(dir_tables, "temperature_series_agreement.csv"))

message("exposure_temperature.csv: series '", series_main, "', ", nrow(exposure_temperature),
        " rows, ", length(hw_columns), " heatwave indicators, ",
        sum(exposure_temperature$temp_filled), " municipality-days filled (29 February)")
for (series in series_other) {
  together <- agreement[series_other == series & is.na(com) & indicator == get_param("models", "heatwave_main")]
  message(sprintf(
    "against the series '%s': maximum temperature %+.2f C on the days of analysis (%+.2f to %+.2f C by municipality); %s flags %s municipality-days against %s, kappa %.3f",
    series, mean(comparison[series_other == series, tmax_difference]),
    min(comparison[series_other == series, tmax_difference]),
    max(comparison[series_other == series, tmax_difference]), together$indicator,
    format(together$days_main, big.mark = ","), format(together$days_other, big.mark = ","),
    together$kappa
  ))
}
