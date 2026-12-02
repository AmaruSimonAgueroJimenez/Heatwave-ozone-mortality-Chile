# 32_compound_scenarios.R
# Scenarios of the compound exposure: every heatwave definition with every
# cut-off of the working ozone series. For each scenario, the compound model
# and what follows from it: the odds ratios of the three exposed categories,
# the association of each exposure at each level of the other, the additive
# interaction, the attributable fractions and the deaths attributable to
# heatwave only, high ozone only and both.
#
# Inputs
#   Data/Derived/case_crossover.csv, exposure_lagged.csv   (script 21)
#   Data/Derived/exposure_2009_2020.csv                    (script 13)
#   Output/Tables/compound_frequency_by_year.csv           (script 13), as a check
#   Output/Tables/models_main_or.csv, models_grid.csv      (script 30), as a check
#   Output/Tables/burden_estimates.csv                     (script 31), as a check
#   Output/Tables/burden_population.csv                    (script 31)
# Outputs
#   Output/Tables/scenario_definitions.csv           the scenarios and their days
#   Output/Tables/scenario_effects.csv               odds ratios, interaction, fractions
#   Output/Tables/scenario_burden.csv                attributable deaths, whole period
#   Output/Tables/scenario_burden_by_year.csv        the same by calendar year
#   Output/Tables/scenario_burden_by_municipality.csv   the same by municipality
#   Output/Tables/scenario_compound_parts.csv        deaths of the days with both, split
#
# For scenario s (heatwave definition h, ozone flag o), lag k and outcome y, the
# compound model of script 30,
#   logit P = b10 E10 + b01 E01 + b11 E11        (reference E00)
# gives OR10, OR01 and OR11 (not estimable when a category has no deaths), and
# from them:
#   heatwave at low ozone     OR10                 high ozone   OR11 / OR01
#   ozone without heatwave    OR01                 in heatwave  OR11 / OR10
#   REOI, AP, S and the multiplicative ratio OR11 / (OR10 x OR01)
#   attributable fraction among the exposed of category c:  AFc = (ORc - 1) / ORc
# Burden, with one odds ratio per category (all ages), for category c:
#   excess        (deaths on E00 days / E00 days) x (ORc - 1) x days in c,
#                 by municipality and calendar year, then added up
#                 (the formula of the analysis plan, see script 31)
#   attributable  AFc x deaths observed on the days in c
#   share of all the deaths (population attributable fraction): attributable / deaths
# The deaths of the days with both exposures are split into what the heatwave,
# the high ozone and their interaction account for (compound_day_parts()).
#
# The script stops if its odds ratios differ from those of script 30, or if the
# burden of the working scenario differs from that of script 31 with one odds
# ratio for all ages.
#
# The breakdowns by year and by municipality use the lag set in models: lag_main.

suppressPackageStartupMessages(library(survival))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

conf_level <- get_param("models", "conf_level")
lags <- unlist(get_param("design", "lags_days"))
lag_main <- get_param("models", "lag_main")
heatwave_main <- get_param("models", "heatwave_main")
ozone_series <- paste0(get_param("air_pollution", "ozone_series_main"), "_",
                       get_param("air_pollution", "interpolation_method_main"))
ozone_flag_main <- paste0(ozone_series, "_gt_p", get_param("models", "ozone_cutoff_main"))
outcomes <- names(get_param("mortality", "cause_groups"))
burden_outcomes <- unlist(get_param("burden", "outcomes"))
age_labels <- unlist(get_param("mortality", "age_labels"))
study_years <- unlist(get_param("study", "years"))
min_deaths <- get_param("scenarios", "min_deaths_per_category")
municipalities <- study_municipalities()
categories <- c("e10", "e01", "e11")
stopifnot(0 %in% lags, lag_main %in% lags, all(burden_outcomes %in% outcomes), min_deaths >= 1)

cc <- fread(derived_path("case_crossover.csv"), encoding = "UTF-8")
cc[, `:=`(date = as.Date(date), case_date = as.Date(case_date))]
lagged <- fread(derived_path("exposure_lagged.csv"), encoding = "UTF-8")
lagged[, date := as.Date(date)]

# ---- 1. The scenarios and their days -------------------------------------------

heatwaves <- unique(sub("_lag[0-9]+$", "", grep("^hw_", names(lagged), value = TRUE)))
ozone_flags <- unique(sub("_lag[0-9]+$", "", grep(paste0("^", ozone_series, "_gt_p[0-9]+_lag"),
                                                  names(lagged), value = TRUE)))
stopifnot(heatwave_main %in% heatwaves, ozone_flag_main %in% ozone_flags)
scenarios <- CJ(heatwave = heatwaves, ozone = ozone_flags, sorted = FALSE)

exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8",
                  select = c("com", "date", "year", "in_study_period", "warm_season",
                             heatwaves, ozone_flags))
exposure[, date := as.Date(date)]
# Exposure of the day `lag` days before each warm-season day of the study
all_lagged <- lagged_exposure(exposure[, c("com", "date", heatwaves, ozone_flags), with = FALSE],
                              c(heatwaves, ozone_flags), lags)
study_days <- exposure[in_study_period == TRUE & warm_season == TRUE, .(com, date, year)]
stopifnot(nrow(study_days) == nrow(municipalities) * uniqueN(study_days$date))
day_exposure <- merge(study_days, all_lagged, by = c("com", "date"))
setorder(day_exposure, com, date)
stopifnot(nrow(day_exposure) == nrow(study_days))
# The same values as the lagged exposures of the models, on the days they have
in_models <- merge(day_exposure[, .(com, date, row_days = .I)], lagged[, .(com, date, row_models = .I)],
                   by = c("com", "date"))
stopifnot(nrow(in_models) > 0)
for (column in as.vector(outer(c(heatwaves, ozone_flags), lags, function(v, k) paste0(v, "_lag", k)))) {
  mine <- day_exposure[[column]][in_models$row_days]
  theirs <- lagged[[column]][in_models$row_models]
  stopifnot(identical(is.na(mine), is.na(theirs)), all(mine == theirs, na.rm = TRUE))
}

# Category of every study day in a scenario, at a lag: "e00", "e10", "e01",
# "e11", or NA when the exposure is not known
day_category <- function(heatwave, ozone, lag) {
  tolower(as.character(compound_category(day_exposure[[paste0(heatwave, "_lag", lag)]],
                                         day_exposure[[paste0(ozone, "_lag", lag)]])))
}

definitions <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
  category <- day_category(scenarios$heatwave[i], scenarios$ozone[i], 0)
  # Days with neither exposure of each municipality and year: they give the baseline rate
  reference_days <- day_exposure[, .(days = sum(category[.I] == "e00", na.rm = TRUE)), by = .(com, year)]
  data.table(heatwave = scenarios$heatwave[i], ozone = scenarios$ozone[i],
             municipality_days = length(category),
             days_e00 = sum(category == "e00", na.rm = TRUE),
             days_e10 = sum(category == "e10", na.rm = TRUE),
             days_e01 = sum(category == "e01", na.rm = TRUE),
             days_e11 = sum(category == "e11", na.rm = TRUE),
             days_not_classified = sum(is.na(category)),
             fewest_days_e00_in_a_municipality_year = min(reference_days$days))
}))
stopifnot(all(definitions$fewest_days_e00_in_a_municipality_year > 0))
# The same days as the frequencies of the compound exposure of script 13
frequency <- fread(file.path(dir_tables, "compound_frequency_by_year.csv"), encoding = "UTF-8")[
  , lapply(.SD, sum), by = .(heatwave, ozone),
  .SDcols = c("days", "e00", "e10", "e01", "e11", "not_classified")]
same_days <- merge(definitions, frequency, by = c("heatwave", "ozone"))
stopifnot(nrow(same_days) == nrow(definitions),
          same_days[, all(municipality_days == days & days_e00 == e00 & days_e10 == e10 &
                            days_e01 == e01 & days_e11 == e11 & days_not_classified == not_classified)])
definitions[, `:=`(
  heatwave_threshold = sub("^hw_(.*)_[0-9]+d$", "\\1", heatwave),
  heatwave_days = as.integer(sub("^hw_.*_([0-9]+)d$", "\\1", heatwave)),
  ozone_cutoff = as.integer(sub("^.*_gt_p", "", ozone)),
  working = heatwave == heatwave_main & ozone == ozone_flag_main
)]
classified <- definitions[, municipality_days - days_not_classified]
definitions[, `:=`(pct_e10 = 100 * days_e10 / classified, pct_e01 = 100 * days_e01 / classified,
                   pct_e11 = 100 * days_e11 / classified)]
# Of the heatwave days, those with high ozone; of the high-ozone days, those in a heatwave
definitions[, `:=`(pct_heatwave_days_with_high_ozone = 100 * days_e11 / (days_e10 + days_e11),
                   pct_high_ozone_days_in_heatwave = 100 * days_e11 / (days_e01 + days_e11))]
setcolorder(definitions, c("heatwave", "ozone", "heatwave_threshold", "heatwave_days",
                           "ozone_cutoff", "working"))
stopifnot(sum(definitions$working) == 1)
fwrite(definitions, file.path(dir_tables, "scenario_definitions.csv"))

# ---- 2. Models and burden of every scenario -------------------------------------

# One collapsed dataset per outcome, all ages (Code/01_functions.R, as script 30)
model_data <- lapply(setNames(outcomes, outcomes), function(outcome) {
  prepare_model_data(cc, lagged, outcome, "all", age_labels)
})
# Deaths of every study day, for the outcomes of the burden, in the order of day_exposure
daily_deaths <- lapply(setNames(burden_outcomes, burden_outcomes), function(outcome) {
  case_rows <- cc[select_case_rows(cc, outcome, "all", age_labels) & case == 1]
  deaths <- case_rows[, .(deaths = .N), by = .(com, date = case_date)]
  x <- merge(study_days, deaths, by = c("com", "date"), all.x = TRUE)
  x[is.na(deaths), deaths := 0L]
  setorder(x, com, date)
  stopifnot(sum(x$deaths) == nrow(case_rows),              # every death falls on a study day
            identical(x$com, day_exposure$com), all(x$date == day_exposure$date))
  x
})
# Inhabitants of every municipality and year (INE projections, read by script 31)
population <- fread(file.path(dir_tables, "burden_population.csv"), encoding = "UTF-8")[
  , .(com, municipality, year, population = total)]
stopifnot(nrow(population) == nrow(municipalities) * (study_years[2] - study_years[1] + 1),
          setequal(population$com, municipalities$code), !anyNA(population$population))

# Association of each exposure at each level of the other, as combinations of
# the coefficients of the compound model
strata_weights <- matrix(c(0, -1, 1,       # heatwave at high ozone:  b11 - b01
                           -1, 0, 1),      # ozone in a heatwave:     b11 - b10
                         2, byrow = TRUE, dimnames = list(NULL, c("e10", "e01", "e11")))
strata_names <- c("hw_at_high_o3", "o3_in_hw")

# Burden of one scenario and lag at one level of aggregation
burden_level <- function(cells, model, by, deaths_by) {
  out <- attributable_deaths(cells, model, by, conf_level)
  exposed <- cells[, .(exposure_days = sum(days)), by = c(by, "category")]
  exposed <- rbind(exposed, cells[, .(category = "any", exposure_days = sum(days)), by = by])
  out <- merge(out, exposed, by = c(by, "category"))
  inhabitants <- population[, .(population = sum(population)), by = by]
  if (length(by) == 0) {
    out <- cbind(out, deaths_by, inhabitants)
  } else {
    out <- merge(merge(out, deaths_by, by = by, all.x = TRUE), inhabitants, by = by)
    out[is.na(deaths_total), deaths_total := 0L]
  }
  out[, `:=`(excess_pct_of_deaths = 100 * excess / deaths_total,
             attributable_pct_of_deaths = 100 * attributable / deaths_total,
             excess_per_100k = 1e5 * excess / population,
             attributable_per_100k = 1e5 * attributable / population)]
  out[]
}

jobs <- CJ(outcome = outcomes, scenario = seq_len(nrow(scenarios)), sorted = FALSE)
run_scenario <- function(i) {
  outcome <- jobs$outcome[i]
  heatwave <- scenarios$heatwave[jobs$scenario[i]]
  ozone <- scenarios$ozone[jobs$scenario[i]]
  with_burden <- outcome %in% burden_outcomes
  effects <- list()
  total <- list()
  by_year <- list()
  by_municipality <- list()
  parts <- list()
  for (lag in lags) {
    label <- data.table(outcome = outcome, heatwave = heatwave, ozone = ozone, lag = lag)
    d <- attach_compound_exposure(model_data[[outcome]], lagged, heatwave, ozone, lag)
    counts <- category_deaths(d)
    # A category with no deaths on the day of death has no estimable odds ratio
    if (any(unlist(counts[, .(deaths_e10, deaths_e01, deaths_e11)]) == 0)) {
      effects[[length(effects) + 1]] <- cbind(label, counts, estimable = FALSE)
      next
    }
    logged <- with_warnings(compound_results(d, conf_level))
    result <- logged$value
    or <- dcast(result$or[, .(term, or, or_low, or_high)], . ~ term,
                value.var = c("or", "or_low", "or_high"))[, !"."]
    measures <- dcast(result$interaction[, .(measure = gsub(" ", "_", tolower(measure)),
                                             estimate, low, high)],
                      . ~ measure, value.var = c("estimate", "low", "high"))[, !"."]
    strata <- combine_coefficients(result$fit, strata_weights, conf_level)[
      , .(name = strata_names, or, or_low, or_high)]
    strata <- dcast(strata, . ~ name, value.var = c("or", "or_low", "or_high"))[, !"."]
    # Attributable fraction among the exposed, (OR - 1) / OR, with the limits of the odds ratio
    fractions <- result$or[term %in% categories,
                           .(term, af = 1 - 1 / or, af_low = 1 - 1 / or_low, af_high = 1 - 1 / or_high)]
    fractions <- dcast(fractions, . ~ term, value.var = c("af", "af_low", "af_high"))[, !"."]
    effects[[length(effects) + 1]] <- cbind(
      label, counts, estimable = TRUE, or, strata, measures, fractions,
      fit_warnings = paste(unique(logged$warnings), collapse = " | ")
    )
    if (!with_burden) next

    daily <- cbind(daily_deaths[[outcome]], category = day_category(heatwave, ozone, lag))
    cells <- burden_cells(daily)
    cells[, age_group := "all"]
    model <- list(all = list(beta = coef(result$fit)[categories],
                             covariance = vcov(result$fit)[categories, categories]))
    deaths_all <- daily[, .(deaths_total = sum(deaths))]
    whole <- burden_level(cells, model, character(0), deaths_all)
    total[[length(total) + 1]] <- cbind(label, whole,
                                        deaths_no_category = cells$deaths_no_category[1])
    e11 <- cells[category == "e11", .(expected = sum(expected), observed = sum(observed))]
    parts[[length(parts) + 1]] <- cbind(
      label, expected_e11 = e11$expected, observed_e11 = e11$observed,
      compound_day_parts(e11$expected, e11$observed, model$all$beta, model$all$covariance, conf_level)
    )
    if (lag == lag_main) {
      by_year[[1]] <- cbind(label, burden_level(
        cells, model, "year", daily[, .(deaths_total = sum(deaths)), by = year]))
      by_municipality[[1]] <- cbind(label, burden_level(
        cells, model, "com", daily[, .(deaths_total = sum(deaths)), by = com]))
    }
  }
  list(effects = rbindlist(effects, fill = TRUE), total = rbindlist(total),
       by_year = rbindlist(by_year), by_municipality = rbindlist(by_municipality),
       parts = rbindlist(parts))
}
results <- run_parallel(seq_len(nrow(jobs)), run_scenario, "Scenario run")
collect <- function(name) rbindlist(lapply(results, `[[`, name), fill = TRUE)
effects <- collect("effects")
burden_total <- collect("total")
burden_year <- collect("by_year")
burden_municipality <- merge(collect("by_municipality"),
                             municipalities[, .(com = code, municipality = name)], by = "com")
compound_parts <- collect("parts")
stopifnot(nrow(effects) == nrow(jobs) * length(lags),
          anyDuplicated(effects[, .(outcome, heatwave, ozone, lag)]) == 0)
# Enough deaths in each exposed category for the estimate to be drawn and quoted
effects[, enough_deaths := deaths_e10 >= min_deaths & deaths_e01 >= min_deaths &
          deaths_e11 >= min_deaths]
setcolorder(effects, c("outcome", "heatwave", "ozone", "lag", "deaths", "deaths_e00", "deaths_e10",
                       "deaths_e01", "deaths_e11", "estimable", "enough_deaths"))
stopifnot(!anyNA(effects$enough_deaths), effects[estimable == FALSE, !any(enough_deaths)])
setorder(burden_municipality, outcome, heatwave, ozone, lag, com, category)
setcolorder(burden_municipality, c("outcome", "heatwave", "ozone", "lag", "com", "municipality"))

# ---- 3. The same numbers as scripts 30 and 31 -----------------------------------

tolerance <- 1e-8
shared_columns <- c(paste0("or_", categories), "estimate_reoi", "low_reoi", "high_reoi",
                    "estimate_ap", "estimate_multiplicative_ratio")
# The grid of script 30, for the outcomes and the ozone series it shares with the scenarios
grid <- fread(file.path(dir_tables, "models_grid.csv"), encoding = "UTF-8")
in_grid <- merge(effects[estimable == TRUE], grid[estimable == TRUE],
                 by = c("outcome", "heatwave", "ozone", "lag"), suffixes = c("", "_grid"))
stopifnot(nrow(in_grid) == effects[estimable == TRUE & outcome %in% unique(grid$outcome), .N],
          nrow(in_grid) > 0)
for (column in shared_columns) {
  stopifnot(max(abs(in_grid[[column]] - as.numeric(in_grid[[paste0(column, "_grid")]]))) < tolerance)
}
# The headline table of script 30, for the working scenario and every cause
main_or <- fread(file.path(dir_tables, "models_main_or.csv"), encoding = "UTF-8")[
  model == "compound" & subgroup == "all"]
working <- effects[heatwave == heatwave_main & ozone == ozone_flag_main & estimable == TRUE]
for (term_name in categories) {
  both <- merge(working, main_or[term == term_name, .(outcome, lag, or_main = or)],
                by = c("outcome", "lag"))
  stopifnot(nrow(both) == nrow(working),
            max(abs(both[[paste0("or_", term_name)]] - both$or_main)) < tolerance)
}
# The burden of script 31 with one odds ratio for all ages, for the working scenario
reference <- fread(file.path(dir_tables, "burden_estimates.csv"), encoding = "UTF-8")[
  or_source == "all ages"]
burden_columns <- c("exposure_days", "deaths_total", "expected", "observed", "excess", "excess_low",
                    "excess_high", "attributable", "attributable_low", "attributable_high",
                    "population")
same_burden <- function(mine, theirs, keys) {
  both <- merge(mine[heatwave == heatwave_main & ozone == ozone_flag_main], theirs,
                by = c("outcome", "lag", "category", keys), suffixes = c("", "_31"))
  stopifnot(nrow(both) == nrow(theirs), nrow(both) > 0)
  for (column in burden_columns) {
    difference <- abs(both[[column]] - both[[paste0(column, "_31")]])
    stopifnot(max(difference / pmax(1, abs(both[[column]]))) < tolerance)
  }
}
same_burden(burden_total, reference[level == "total"], character(0))
same_burden(burden_year, reference[level == "year" & lag == lag_main], "year")
same_burden(burden_municipality, reference[level == "municipality" & lag == lag_main], "com")

# ---- 4. Tables -----------------------------------------------------------------

setorder(effects, outcome, heatwave, ozone, lag)
setorder(burden_total, outcome, heatwave, ozone, lag, category)
setorder(burden_year, outcome, heatwave, ozone, lag, year, category)
setorder(compound_parts, outcome, heatwave, ozone, lag)
fwrite(effects, file.path(dir_tables, "scenario_effects.csv"))
fwrite(burden_total, file.path(dir_tables, "scenario_burden.csv"))
fwrite(burden_year, file.path(dir_tables, "scenario_burden_by_year.csv"))
fwrite(burden_municipality, file.path(dir_tables, "scenario_burden_by_municipality.csv"))
fwrite(compound_parts, file.path(dir_tables, "scenario_compound_parts.csv"))

message("Scenarios: ", nrow(scenarios), " (", length(heatwaves), " heatwave definitions x ",
        length(ozone_flags), " cut-offs of ", ozone_series, "); ", nrow(effects), " fits, ",
        effects[estimable == FALSE, .N], " not estimable, ",
        effects[estimable == TRUE & enough_deaths == FALSE, .N], " with fewer than ", min_deaths,
        " deaths in a category, ",
        effects[!is.na(fit_warnings) & fit_warnings != "", .N], " with a warning")
message("Deaths on days without an exposure category, largest over scenarios and lags: ",
        max(burden_total$deaths_no_category))
print(burden_total[outcome == burden_outcomes[1] & lag == lag_main & category == "e11",
                   .(heatwave, ozone, exposure_days, observed, excess = round(excess, 1),
                     excess_low = round(excess_low, 1), excess_high = round(excess_high, 1),
                     attributable = round(attributable, 1),
                     pct = round(attributable_pct_of_deaths, 3))])
