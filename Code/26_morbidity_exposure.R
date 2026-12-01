# 26_morbidity_exposure.R
# Annex of deliverable 2. The emergency visits and the hospital admissions
# linked to the exposure: the two analytic datasets, with the working
# definitions of the heatwave and of high ozone at each lag, and their checks.
#
# Inputs
#   Data/Derived/emergency_visits.csv      from Code/24: visits by establishment, day and cause
#   Data/Derived/hospital_admissions.csv   from Code/25: one row per discharge record
#   Data/Derived/exposure_2009_2020.csv    from Code/13: exposure by municipality and day
# Outputs, in Data/Derived
#   emergency_analytic.csv     one row per establishment and day with a
#                              report: the visits of the main causes, the
#                              stratum of the day and the exposure of the
#                              municipality of the establishment at each lag
#   admissions_analytic.csv    one row per admission and referent day
#                              (time-stratified case-crossover), with the
#                              exposure of the municipality of residence at
#                              each lag
# Outputs, in Output/Tables
#   morbidity_exposure_checks.csv      what was verified, and the count found
#   emergency_strata.csv               strata of the emergency dataset whose
#                                      days differ in exposure
#   emergency_by_exposure.csv          establishment-days and visits by
#                                      category of the compound exposure
#   admissions_informative.csv         admissions whose referent days differ
#                                      in exposure
#   admissions_by_exposure.csv         days of admission and control days by
#                                      category of the compound exposure
#   emergency_analytic_codebook.csv    variables of the emergency analytic dataset
#   admissions_analytic_codebook.csv   variables of the admissions analytic dataset
#
# Emergency visits are counts by establishment and day: the exposure is that
# of the municipality in which the establishment is, and a stratum is the set
# of days of the same establishment, year, month and day of the week (the
# time-stratified design of the plan, for counts). Admissions are records of
# people: each one is a case with the referent days of the same municipality
# of residence, year, month and day of the week, as for the deaths. Nothing is
# estimated here: these are not outcomes of the analysis plan, and the
# datasets are left ready for whoever decides to model them.
#
# A check that fails stops the script, after the table of checks is written.

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
source(here::here("Code", "02_plot_style.R"))       # names of the cause groups

lags <- unlist(get_param("design", "lags_days"))
warm_months <- unlist(get_param("study", "warm_season_months"))
main_causes <- unlist(get_param("emergency", "main_causes"))
cause_groups <- get_param("mortality", "cause_groups")
heatwave_main <- get_param("models", "heatwave_main")
ozone_main <- sprintf("%s_%s_gt_p%d", get_param("air_pollution", "ozone_series_main"),
                      get_param("air_pollution", "interpolation_method_main"),
                      get_param("models", "ozone_cutoff_main"))
stopifnot(identical(unlist(get_param("design", "control_strata")),
                    c("municipality", "year", "month", "day_of_week")))
municipalities <- study_municipalities()
categories <- c("E00", "E10", "E01", "E11")
day_names <- c("Sunday", "Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday")

# ---- 1. Exposure of the working definitions at each lag ----------------------

exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8",
                  select = c("com", "date", heatwave_main, ozone_main))
exposure[, date := as.Date(date)]
stopifnot(all(exposure[[heatwave_main]] %in% c(0L, 1L, NA)), all(exposure[[ozone_main]] %in% c(0L, 1L, NA)))
lagged <- lagged_exposure(exposure, c(heatwave_main, ozone_main), lags)
# Adds to a table with com and date, at each lag, the heatwave, the high ozone
# and the category of the compound exposure of that municipality and day
attach_exposure <- function(rows) {
  position <- lagged[rows, on = .(com, date), which = TRUE]
  stopifnot(!anyNA(position))                        # every municipality and day is in the exposure dataset
  for (k in lags) {
    heatwave <- lagged[[paste0(heatwave_main, "_lag", k)]][position]
    ozone <- lagged[[paste0(ozone_main, "_lag", k)]][position]
    set(rows, j = paste0("heatwave_lag", k), value = heatwave)
    set(rows, j = paste0("high_ozone_lag", k), value = ozone)
    set(rows, j = paste0("compound_lag", k), value = as.character(compound_category(heatwave, ozone)))
  }
  invisible(rows)
}
exposure_columns <- as.vector(outer(c("heatwave_lag", "high_ozone_lag", "compound_lag"), lags, paste0))
# The three exposures that the tables count, with the column of each at lag k
exposures <- c(heatwave = heatwave_main, high_ozone = ozone_main,
               compound = paste(heatwave_main, ozone_main, sep = " + "))
exposure_kinds <- c(heatwave = "heatwave", high_ozone = "high ozone", compound = "compound, working definitions")
exposed_on <- function(rows, exposure, k) {
  value <- rows[[paste0(exposure, "_lag", k)]]
  if (exposure == "compound") value != "E00" else value == 1L
}

checks <- list()
add_check <- function(check, found, expected) {
  checks[[length(checks) + 1]] <<- data.table(check = check, found = as.numeric(found),
                                              expected = as.numeric(expected))
}

# ---- 2. Emergency visits: establishment-days with their exposure -------------

visits <- fread(derived_path("emergency_visits.csv"), encoding = "UTF-8")
visits[, date := as.Date(date)]
stopifnot(all(main_causes %in% visits$cause))
emergency <- dcast(visits[cause %in% main_causes], establishment + com + kind + panel + date ~ cause,
                   value.var = "total")
setcolorder(emergency, c("establishment", "com", "kind", "panel", "date", main_causes))
emergency[, `:=`(year = year(date), month = month(date), weekday = day_names[wday(date)])]
setorder(emergency, establishment, date)
emergency[, stratum := .GRP, by = .(establishment, year, month, weekday)]
setcolorder(emergency, c("establishment", "com", "kind", "panel", "date", "year", "month", "weekday", "stratum"))
attach_exposure(emergency)
n_emergency <- nrow(emergency)
days_in_stratum <- emergency[, .(days = .N), by = stratum]

add_check("Emergency: establishment-days of the dataset of visits that are in the analytic dataset",
          n_emergency, nrow(unique(visits[, .(establishment, date)])))
add_check("Emergency: rows that repeat an establishment and a day",
          sum(duplicated(emergency[, .(establishment, date)])), 0)
add_check("Emergency: visits of all the causes, against the dataset of visits",
          sum(emergency$total), visits[cause == "total", sum(total)])
# (an establishment-day can lack the row of another cause: that count is empty)
add_check("Emergency: rows with the count of all the visits and of the respiratory and circulatory causes",
          sum(complete.cases(emergency[, .(total, respiratory, circulatory, cardiopulmonary)])), n_emergency)
add_check("Emergency: rows of an establishment in a study municipality",
          sum(emergency$com %in% municipalities$code), n_emergency)
add_check("Emergency: rows whose day is a warm-season day", sum(is_warm_season(emergency$date, warm_months)),
          n_emergency)
add_check("Emergency: rows with the exposure at every lag",
          sum(complete.cases(emergency[, ..exposure_columns])), n_emergency)
add_check("Emergency: strata with one to five days", sum(days_in_stratum$days %in% 1:5), nrow(days_in_stratum))

fwrite(emergency, file.path(dir_derived, "emergency_analytic.csv"))

# Strata whose days differ in exposure: only those tell something about it
counted <- c("total", "respiratory", "circulatory", "cardiopulmonary")
stopifnot(all(counted %in% main_causes))
stratum_sums <- emergency[, c(list(days = .N), lapply(.SD, sum)), keyby = stratum, .SDcols = counted]
emergency_strata <- rbindlist(lapply(names(exposures), function(exposure) {
  rbindlist(lapply(lags, function(k) {
    varies <- varies_within(emergency[[paste0(exposure, "_lag", k)]], emergency$stratum)
    stopifnot(identical(varies$set, stratum_sums$stratum), !anyNA(varies$varies))
    informative <- stratum_sums[varies$varies]
    exposed <- exposed_on(emergency, exposure, k)
    visits_informative <- informative[, lapply(.SD, sum), .SDcols = counted]
    setnames(visits_informative, paste0(counted, "_informative"))
    cbind(
      data.table(exposure = exposures[[exposure]], kind = exposure_kinds[[exposure]], lag = k,
                 strata = nrow(stratum_sums), strata_informative = nrow(informative),
                 establishment_days = n_emergency, days_informative = sum(informative$days),
                 days_exposed_pct = 100 * mean(exposed)),
      visits_informative
    )
  }))
}))
for (cause in counted) {
  set(emergency_strata, j = paste0(cause, "_informative_pct"),
      value = 100 * emergency_strata[[paste0(cause, "_informative")]] / sum(emergency[[cause]]))
}
emergency_strata[, strata_informative_pct := 100 * strata_informative / strata]
fwrite(emergency_strata, file.path(dir_tables, "emergency_strata.csv"))

# Establishment-days and visits by category of the compound exposure. The
# categories are not compared here: heatwaves fall in the months with the
# fewest respiratory visits, and that comparison needs the design.
emergency_by_exposure <- rbindlist(lapply(lags, function(k) {
  by_category <- emergency[, c(list(establishment_days = .N), lapply(.SD, sum)), by = c(paste0("compound_lag", k)),
                           .SDcols = counted]
  setnames(by_category, paste0("compound_lag", k), "category")
  by_category[, lag := k]
}))
emergency_by_exposure[, days_pct := 100 * establishment_days / sum(establishment_days), by = lag]
emergency_by_exposure <- emergency_by_exposure[order(lag, match(category, categories))]
setcolorder(emergency_by_exposure, c("lag", "category", "establishment_days", "days_pct"))
stopifnot(emergency_by_exposure[, sum(total), by = lag]$V1 == sum(emergency$total))
fwrite(emergency_by_exposure, file.path(dir_tables, "emergency_by_exposure.csv"))

# ---- 3. Hospital admissions: cases and referent days -------------------------

admissions <- fread(derived_path("hospital_admissions.csv"), encoding = "UTF-8")
admissions[, date := as.Date(date)]
stopifnot(all(names(cause_groups) %in% names(admissions)), is.logical(admissions$outcome))
admissions <- admissions[outcome == TRUE]
admissions[, all_admissions := TRUE]
outcomes <- c("all_admissions", names(cause_groups))
outcome_names <- c(all_admissions = "All causes", cause_labels[names(cause_groups)])

cc <- build_case_crossover(admissions[, .(id, com, date)])
cc <- merge(cc, admissions[, c("id", "sex", "age_group", outcomes), with = FALSE], by = "id")
setorder(cc, id, date)
attach_exposure(cc)
n_rows <- nrow(cc)
per_admission <- cc[, .(referent_days = .N, days_of_admission = sum(case)), by = id]
n_admissions <- nrow(per_admission)

add_check("Admissions: urgent admissions that do not come from another hospital in the analytic dataset",
          n_admissions, nrow(admissions))
add_check("Admissions with exactly one day of admission among their referent days",
          sum(per_admission$days_of_admission == 1), n_admissions)
add_check("Admissions with three or four control days", sum(per_admission$referent_days %in% 4:5), n_admissions)
add_check("Admissions: rows whose day has the year, the month and the day of the week of the day of admission",
          cc[, sum(year(date) == year(case_date) & month(date) == month(case_date) &
                     wday(date) == wday(case_date))], n_rows)
add_check("Admissions: rows that repeat an admission and a day", sum(duplicated(cc[, .(id, date)])), 0)
add_check("Admissions: rows of a resident of a study municipality", sum(cc$com %in% municipalities$code), n_rows)
add_check("Admissions: rows with the exposure at every lag",
          sum(complete.cases(cc[, ..exposure_columns])), n_rows)

analytic_columns <- c("id", "com", "case_date", "date", "case", "sex", "age_group", names(cause_groups),
                      exposure_columns)
fwrite(cc[, ..analytic_columns], file.path(dir_derived, "admissions_analytic.csv"))

checks <- rbindlist(checks)
checks[, passed := found == expected]
fwrite(checks, file.path(dir_tables, "morbidity_exposure_checks.csv"))
if (!all(checks$passed)) {
  stop("The analytic datasets fail:\n  ", paste(checks[passed == FALSE, check], collapse = "\n  "), call. = FALSE)
}

# Admissions whose referent days differ in exposure. The admissions of a
# municipality, year, month and day of the week share their referent days.
cc[, set := .GRP, by = .(com, year(case_date), month(case_date), wday(case_date))]
days <- unique(cc[, c("set", "com", "date", exposure_columns), with = FALSE])
setorder(days, set, date)
stopifnot(!anyDuplicated(days[, .(set, date)]))
cases_by_set <- cc[case == 1, lapply(.SD, sum), keyby = set, .SDcols = outcomes]
rows_by_day <- cc[, lapply(.SD, sum), keyby = .(set, date), .SDcols = outcomes]
stopifnot(identical(rows_by_day$set, days$set), all(rows_by_day$date == days$date))
admissions_informative <- rbindlist(lapply(names(exposures), function(exposure) {
  rbindlist(lapply(lags, function(k) {
    varies <- varies_within(days[[paste0(exposure, "_lag", k)]], days$set)
    stopifnot(identical(varies$set, cases_by_set$set), !anyNA(varies$varies))
    exposed <- exposed_on(days, exposure, k)
    data.table(
      outcome = outcomes, exposure = exposures[[exposure]], kind = exposure_kinds[[exposure]], lag = k,
      admissions = vapply(outcomes, function(outcome) sum(cases_by_set[[outcome]]), numeric(1)),
      admissions_informative = vapply(outcomes, function(outcome) sum(cases_by_set[[outcome]][varies$varies]),
                                      numeric(1)),
      referent_days_exposed_pct = vapply(outcomes, function(outcome) {
        100 * sum(rows_by_day[[outcome]][exposed]) / sum(rows_by_day[[outcome]])
      }, numeric(1))
    )
  }))
}))
admissions_informative[, informative_pct := 100 * admissions_informative / admissions]
admissions_informative[, outcome_name := unname(outcome_names[outcome])]
setcolorder(admissions_informative, c("outcome", "outcome_name", "exposure", "kind", "lag", "admissions",
                                      "admissions_informative", "informative_pct"))
admissions_informative <- admissions_informative[order(match(outcome, outcomes), match(kind, exposure_kinds), lag)]
stopifnot(admissions_informative[, all(admissions_informative <= admissions)],
          admissions_informative[outcome == "all_admissions", all(admissions == n_admissions)])
fwrite(admissions_informative, file.path(dir_tables, "admissions_informative.csv"))

# Days of admission and control days by category of the compound exposure
admissions_by_exposure <- rbindlist(lapply(lags, function(k) {
  rbindlist(lapply(outcomes, function(outcome) {
    by_category <- cc[get(outcome) == TRUE, .(days_of_admission = sum(case == 1), control_days = sum(case == 0)),
                      by = c(paste0("compound_lag", k))]
    setnames(by_category, paste0("compound_lag", k), "category")
    by_category[, `:=`(outcome = outcome, lag = k)]
  }))
}))
admissions_by_exposure[, `:=`(admission_pct = 100 * days_of_admission / sum(days_of_admission),
                              control_pct = 100 * control_days / sum(control_days)), by = .(outcome, lag)]
admissions_by_exposure[, outcome_name := unname(outcome_names[outcome])]
admissions_by_exposure <- admissions_by_exposure[order(match(outcome, outcomes), lag, match(category, categories)),
                                                 .(outcome, outcome_name, lag, category, days_of_admission,
                                                   admission_pct, control_days, control_pct)]
stopifnot(admissions_by_exposure[outcome == "all_admissions", sum(days_of_admission), by = lag]$V1 == n_admissions)
fwrite(admissions_by_exposure, file.path(dir_tables, "admissions_by_exposure.csv"))

# ---- 4. Codebooks ------------------------------------------------------------

exposure_text <- function(name) {
  k <- as.integer(sub("^.*_lag", "", name))
  when <- if (k == 0) "on the same day" else sprintf("%d day%s before", k, if (k == 1) "" else "s")
  if (grepl("^heatwave_lag", name)) {
    return(sprintf("Heatwave day (1/0) %s: working definition %s", when, heatwave_main))
  }
  if (grepl("^high_ozone_lag", name)) {
    return(sprintf("High-ozone day (1/0) %s: working definition %s", when, ozone_main))
  }
  sprintf("Compound exposure %s: E00 neither, E10 heatwave only, E01 high ozone only, E11 both", when)
}
codebook_of <- function(data, describe) {
  data.table(variable = names(data), description = vapply(names(data), describe, ""),
             values = vapply(data, describe_values, ""),
             missing = vapply(data, function(x) sum(is.na(x)), integer(1)))
}
emergency_causes <- fread(here::here(get_param("emergency", "causes_file")), encoding = "UTF-8")
emergency_texts <- c(
  establishment = "Code of the establishment in the source (health service and number)",
  com = "Code of the municipality in which the establishment is (INE): the exposure is that of this municipality",
  kind = "Kind of establishment, as the record names it",
  panel = "TRUE when the establishment reports all through the period",
  date = "Day of the visits",
  year = "Year of the day", month = "Month of the day", weekday = "Day of the week",
  stratum = "Stratum: the days of the same establishment, year, month and day of the week",
  cardiopulmonary = "Visits for causes of the respiratory and circulatory systems together, every age"
)
describe_emergency <- function(column) {
  if (column %in% names(emergency_texts)) return(emergency_texts[[column]])
  if (column %in% emergency_causes$key) {
    return(sprintf("Visits, every age: %s", emergency_causes$name[emergency_causes$key == column]))
  }
  if (column %in% exposure_columns) return(exposure_text(column))
  stop("No codebook entry for column: ", column, call. = FALSE)
}
fwrite(codebook_of(emergency, describe_emergency), file.path(dir_tables, "emergency_analytic_codebook.csv"))

admission_texts <- c(
  id = "Stratum: the number of the admission in the admissions dataset",
  com = "Municipality of residence, code (INE)",
  case_date = "Day of admission",
  date = "Referent day: the day of admission or a control day",
  case = "1 on the day of admission, 0 on a control day",
  sex = "Sex: female, male or undetermined",
  age_group = "Age group of the analysis plan"
)
describe_admission <- function(name) {
  if (name %in% names(admission_texts)) return(admission_texts[[name]])
  if (name %in% names(cause_groups)) {
    return(sprintf("TRUE when the principal diagnosis is in the group %s (%s)", cause_labels[[name]],
                   icd10_ranges_text(cause_groups[[name]])))
  }
  if (name %in% exposure_columns) return(exposure_text(name))
  stop("No codebook entry for column: ", name, call. = FALSE)
}
fwrite(codebook_of(cc[, ..analytic_columns], describe_admission),
       file.path(dir_tables, "admissions_analytic_codebook.csv"))

message(sprintf(
  "emergency_analytic.csv: %s establishment-days in %s strata; admissions_analytic.csv: %s rows for %s admissions; %d checks passed",
  format(n_emergency, big.mark = ","), format(nrow(days_in_stratum), big.mark = ","),
  format(n_rows, big.mark = ","), format(n_admissions, big.mark = ","), nrow(checks)
))
