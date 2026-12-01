# 23_case_crossover_checks.R
# Checks of the case-crossover dataset, the analytic dataset with the working
# definitions of the exposure, and the codebooks.
#
# Inputs
#   Data/Derived/case_crossover.csv       from Code/21: deaths and referent days
#   Data/Derived/exposure_lagged.csv      from Code/21: exposures at lags 0 to 3
#   Data/Derived/deaths_clean.csv         from Code/20: the deaths the strata come from
#   Output/Tables/exposure_codebook.csv   from Code/13: what each exposure variable is
# Outputs, in Data/Derived
#   case_crossover_analytic.csv   one row per death and referent day, with the
#                                 heatwave, the high ozone and the compound
#                                 exposure of the working definitions at each
#                                 lag: ready for a conditional logistic model
# Outputs, in Output/Tables
#   case_crossover_checks.csv             what was verified, and the count found
#   case_crossover_controls.csv           deaths by month and number of control days
#   case_crossover_position.csv           place of the day of death among its referent days
#   case_crossover_missing_exposure.csv   missing values of each exposure at each lag
#   case_crossover_informative.csv        deaths whose referent days differ in exposure
#   case_crossover_codebook.csv           variables of the case-crossover dataset
#   exposure_lagged_codebook.csv          variables of the lagged exposures
#   case_crossover_analytic_codebook.csv  variables of the analytic dataset
#   case_crossover_analytic_fit.csv       a model fitted on the analytic dataset
#                                         in two ways, and how far they differ
#
# A check that fails stops the script, after the table of checks is written.

suppressPackageStartupMessages(library(survival))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
source(here::here("Code", "02_plot_style.R"))       # names of the cause groups

lags <- unlist(get_param("design", "lags_days"))
study_years <- get_param("study", "years")
warm_months <- get_param("study", "warm_season_months")
cause_groups <- get_param("mortality", "cause_groups")
age_labels <- unlist(get_param("mortality", "age_labels"))
heatwave_main <- get_param("models", "heatwave_main")
ozone_main <- sprintf("%s_%s_gt_p%d", get_param("air_pollution", "ozone_series_main"),
                      get_param("air_pollution", "interpolation_method_main"),
                      get_param("models", "ozone_cutoff_main"))
outcomes <- names(cause_groups)
stopifnot(identical(unlist(get_param("design", "control_strata")),
                    c("municipality", "year", "month", "day_of_week")),
          all(outcomes %in% names(cause_labels)))

cc <- fread(derived_path("case_crossover.csv"), encoding = "UTF-8")
cc[, `:=`(date = as.Date(date), case_date = as.Date(case_date))]
lagged <- fread(derived_path("exposure_lagged.csv"), encoding = "UTF-8")
lagged[, date := as.Date(date)]
deaths <- fread(derived_path("deaths_clean.csv"), encoding = "UTF-8")
stopifnot(all(outcomes %in% names(cc)), all(c("id", "com", "case_date", "date", "case") %in% names(cc)))

# ---- 1. Structure of the dataset ---------------------------------------------

n_rows <- nrow(cc)
per_death <- cc[, .(referent_days = .N, days_of_death = sum(case)), by = id]
n_deaths <- nrow(per_death)

# The days that share year, month and day of the week with each day of death:
# the referent days of a death must be all of them
calendar <- data.table(date = seq(as.Date(sprintf("%d-01-01", study_years[1])),
                                  as.Date(sprintf("%d-12-31", study_years[2])), by = "day"))
calendar[, `:=`(year = year(date), month = month(date), weekday = wday(date))]
days_in_stratum <- calendar[, .(days = .N), by = .(year, month, weekday)]
cc[, `:=`(year = year(case_date), month = month(case_date), weekday = wday(case_date))]
expected_days <- merge(unique(cc[, .(id, year, month, weekday)]), days_in_stratum,
                       by = c("year", "month", "weekday"))
expected_days <- merge(expected_days, per_death, by = "id")

# A death has one municipality, sex, age and cause: no value changes between
# two rows of the same death
setorder(cc, id, date)
attributes <- setdiff(names(cc), c("id", "case_date", "date", "case", "year", "month", "weekday"))
same_death <- cc$id[-1] == cc$id[-n_rows]
changes <- Reduce(`|`, lapply(cc[, ..attributes], function(x) {
  a <- x[-1]
  b <- x[-n_rows]
  same_death & (is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b))
}))
non_accidental_deaths <- deaths[non_accidental == TRUE, id]

checks <- list()
add_check <- function(check, found, expected) {
  checks[[length(checks) + 1]] <<- data.table(check = check, found = as.numeric(found),
                                              expected = as.numeric(expected))
}
add_check("Deaths in the dataset: the non-accidental deaths of the deaths dataset",
          sum(per_death$id %in% non_accidental_deaths), length(non_accidental_deaths))
add_check("Deaths with exactly one day of death among their referent days",
          sum(per_death$days_of_death == 1), n_deaths)
add_check("Deaths with three or four control days",
          sum(per_death$referent_days %in% 4:5), n_deaths)
add_check("Deaths whose referent days are all the days of their year, month and day of the week",
          sum(expected_days$referent_days == expected_days$days), n_deaths)
add_check("Rows whose day has the year, the month and the day of the week of the day of death",
          cc[, sum(year(date) == year & month(date) == month & wday(date) == weekday)], n_rows)
add_check("Rows whose day is a whole number of weeks from the day of death",
          cc[, sum(as.integer(date - case_date) %% 7 == 0)], n_rows)
add_check("Rows whose day is a warm-season day of the study years",
          cc[, sum(is_warm_season(date, warm_months) & year(date) >= study_years[1] &
                     year(date) <= study_years[2])], n_rows)
add_check("Rows that repeat a death and a day", sum(duplicated(cc[, .(id, date)])), 0)
add_check("Deaths with the same municipality, sex, age and cause on all their rows",
          n_deaths - uniqueN(cc$id[-1][changes]), n_deaths)
add_check("Rows whose municipality and day are in the table of lagged exposures",
          nrow(merge(cc[, .(com, date)], lagged[, .(com, date)], by = c("com", "date"))), n_rows)
add_check("Municipality-days of the table of lagged exposures that are a referent day",
          nrow(merge(unique(cc[, .(com, date)]), lagged[, .(com, date)], by = c("com", "date"))),
          nrow(lagged))
checks <- rbindlist(checks)
checks[, passed := found == expected]
fwrite(checks, file.path(dir_tables, "case_crossover_checks.csv"))
if (!all(checks$passed)) {
  stop("The case-crossover dataset fails:\n  ", paste(checks[passed == FALSE, check], collapse = "\n  "),
       call. = FALSE)
}

# ---- 2. Control days ---------------------------------------------------------

month_names <- c("January", "February", "March", "April", "May", "June", "July", "August",
                 "September", "October", "November", "December")
controls <- merge(per_death, unique(cc[, .(id, month)]), by = "id")
controls <- controls[, .(deaths = .N), keyby = .(month, control_days = referent_days - 1L)]
controls[, month_name := month_names[month]]
controls <- controls[order(match(month, warm_months), control_days), .(month, month_name, control_days, deaths)]
fwrite(controls, file.path(dir_tables, "case_crossover_controls.csv"))

# The day of death is as often the first as the last of its referent days when
# deaths do not pile up at one end of the month
cc[, position := rowid(id)]                          # the rows are sorted by death and day
position <- merge(cc[case == 1, .(id, position)], per_death[, .(id, referent_days)], by = "id")
position <- position[, .(deaths = .N), keyby = .(referent_days, position)]
position[, share_pct := 100 * deaths / sum(deaths), by = referent_days]
fwrite(position, file.path(dir_tables, "case_crossover_position.csv"))

# ---- 3. Sets of referent days ------------------------------------------------

# All the deaths of a municipality, year, month and day of the week have the
# same referent days. `days` has one row per municipality-day that is a
# referent day, with its set and the rows of the dataset that use it.
cc[, set := .GRP, by = .(com, year, month, weekday)]
days <- cc[, c(list(set = set[1], rows = .N), lapply(.SD, sum)), by = .(com, date), .SDcols = outcomes]
setnames(days, outcomes, paste0("rows_", outcomes))
stopifnot(nrow(days) == nrow(lagged))
days <- merge(days, lagged, by = c("com", "date"))
setorder(days, set, date)
deaths_by_set <- cc[case == 1, lapply(.SD, sum), keyby = set, .SDcols = outcomes]
n_sets <- nrow(deaths_by_set)
stopifnot(identical(deaths_by_set$set, sort(unique(days$set))),
          sum(deaths_by_set$non_accidental) == n_deaths)

# Deaths of each outcome in the sets that meet a condition (one value per set,
# in the order of deaths_by_set)
deaths_where <- function(condition) {
  vapply(outcomes, function(outcome) sum(deaths_by_set[[outcome]][condition]), numeric(1))
}
total_deaths <- deaths_where(rep(TRUE, n_sets))

# ---- 4. Missing values of the lagged exposures --------------------------------

exposure_columns <- setdiff(names(lagged), c("com", "date"))
stopifnot(all(grepl("_lag[0-9]+$", exposure_columns)))
missing_exposure <- rbindlist(lapply(exposure_columns, function(column) {
  absent <- is.na(days[[column]])
  sets_with_gap <- unique(days$set[absent])
  data.table(
    variable = sub("_lag[0-9]+$", "", column), lag = as.integer(sub("^.*_lag", "", column)),
    municipality_days = sum(absent), rows = sum(days$rows[absent]),
    deaths = sum(deaths_by_set$non_accidental[deaths_by_set$set %in% sets_with_gap])
  )
}))
fwrite(missing_exposure, file.path(dir_tables, "case_crossover_missing_exposure.csv"))

# ---- 5. Deaths that tell something about each exposure ------------------------

# A death is informative for an exposure when the exposure is not the same on
# all its referent days. Counted for every heatwave indicator, every
# high-ozone flag and the compound exposure of the working definitions, at
# every lag and for every cause group.
binary_exposures <- c(grep("^hw_", exposure_columns, value = TRUE),
                      grep("_gt_p[0-9]+_lag[0-9]+$", exposure_columns, value = TRUE))
stopifnot(all(unlist(lapply(binary_exposures, function(column) days[[column]])) %in% c(0L, 1L, NA)),
          all(paste0(c(heatwave_main, ozone_main), "_lag", rep(lags, each = 2)) %in% binary_exposures))
informative_row <- function(exposure, kind, lag, value, exposed) {
  varies <- varies_within(value, days$set)
  stopifnot(identical(varies$set, deaths_by_set$set))
  rows_exposed <- vapply(outcomes, function(outcome) {
    weights <- days[[paste0("rows_", outcome)]]
    100 * sum(weights[exposed & !is.na(exposed)]) / sum(weights[!is.na(exposed)])
  }, numeric(1))
  data.table(
    outcome = outcomes, exposure = exposure, kind = kind, lag = lag, deaths = total_deaths,
    deaths_with_exposure = deaths_where(!is.na(varies$varies)),
    deaths_informative = deaths_where(varies$varies & !is.na(varies$varies)),
    referent_days_exposed_pct = rows_exposed
  )
}
informative <- rbindlist(c(
  lapply(binary_exposures, function(column) {
    informative_row(sub("_lag[0-9]+$", "", column),
                    if (grepl("^hw_", column)) "heatwave" else "high ozone",
                    as.integer(sub("^.*_lag", "", column)), days[[column]], days[[column]] == 1)
  }),
  lapply(lags, function(k) {
    category <- compound_category(days[[paste0(heatwave_main, "_lag", k)]],
                                  days[[paste0(ozone_main, "_lag", k)]])
    informative_row(paste(heatwave_main, ozone_main, sep = " + "), "compound, working definitions", k,
                    as.character(category), category != "E00")
  })
))
informative[, informative_pct := 100 * deaths_informative / deaths_with_exposure]
setcolorder(informative, c("outcome", "exposure", "kind", "lag", "deaths", "deaths_with_exposure",
                           "deaths_informative", "informative_pct"))
informative <- informative[order(match(outcome, outcomes), match(kind, c("heatwave", "high ozone")),
                                 exposure, lag)]
stopifnot(informative[, all(deaths_informative <= deaths_with_exposure & deaths_with_exposure <= deaths)])
fwrite(informative, file.path(dir_tables, "case_crossover_informative.csv"))

# ---- 6. Analytic dataset with the working definitions -------------------------

# The case-crossover dataset with, at each lag, the heatwave indicator and the
# high-ozone flag of the working definitions and the category of the compound
# exposure. Any other definition is joined in the same way, from the table of
# lagged exposures.
position_in_lagged <- lagged[cc, on = .(com, date), which = TRUE]
stopifnot(!anyNA(position_in_lagged))
analytic <- cc[, c("id", "com", "case_date", "date", "case", "sex", "age_group", outcomes), with = FALSE]
for (k in lags) {
  heatwave <- lagged[[paste0(heatwave_main, "_lag", k)]][position_in_lagged]
  ozone <- lagged[[paste0(ozone_main, "_lag", k)]][position_in_lagged]
  set(analytic, j = paste0("heatwave_lag", k), value = heatwave)
  set(analytic, j = paste0("high_ozone_lag", k), value = ozone)
  set(analytic, j = paste0("compound_lag", k), value = as.character(compound_category(heatwave, ozone)))
}
setorder(analytic, id, date)
fwrite(analytic, file.path(dir_derived, "case_crossover_analytic.csv"))

# ---- 7. Codebooks ------------------------------------------------------------

codebook_of <- function(data, describe) {
  data.table(variable = names(data), description = vapply(names(data), describe, ""),
             values = vapply(data, describe_values, ""),
             missing = vapply(data, function(x) sum(is.na(x)), integer(1)))
}
design_texts <- c(
  id = "Stratum: the number of the death in the deaths dataset",
  com = "Municipality of residence, code (INE)",
  case_date = "Date of death",
  date = "Referent day: the day of death or a control day",
  case = "1 on the day of death, 0 on a control day"
)
describe_design <- function(name) {
  if (name %in% names(design_texts)) return(design_texts[[name]])
  describe_death_variable(name, cause_groups, cause_labels, age_labels)
}
cc_columns <- setdiff(names(cc), c("year", "month", "weekday", "set", "position"))
fwrite(codebook_of(cc[, ..cc_columns], describe_design),
       file.path(dir_tables, "case_crossover_codebook.csv"))

exposure_texts <- fread(file.path(dir_tables, "exposure_codebook.csv"), encoding = "UTF-8")
describe_lagged <- function(name) {
  if (name == "com") return("Municipality, code (INE)")
  if (name == "date") return("Referent day of at least one death")
  base <- sub("_lag[0-9]+$", "", name)
  k <- as.integer(sub("^.*_lag", "", name))
  text <- exposure_texts[variable == base, description]
  if (length(text) != 1) stop("No codebook entry for column: ", name, call. = FALSE)
  if (k == 0) paste0(text, ". Same day") else {
    sprintf("%s. %d day%s before", text, k, if (k == 1) "" else "s")
  }
}
fwrite(codebook_of(lagged, describe_lagged), file.path(dir_tables, "exposure_lagged_codebook.csv"))

describe_analytic <- function(name) {
  k <- suppressWarnings(as.integer(sub("^.*_lag", "", name)))
  when <- if (is.na(k)) "" else if (k == 0) "on the same day" else {
    sprintf("%d day%s before", k, if (k == 1) "" else "s")
  }
  if (grepl("^heatwave_lag", name)) {
    return(sprintf("Heatwave day (1/0) %s: working definition %s", when, heatwave_main))
  }
  if (grepl("^high_ozone_lag", name)) {
    return(sprintf("High-ozone day (1/0) %s: working definition %s", when, ozone_main))
  }
  if (grepl("^compound_lag", name)) {
    return(sprintf("Compound exposure %s: E00 neither, E10 heatwave only, E01 high ozone only, E11 both",
                   when))
  }
  describe_design(name)
}
fwrite(codebook_of(analytic, describe_analytic),
       file.path(dir_tables, "case_crossover_analytic_codebook.csv"))

# ---- 8. A model on the analytic dataset ---------------------------------------

# The compound model of the working definitions at the main lag, for the
# non-accidental deaths, fitted in two ways: with survival::clogit on the rows
# of the analytic dataset, as its reader would fit it, and with the functions
# that the models of Code/30 use (deaths of the same municipality and day
# collapsed into one weighted row). The two must give the same coefficients.
# The estimates themselves are the subject of deliverable 3.
lag_main <- get_param("models", "lag_main")
same_coefficients <- 1e-6                            # largest difference of a log odds ratio
model_rows <- analytic[non_accidental == TRUE]
model_rows[, compound := factor(get(paste0("compound_lag", lag_main)),
                                levels = c("E00", "E10", "E01", "E11"))]
stopifnot(!anyNA(model_rows$compound))
direct <- clogit(case ~ compound + strata(id), data = model_rows)
collapsed <- prepare_model_data(cc, lagged, "non_accidental", "all", age_labels)
weighted <- fit_conditional_logit(
  attach_compound_exposure(collapsed, lagged, heatwave_main, ozone_main, lag_main),
  c("e10", "e01", "e11")
)
difference <- max(abs(unname(coef(direct)) - unname(coef(weighted))))
on_day_of_death <- model_rows[case == 1, .N, keyby = compound]
model_check <- data.table(
  item = c("Lag of the exposure, days", "Deaths (strata) in the model", "Rows in the model",
           paste("Deaths on a day in category", on_day_of_death$compound),
           "Coefficients estimated", "Largest difference between the two fits, log odds ratio"),
  value = c(lag_main, direct$nevent, direct$n, on_day_of_death$N, length(coef(direct)), difference)
)
fwrite(model_check, file.path(dir_tables, "case_crossover_analytic_fit.csv"))
stopifnot(direct$nevent == weighted$n_deaths, direct$nevent == n_deaths, !anyNA(coef(direct)),
          difference < same_coefficients)

message(sprintf(
  "%s deaths in %s sets of referent days; %d checks passed; case_crossover_analytic.csv: %s rows, %d columns",
  format(n_deaths, big.mark = ","), format(n_sets, big.mark = ","), nrow(checks),
  format(nrow(analytic), big.mark = ","), ncol(analytic)
))
print(informative[outcome == "non_accidental" & exposure %in% c(heatwave_main, ozone_main) |
                    outcome == "non_accidental" & kind == "compound, working definitions",
                  .(exposure, lag, deaths_informative, informative_pct, referent_days_exposed_pct)])
