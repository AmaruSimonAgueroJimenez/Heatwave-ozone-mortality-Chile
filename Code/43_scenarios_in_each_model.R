# 43_scenarios_in_each_model.R
# Every scenario of the compound exposure in each of the three models of
# deliverable 3, for every cause of death: by age group, without the days with
# few death records, before the pandemic, and at each lag. Deliverable 3 fits
# the 45 scenarios of script 32 (heatwave definition and ozone cut-off) with
# the three models of script 33, at one lag, to the deaths of all ages on every
# study day. Here the same scenarios and models are fitted
#   age            to the deaths of each age group of age_groups: groups
#   flagged_days   without the days with few death records (script 22)
#   period         to the deaths before sensitivity: pandemic_start
#   lag            with the exposure of each of the other lags of design: lags_days
# so that the vulnerability by age, the sensitivity analyses and the lag
# structure of deliverable 4 can be read for every exposure and every model,
# and not only for the working definitions and the model of the plan.
#
# Inputs
#   Data/Derived/case_crossover.csv        (script 21), the deaths of each day
#   Data/Derived/exposure_2009_2020.csv    (script 13)
#   Output/Tables/scenario_definitions.csv (script 32)
#   Output/Tables/mortality_deficit_days.csv   (script 22), the days with few records
#   as checks:
#   Output/Tables/selection_scenario_causes.csv, selection_scenario_causes_burden.csv   (script 33)
#   Output/Tables/scenario_effects.csv, scenario_burden.csv                             (script 32)
#   Output/Tables/sensitivity_flagged_days.csv, sensitivity_period.csv                  (script 40)
#   Output/Tables/age_groups_models.csv, age_groups_burden.csv                          (script 42)
# Outputs
#   Output/Tables/age_groups_scenarios.csv                 every scenario and model, by age group
#   Output/Tables/age_groups_scenarios_burden.csv          the deaths attributable to each of them
#   Output/Tables/age_groups_scenarios_heterogeneity.csv   the age groups of a set against one another
#   Output/Tables/sensitivity_scenarios.csv                every scenario and model, with all the days,
#                                                          without the days with few records and before
#                                                          the pandemic
#   Output/Tables/lags_scenarios.csv                       every scenario and model, at each lag
#   Output/Tables/lags_scenarios_burden.csv                the deaths attributable to each of them
#
# Models: those of script 33, with the functions of Code/01_functions.R
# (fit_daily_models()), as each study specifies them (column model):
#   ma      case_crossover, without covariates: the conditional logistic
#           regression of the plan and of Ma and others (2025)
#   hu      two_stage, with the covariates of selection: covariates: the model
#           of Hu and others (2025)
#   other   case_time_series, without covariates: the model chosen in
#           deliverable 3
# For municipality m and day t of the warm seasons, the deaths Y_mt and the
# categories E10, E01, E11 of the scenario on the day whose exposure is used:
#   case_crossover     Y_mt of a stratum (municipality, year, month, day of the
#                      week), given their total, multinomial with probabilities
#                      proportional to exp(b'E_mt)
#   case_time_series   the same with strata of municipality, year and month,
#                      and the day of the week among the terms; standard errors
#                      multiplied by the square root of the dispersion
#   two_stage          log E(Y_mt) = b_m'E_mt + season + ns(day of the season)
#                                    + day of the week + g_m'Z_mt in each
#                      municipality, then b_m ~ N(b, S_m + Psi)
# A conditional model has an estimate when every category has deaths; the
# two-stage model when every municipality has deaths in the three categories.
# A fit without a finite estimate is recorded as not estimable, with the
# reason. enough_deaths says whether every category has at least scenarios:
# min_deaths_per_category deaths: the reports draw a fit only then.
#
# Days. The three models of a fit use the same days, so that they differ in
# the model and not in the deaths:
#   flagged_days   the days of the strata of the case-crossover design
#                  (year, month and day of the week) that hold a day with few
#                  records are left out, as in script 40: no day of death and
#                  no referent day is one of them
#   period         the days from sensitivity: pandemic_start on are left out
#   lag            at a lag of k days the exposure of the first k days of the
#                  study is not known: the days of their strata are left out,
#                  as the case-crossover dataset of script 21 does
#
# Heterogeneity between age groups: for every cause, scenario and model, the
# age groups of each set of age_groups: sets marked `partition` hold different
# deaths, so their estimates are independent; heterogeneity_q() compares the
# log odds ratio of each category and the REOI among the groups with enough
# deaths, as script 42 does for two exposures.
#
# Burden: excess and attributable deaths with the odds ratios of each fit
# (model_burden()), on the deaths of the age group or with the days of the
# lag; not for the fits on part of the days, whose deaths are not those of the
# study period.
#
# The script stops if its fits
#   with all the days and all ages differ from those of script 33 (every cause,
#     scenario, design and set of covariates), or their burden from its burden
#   of an age group, without the days with few records, before the pandemic or
#     at another lag differ, in the model of the plan, from those of scripts
#     42, 40 and 32 where every category has enough deaths
#   or if the deaths of the age groups of a partition do not add up to those
#     of all ages.

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

started <- Sys.time()
elapsed <- function() sprintf("%.0f s", as.numeric(difftime(Sys.time(), started, units = "secs")))

conf_level <- get_param("models", "conf_level")
lag_main <- get_param("models", "lag_main")
lags <- unlist(get_param("design", "lags_days"))
heatwave_main <- get_param("models", "heatwave_main")
method_main <- get_param("air_pollution", "interpolation_method_main")
ozone_flag_main <- paste0(get_param("air_pollution", "ozone_series_main"), "_", method_main,
                          "_gt_p", get_param("models", "ozone_cutoff_main"))
min_deaths <- get_param("scenarios", "min_deaths_per_category")
age_labels <- unlist(get_param("mortality", "age_labels"))
selection <- get_param("selection")
covariates <- unlist(selection$covariates)
spline_df <- selection$covariate_spline_df
outcomes <- unlist(get_param("scenario_models", "outcomes"))
burden_outcomes <- unlist(get_param("burden", "outcomes"))
pandemic_start <- as.Date(get_param("sensitivity", "pandemic_start"))
municipalities <- study_municipalities()
categories <- c("e10", "e01", "e11")
z <- stats::qnorm(1 - (1 - conf_level) / 2)
stopifnot(length(outcomes) >= 1, anyDuplicated(outcomes) == 0,
          all(outcomes %in% names(get_param("mortality", "cause_groups"))),
          lag_main %in% lags, length(covariates) >= 1, spline_df >= 2, min_deaths >= 1,
          !is.na(pandemic_start))

# The designs and the sets of covariates of script 33, and the model of each study
designs <- c("case_crossover", "two_stage", "case_time_series")
adjusted_name <- paste(covariates, collapse = "_")
models <- data.table(model = c("ma", "hu", "other"), design = designs, adjusted = c(FALSE, TRUE, FALSE))
every_model <- CJ(design = designs, adjusted = c(FALSE, TRUE), sorted = FALSE)
adjustment_of <- function(adjusted) ifelse(adjusted, adjusted_name, "none")

# ---- 1. Age groups ---------------------------------------------------------------

age_rules <- get_param("age_groups")
groups <- rbindlist(lapply(age_rules$groups, function(g) {
  stopifnot(!is.null(g$label), !is.null(g$from))
  data.table(age_group = as.character(g$label), age_from = as.integer(g$from),
             age_to = if (is.null(g$to)) NA_integer_ else as.integer(g$to))
}))
stopifnot(nrow(groups) > 0, anyDuplicated(groups$age_group) == 0, !"all" %in% groups$age_group)
partitions <- Filter(function(set) isTRUE(set$partition), age_rules$sets)
stopifnot(length(partitions) >= 1, all(unlist(lapply(partitions, `[[`, "groups")) %in% groups$age_group))
in_group <- function(age, label) {
  if (label == "all") return(rep(TRUE, length(age)))
  g <- groups[age_group == label]
  age >= g$age_from & (is.na(g$age_to) | age <= g$age_to)
}

# ---- 2. Days, exposure at each lag and covariates ---------------------------------

definitions <- fread(file.path(dir_tables, "scenario_definitions.csv"), encoding = "UTF-8")
scenarios <- definitions[, .(heatwave, ozone, working)]
stopifnot(nrow(scenarios) > 1, anyDuplicated(scenarios[, .(heatwave, ozone)]) == 0,
          sum(scenarios$working) == 1,
          scenarios[working == TRUE, heatwave == heatwave_main & ozone == ozone_flag_main])
heatwaves <- unique(scenarios$heatwave)
ozone_flags <- unique(scenarios$ozone)
covariate_series <- paste0(covariates, "_", method_main)
variables <- c(heatwaves, ozone_flags, covariate_series)
exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8",
                  select = c("com", "date", "year", "in_study_period", "warm_season", variables))
exposure[, date := as.Date(date)]
shifted <- lagged_exposure(exposure[, c("com", "date", variables), with = FALSE], variables, lags)
days <- merge(exposure[in_study_period == TRUE & warm_season == TRUE, .(com, date, year)], shifted,
              by = c("com", "date"))
setorder(days, com, date)
rm(exposure, shifted)
codes <- sort(unique(days$com))
n_municipalities <- length(codes)
dates <- days[com == codes[1], date]
n_days <- nrow(days)
stopifnot(setequal(codes, municipalities$code), n_days == n_municipalities * length(dates),
          all(days$date == rep(dates, times = n_municipalities)),
          all(days$year == data.table::year(days$date)))

# Dates whose exposure or covariates are not known at a lag, and the dates of
# the strata of the case-crossover design (year, month and day of the week)
# that hold one of them: those are left out at that lag, in every model
block <- paste(data.table::year(dates), data.table::month(dates), data.table::wday(dates))
whole_blocks <- function(left_out) block %in% block[left_out]
known <- lapply(setNames(lags, lags), function(k) {
  missing_value <- !stats::complete.cases(days[, paste0(variables, "_lag", k), with = FALSE])
  !whole_blocks(dates %in% days$date[missing_value])
})
if (!all(known[[as.character(lag_main)]])) {
  stop("The exposure or a covariate of a study day is not known at lag ", lag_main, ".", call. = FALSE)
}
for (k in lags) {
  if (mean(known[[as.character(k)]]) < 0.95) {
    stop("At lag ", k, " the exposure or a covariate is not known on ", sum(!known[[as.character(k)]]),
         " of the ", length(dates), " dates (with the dates of their strata).", call. = FALSE)
  }
}

# The three exposed categories of a scenario, `lag` days before each day
category_matrix <- function(heatwave, ozone, lag) {
  category <- compound_category(days[[paste0(heatwave, "_lag", lag)]], days[[paste0(ozone, "_lag", lag)]])
  cbind(e10 = as.integer(category == "E10"), e01 = as.integer(category == "E01"),
        e11 = as.integer(category == "E11"))
}
exposure_of <- lapply(setNames(lags, lags), function(k) {
  lapply(seq_len(nrow(scenarios)), function(i) category_matrix(scenarios$heatwave[i], scenarios$ozone[i], k))
})
# The same days as script 32 counts for each scenario
counted <- t(vapply(exposure_of[["0"]], colSums, numeric(3)))
stopifnot(0 %in% lags, all(counted == as.matrix(definitions[, .(days_e10, days_e01, days_e11)])),
          all(definitions$municipality_days == n_days))

# Covariates at a lag: natural cubic splines with knots at equally spaced
# quantiles of the study days, the same basis in every municipality and model
# (as in script 33). The days without a value are not used by any model.
covariate_terms_at <- function(k) {
  do.call(cbind, lapply(covariates, function(covariate) {
    value <- days[[paste0(covariate, "_", method_main, "_lag", k)]]
    has_value <- !is.na(value)
    knots <- unname(stats::quantile(value[has_value], seq_len(spline_df - 1) / spline_df))
    basis <- spline_basis(value[has_value], knots, range(value[has_value]), paste0(covariate, "_s"))
    terms <- matrix(0, n_days, ncol(basis), dimnames = list(NULL, colnames(basis)))
    terms[has_value, ] <- basis
    terms
  }))
}
settings <- lapply(setNames(lags, lags), function(k) {
  daily_models_setting(days[, .(com, date)], covariate_terms_at(k), selection$time_df_per_month)
})
stopifnot(all(vapply(settings, function(s) identical(s$dates, dates) && identical(s$codes, codes), logical(1))))

# ---- 3. Deaths of each day, by cause and age group --------------------------------

cc <- fread(derived_path("case_crossover.csv"), encoding = "UTF-8",
            select = c("com", "case_date", "case", "age_years", "age_group", outcomes))
cc[, case_date := as.Date(case_date)]
cc <- cc[case == 1]
stopifnot(!anyNA(cc$age_years), all(age_labels %in% groups$age_group))
for (label in age_labels) stopifnot(identical(in_group(cc$age_years, label), cc$age_group == label))
group_labels <- c("all", groups$age_group)
deaths <- lapply(setNames(outcomes, outcomes), function(outcome) {
  of_cause <- cc[select_case_rows(cc, outcome, "all", age_labels)]
  lapply(setNames(group_labels, group_labels), function(group) {
    case_rows <- of_cause[in_group(age_years, group)]
    x <- merge(days[, .(com, date)], case_rows[, .(deaths = .N), by = .(com, date = case_date)],
               by = c("com", "date"), all.x = TRUE)
    x[is.na(deaths), deaths := 0L]
    setorder(x, com, date)
    stopifnot(sum(x$deaths) == nrow(case_rows), all(x$com == days$com), all(x$date == days$date))
    x$deaths
  })
})
rm(cc)
# The groups of a partition add up to all ages, day by day
for (set in partitions) {
  for (outcome in outcomes) {
    stopifnot(all(Reduce(`+`, deaths[[outcome]][unlist(set$groups)]) == deaths[[outcome]][["all"]]))
  }
}

# ---- 4. What is fitted -------------------------------------------------------------

# Days with few death records (script 22) and the dates left out with them
flagged_days <- as.Date(fread(file.path(dir_tables, "mortality_deficit_days.csv"), encoding = "UTF-8")$date)
stopifnot(length(flagged_days) > 0, !anyNA(flagged_days), all(flagged_days %in% dates),
          any(dates < pandemic_start), any(dates >= pandemic_start))
date_rules <- list(all = rep(TRUE, length(dates)), without_flagged_days = !whole_blocks(dates %in% flagged_days),
                   before_pandemic = dates < pandemic_start)
other_lags <- setdiff(lags, lag_main)
variants <- rbind(
  data.table(analysis = "complete", variant = "complete", age_group = "all", lag = lag_main, dates = "all"),
  data.table(analysis = "age", variant = groups$age_group, age_group = groups$age_group, lag = lag_main,
             dates = "all"),
  data.table(analysis = "flagged_days", variant = "without_flagged_days", age_group = "all", lag = lag_main,
             dates = "without_flagged_days"),
  data.table(analysis = "period", variant = "before_pandemic", age_group = "all", lag = lag_main,
             dates = "before_pandemic"),
  data.table(analysis = "lag", variant = paste0("lag", other_lags), age_group = "all", lag = other_lags,
             dates = "all")
)
stopifnot(anyDuplicated(variants$variant) == 0)
keep_of <- function(v) date_rules[[variants$dates[v]]] & known[[as.character(variants$lag[v])]]
# With all the days every design and set of covariates is fitted, to compare
# with script 33; elsewhere, the model of each study
models_of <- function(v) if (variants$analysis[v] == "complete") every_model else models[, .(design, adjusted)]

# ---- 5. First stage without exposure ------------------------------------------------

# The two-stage model starts from its fit without the exposure terms, which is
# the same for every scenario. It is fitted for the deaths and dates with a
# scenario that has deaths in the three categories in every municipality; a
# municipality with a warm season without deaths has no finite level for that
# season, and the model cannot be fitted: its rows say so.
groups_of_jobs <- CJ(variant = seq_len(nrow(variants)), outcome = outcomes, sorted = FALSE)
null_models <- run_parallel(seq_len(nrow(groups_of_jobs)), function(g) {
  v <- groups_of_jobs$variant[g]
  y <- deaths[[groups_of_jobs$outcome[g]]][[variants$age_group[v]]]
  keep <- keep_of(v)
  rows <- rep(keep, times = n_municipalities)
  lag <- as.character(variants$lag[v])
  pooled_somewhere <- any(vapply(exposure_of[[lag]], function(E) {
    all(rowsum(E[rows, , drop = FALSE] * y[rows], days$com[rows]) > 0)
  }, logical(1)))
  if (!pooled_somewhere) return(list())
  needed <- unique(models_of(v)[design == "two_stage", adjusted])
  lapply(setNames(needed, as.character(needed)), function(adjusted) {
    tryCatch(daily_first_stage(settings[[lag]], y, NULL, adjusted, keep), error = function(e) conditionMessage(e))
  })
}, "First stage without exposure")
message("First stage without exposure fitted: ", elapsed())

# ---- 6. Every scenario in each model ------------------------------------------------

jobs <- CJ(group = seq_len(nrow(groups_of_jobs)), scenario = seq_len(nrow(scenarios)), sorted = FALSE)
with_burden <- c("complete", "age", "lag")
fit_job <- function(job) {
  g <- jobs$group[job]
  i <- jobs$scenario[job]
  v <- groups_of_jobs$variant[g]
  outcome <- groups_of_jobs$outcome[g]
  lag <- as.character(variants$lag[v])
  y <- deaths[[outcome]][[variants$age_group[v]]]
  E <- exposure_of[[lag]][[i]]
  fitted <- fit_daily_models(settings[[lag]], y, E, models_of(v), keep_of(v), conf_level,
                             null_two_stage = null_models[[g]], strict = FALSE)
  label <- data.table(variant = variants$variant[v], outcome = outcome, heatwave = scenarios$heatwave[i],
                      ozone = scenarios$ozone[i])
  burden <- NULL
  if (variants$analysis[v] %in% with_burden && any(fitted$estimable)) {
    # The days of every category at this lag; a day whose exposure is not known has none
    category <- c("e00", categories)[1 + drop(E %*% seq_along(categories))]
    cells <- burden_cells(data.table(com = days$com, date = days$date, year = days$year,
                                     category = category, deaths = y))
    burden <- rbindlist(lapply(which(fitted$estimable), function(k) {
      f <- fitted[k]
      beta <- c(e10 = f$log_or_e10, e01 = f$log_or_e01, e11 = f$log_or_e11)
      covariance <- matrix(c(f$se_e10^2, f$cov_e10_e01, f$cov_e10_e11,
                             f$cov_e10_e01, f$se_e01^2, f$cov_e01_e11,
                             f$cov_e10_e11, f$cov_e01_e11, f$se_e11^2),
                           3, 3, dimnames = list(categories, categories))
      estimated <- model_burden(cells, beta, covariance, conf_level)
      cbind(label[rep(1, nrow(estimated))], design = f$design, adjusted = f$adjusted, estimated,
            deaths_total = sum(y))
    }))
  }
  list(fit = cbind(label[rep(1, nrow(fitted))], fitted), burden = burden)
}
fitted_jobs <- run_parallel(seq_len(nrow(jobs)), fit_job, "Scenario fit")
fit <- rbindlist(lapply(fitted_jobs, `[[`, "fit"), fill = TRUE)
burden <- rbindlist(lapply(fitted_jobs, `[[`, "burden"), fill = TRUE)
rm(fitted_jobs)
fit <- merge(fit, variants[, .(variant, analysis, age_group, lag)], by = "variant", sort = FALSE)
burden <- merge(burden, variants[, .(variant, analysis, age_group, lag)], by = "variant", sort = FALSE)
fit[, `:=`(adjustment = adjustment_of(adjusted),
           enough_deaths = deaths_e10 >= min_deaths & deaths_e01 >= min_deaths & deaths_e11 >= min_deaths)]
burden[, adjustment := adjustment_of(adjusted)]
n_fits <- length(outcomes) * nrow(scenarios) * (nrow(every_model) + (nrow(variants) - 1) * nrow(models))
stopifnot(nrow(fit) == n_fits,
          anyDuplicated(fit[, .(variant, outcome, design, adjustment, heatwave, ozone)]) == 0,
          fit[estimable == TRUE, !anyNA(or_e11) && all(is.finite(c(se_e10, se_e01, se_e11)))],
          fit[estimable == FALSE, all(is.na(or_e11))],
          # A conditional model with enough deaths in every category has its estimate
          fit[enough_deaths == TRUE & design != "two_stage", all(estimable)],
          # A model that was fitted and has no estimate says why
          fit[estimable == FALSE & design != "two_stage" & deaths_e10 > 0 & deaths_e01 > 0 & deaths_e11 > 0,
              !anyNA(fit_warnings)],
          nrow(burden) == fit[estimable == TRUE & analysis %in% with_burden, .N] * (length(categories) + 1),
          !anyNA(burden$excess), !anyNA(burden$attributable))
message(sprintf("Scenarios fitted: %d fits, %d with an estimate, %d with enough deaths in every category: %s",
                nrow(fit), fit[estimable == TRUE, .N], fit[estimable == TRUE & enough_deaths == TRUE, .N],
                elapsed()))

# ---- 7. Checks against the other scripts ----------------------------------------------

# Largest difference between two sets of estimates of the same fits, in units
# of the standard error: two programs stop their iterations at different points
in_standard_errors <- function(d) {
  d[, max(abs(log_or_e10 - log(or_e10_other)) / se_e10, abs(log_or_e01 - log(or_e01_other)) / se_e01,
          abs(log_or_e11 - log(or_e11_other)) / se_e11,
          abs(reoi - reoi_other) / ((reoi_high - reoi_low) / (2 * z)))]
}
same_deaths <- function(d) {
  d[, all(deaths == deaths_other & deaths_e10 == deaths_e10_other & deaths_e01 == deaths_e01_other &
            deaths_e11 == deaths_e11_other)]
}
others <- function(d, columns) {
  setnames(d, columns, paste0(columns, "_other"))
  d
}
compared <- c("deaths", "deaths_e10", "deaths_e01", "deaths_e11", "or_e10", "or_e01", "or_e11", "reoi")
plan <- fit[design == "case_crossover" & adjusted == FALSE]

# With all the days and all ages: the fits of script 33, the same program
script_33 <- fread(file.path(dir_tables, "selection_scenario_causes.csv"), encoding = "UTF-8")
complete <- merge(fit[analysis == "complete"], script_33[outcome %in% outcomes],
                  by = c("outcome", "design", "adjustment", "heatwave", "ozone"), suffixes = c("", "_33"))
stopifnot(nrow(complete) == fit[analysis == "complete", .N],
          nrow(complete) == script_33[outcome %in% outcomes, .N],
          all(complete$estimable == complete$estimable_33))
for (column in c("deaths", "deaths_e00", "deaths_e10", "deaths_e01", "deaths_e11", "municipalities_estimable")) {
  stopifnot(all(complete[[column]] == complete[[paste0(column, "_33")]]))
}
for (column in c(paste0("log_or_", categories), paste0("se_", categories), "reoi", "reoi_low", "reoi_high")) {
  stopifnot(isTRUE(all.equal(complete[estimable == TRUE][[column]],
                             complete[estimable == TRUE][[paste0(column, "_33")]], tolerance = 1e-8)))
}
burden_33 <- fread(file.path(dir_tables, "selection_scenario_causes_burden.csv"), encoding = "UTF-8")
complete_burden <- merge(burden[analysis == "complete"], burden_33[outcome %in% outcomes],
                         by = c("outcome", "design", "adjustment", "heatwave", "ozone", "category"),
                         suffixes = c("", "_33"))
stopifnot(nrow(complete_burden) == burden[analysis == "complete", .N],
          nrow(complete_burden) == burden_33[outcome %in% outcomes, .N],
          all(complete_burden$exposure_days == complete_burden$exposure_days_33),
          all(complete_burden$observed == complete_burden$observed_33))
for (column in c("expected", "excess", "excess_low", "excess_high", "attributable")) {
  stopifnot(isTRUE(all.equal(complete_burden[[column]], complete_burden[[paste0(column, "_33")]],
                             tolerance = 1e-8)))
}
message("With all the days and all ages: the fits and the burden of script 33.")

# By age group: the model of the plan is the compound model of script 42, for
# its two exposures
script_42 <- fread(file.path(dir_tables, "age_groups_models.csv"), encoding = "UTF-8")[
  lag == lag_main & age_group != "all" & outcome %in% outcomes]
script_42[, `:=`(variant = age_group, reoi = estimate_reoi)]
by_age <- merge(plan[analysis == "age"],
                others(script_42[, c("variant", "outcome", "heatwave", "ozone", "estimable", compared), with = FALSE],
                       c("estimable", compared)),
                by = c("variant", "outcome", "heatwave", "ozone"))
stopifnot(nrow(by_age) == nrow(script_42), nrow(by_age) > 0, same_deaths(by_age),
          by_age[enough_deaths == TRUE, all(estimable_other)])
age_difference <- in_standard_errors(by_age[enough_deaths == TRUE])
burden_42 <- fread(file.path(dir_tables, "age_groups_burden.csv"), encoding = "UTF-8")[
  lag == lag_main & age_group != "all" & outcome %in% outcomes & enough_deaths == TRUE]
burden_42[, variant := age_group]
age_burden <- merge(burden[analysis == "age" & design == "case_crossover" & adjusted == FALSE],
                    burden_42, by = c("variant", "outcome", "heatwave", "ozone", "category"),
                    suffixes = c("", "_other"))
stopifnot(nrow(age_burden) == nrow(burden_42), nrow(age_burden) > 0,
          age_burden[, all(exposure_days == exposure_days_other & observed == observed_other)],
          age_burden[, max(abs(expected - expected_other) / pmax(1, expected))] < 1e-8)
age_burden_difference <- age_burden[, max(abs(excess - excess_other) / ((excess_high - excess_low) / (2 * z)))]

# Without the days with few records, and before the pandemic: script 40
restricted_difference <- vapply(c(flagged_days = "sensitivity_flagged_days.csv", period = "sensitivity_period.csv"),
                                function(file) {
  script_40 <- fread(file.path(dir_tables, file), encoding = "UTF-8")[
    lag == lag_main & variant != "all" & outcome %in% outcomes]
  script_40[, reoi := estimate_reoi]
  mine <- plan[analysis == sub("\\.csv$", "", sub("^sensitivity_", "", file))]
  same <- merge(mine, others(script_40[, c("outcome", "heatwave", "ozone", "estimable", compared), with = FALSE],
                             c("estimable", compared)),
                by = c("outcome", "heatwave", "ozone"))
  stopifnot(nrow(same) == nrow(script_40), nrow(same) > 0, same_deaths(same),
            same[enough_deaths == TRUE, all(estimable_other)])
  in_standard_errors(same[enough_deaths == TRUE])
}, numeric(1))

# At the other lags: the scenarios of script 32, and its burden
script_32 <- fread(file.path(dir_tables, "scenario_effects.csv"), encoding = "UTF-8")[
  lag != lag_main & outcome %in% outcomes]
script_32[, `:=`(reoi = as.numeric(estimate_reoi), or_e10 = as.numeric(or_e10), or_e01 = as.numeric(or_e01),
                 or_e11 = as.numeric(or_e11))]
at_lags <- merge(plan[analysis == "lag"],
                 others(script_32[, c("outcome", "heatwave", "ozone", "lag", "estimable", compared), with = FALSE],
                        c("estimable", compared)),
                 by = c("outcome", "heatwave", "ozone", "lag"))
stopifnot(nrow(at_lags) == plan[analysis == "lag", .N], nrow(at_lags) == nrow(script_32), same_deaths(at_lags),
          at_lags[enough_deaths == TRUE, all(estimable_other)])
lag_difference <- in_standard_errors(at_lags[enough_deaths == TRUE])
burden_32 <- fread(file.path(dir_tables, "scenario_burden.csv"), encoding = "UTF-8")[
  lag != lag_main & outcome %in% outcomes]
lag_burden <- merge(burden[analysis == "lag" & design == "case_crossover" & adjusted == FALSE], burden_32,
                    by = c("outcome", "heatwave", "ozone", "lag", "category"), suffixes = c("", "_other"))
stopifnot(nrow(lag_burden) == length(intersect(outcomes, burden_outcomes)) * nrow(scenarios) *
            length(other_lags) * (length(categories) + 1),
          lag_burden[, all(exposure_days == exposure_days_other & observed == observed_other)])
# Script 32 computes the burden of the outcomes of `burden` only
lag_burden_difference <- 0
if (nrow(lag_burden) > 0) {
  stopifnot(lag_burden[, max(abs(expected - expected_other) / pmax(1, expected))] < 1e-8)
  lag_burden_difference <- lag_burden[, max(abs(excess - excess_other) / ((excess_high - excess_low) / (2 * z)))]
}
message(sprintf(paste0("Model of the plan, largest difference in standard errors: %.1e with script 42 (age ",
                       "groups; %.1e in the excess deaths), %.1e and %.1e with script 40 (days with few ",
                       "records, period), %.1e with script 32 (lags; %.1e in the excess deaths)"),
                age_difference, age_burden_difference, restricted_difference[["flagged_days"]],
                restricted_difference[["period"]], lag_difference, lag_burden_difference))
stopifnot(age_difference < 1e-4, age_burden_difference < 1e-4, all(restricted_difference < 1e-4),
          lag_difference < 1e-4, lag_burden_difference < 1e-4)

# ---- 8. Heterogeneity between age groups -----------------------------------------------

# One row per cause, scenario, model, partition and measure: Cochran's Q among
# the groups of the partition with an estimate and enough deaths
by_group <- fit[analysis == "age" & estimable == TRUE & enough_deaths == TRUE]
measures <- rbind(
  rbindlist(lapply(categories, function(term) {
    by_group[, .(outcome, design, adjustment, heatwave, ozone, age_group, measure = term,
                 scale = "log odds ratio", estimate = get(paste0("log_or_", term)),
                 se = get(paste0("se_", term)))]
  })),
  by_group[, .(outcome, design, adjustment, heatwave, ozone, age_group, measure = "reoi", scale = "REOI",
               estimate = reoi, se = (reoi_high - reoi_low) / (2 * z))]
)
every_test <- CJ(outcome = outcomes, design = models$design, scenario = seq_len(nrow(scenarios)),
                 measure = c(categories, "reoi"), sorted = FALSE)
every_test[, `:=`(heatwave = scenarios$heatwave[scenario], ozone = scenarios$ozone[scenario], scenario = NULL)]
heterogeneity <- rbindlist(lapply(names(partitions), function(name) {
  members <- unlist(partitions[[name]]$groups)
  tested <- measures[age_group %in% members,
                     c(list(age_groups_tested = paste(members[members %in% age_group], collapse = ", ")),
                       heterogeneity_q(estimate, se)),
                     by = .(outcome, design, heatwave, ozone, measure, scale)]
  out <- merge(every_test, tested, by = c("outcome", "design", "heatwave", "ozone", "measure"),
               all.x = TRUE, sort = FALSE)
  out[is.na(groups), `:=`(groups = 0L, age_groups_tested = "")]
  out[, scale := ifelse(measure == "reoi", "REOI", "log odds ratio")]
  cbind(set = name, groups_in_set = length(members), out)
}))
heterogeneity <- merge(heterogeneity, models[, .(design, model, adjustment = adjustment_of(adjusted))],
                       by = "design", sort = FALSE)
stopifnot(nrow(heterogeneity) == length(partitions) * nrow(every_test),
          heterogeneity[groups >= 2, !anyNA(p_value)], heterogeneity[groups < 2, all(is.na(p_value))])

# ---- 9. Tables -------------------------------------------------------------------------

estimates <- c(paste0(rep(c("or_", "or_low_", "or_high_"), times = 3), rep(categories, each = 3)),
               "reoi", "reoi_low", "reoi_high", paste0("log_or_", categories), paste0("se_", categories))
counts <- c("deaths", "deaths_e00", "deaths_e10", "deaths_e01", "deaths_e11", "municipalities_estimable",
            "estimable", "enough_deaths", "dispersion")
burden_columns <- c("category", "exposure_days", "deaths_total", "expected", "observed", "excess", "excess_low",
                    "excess_high", "attributable", "attributable_low", "attributable_high")
with_model <- function(d) {
  d <- merge(d, models[, .(design, adjusted, model)], by = c("design", "adjusted"), sort = FALSE)
  d[, model := factor(model, levels = models$model)]
  d
}
in_order <- function(d, ...) {
  setorderv(d[, `:=`(outcome_order = match(outcome, outcomes),
                     scenario_order = match(paste(heatwave, ozone), paste(scenarios$heatwave, scenarios$ozone)))],
            c("outcome_order", ..., "model", "scenario_order",
              if ("category" %in% names(d)) "category_order"))
  d[, c("outcome_order", "scenario_order") := NULL]
  d[, model := as.character(model)]
  d[]
}
# The fits with all the days and all ages, in the model of each study, are the
# reference of every table
reference <- with_model(fit[analysis == "complete"])
reference_burden <- with_model(burden[analysis == "complete"])

# By age group, with all ages
age_order <- c("all", groups$age_group)
age_fit <- rbind(reference, with_model(fit[analysis == "age"]))
age_fit <- merge(age_fit, groups, by = "age_group", all.x = TRUE, sort = FALSE)
age_fit[, group_order := match(age_group, age_order)]
age_fit <- in_order(age_fit, "group_order")[
  , c("outcome", "age_group", "age_from", "age_to", "design", "adjustment", "model", "heatwave", "ozone",
      counts, estimates, "fit_warnings"), with = FALSE]
# The deaths attributable to the fits that the reports draw
age_burden_table <- rbind(reference_burden, with_model(burden[analysis == "age"]))
age_burden_table <- merge(age_burden_table,
                          fit[, .(variant, outcome, design, adjustment, heatwave, ozone, enough_deaths)],
                          by = c("variant", "outcome", "design", "adjustment", "heatwave", "ozone"), sort = FALSE)
age_burden_table <- age_burden_table[enough_deaths == TRUE]
age_burden_table[, `:=`(group_order = match(age_group, age_order),
                        category_order = match(category, c(categories, "any")))]
age_burden_table <- in_order(age_burden_table, "group_order")[
  , c("outcome", "age_group", "design", "adjustment", "model", "heatwave", "ozone", burden_columns), with = FALSE]
heterogeneity[, `:=`(model = factor(model, levels = models$model), set_order = match(set, names(partitions)),
                     measure_order = match(measure, c(categories, "reoi")))]
heterogeneity <- in_order(heterogeneity, "set_order", "measure_order")[
  , .(outcome, set, groups_in_set, design, adjustment, model, heatwave, ozone, measure, scale, groups,
      age_groups_tested, pooled, q, df, p_value)]

# With all the days, without the days with few records and before the pandemic
sensitivity_fit <- rbind(reference, with_model(fit[analysis %in% c("flagged_days", "period")]))
sensitivity_fit[, variant_order := match(variant, variants$variant)]
left_out <- vapply(c(complete = "all", without_flagged_days = "without_flagged_days",
                     before_pandemic = "before_pandemic"), function(rule) sum(!date_rules[[rule]]), numeric(1))
sensitivity_fit[, dates_left_out := left_out[variant]]
sensitivity_fit <- in_order(sensitivity_fit, "variant_order")[
  , c("outcome", "variant", "dates_left_out", "design", "adjustment", "model", "heatwave", "ozone",
      counts, estimates, "fit_warnings"), with = FALSE]

# At each lag
lag_fit <- rbind(reference, with_model(fit[analysis == "lag"]))
lag_fit[, dates_left_out := vapply(lag, function(k) sum(!known[[as.character(k)]]), numeric(1))]
lag_fit <- in_order(lag_fit, "lag")[
  , c("outcome", "lag", "dates_left_out", "design", "adjustment", "model", "heatwave", "ozone",
      counts, estimates, "fit_warnings"), with = FALSE]
lag_burden_table <- rbind(reference_burden, with_model(burden[analysis == "lag"]))
lag_burden_table <- merge(lag_burden_table,
                          fit[, .(variant, outcome, design, adjustment, heatwave, ozone, enough_deaths)],
                          by = c("variant", "outcome", "design", "adjustment", "heatwave", "ozone"), sort = FALSE)
lag_burden_table <- lag_burden_table[enough_deaths == TRUE]
lag_burden_table[, category_order := match(category, c(categories, "any"))]
lag_burden_table <- in_order(lag_burden_table, "lag")[
  , c("outcome", "lag", "design", "adjustment", "model", "heatwave", "ozone", burden_columns), with = FALSE]

n_cells <- length(outcomes) * nrow(scenarios) * nrow(models)
stopifnot(nrow(age_fit) == n_cells * length(age_order), nrow(sensitivity_fit) == n_cells * 3,
          nrow(lag_fit) == n_cells * length(lags), !anyNA(age_fit$model), !anyNA(lag_fit$model),
          anyDuplicated(age_fit[, .(outcome, age_group, model, heatwave, ozone)]) == 0,
          anyDuplicated(sensitivity_fit[, .(outcome, variant, model, heatwave, ozone)]) == 0,
          anyDuplicated(lag_fit[, .(outcome, lag, model, heatwave, ozone)]) == 0)

fwrite(age_fit, file.path(dir_tables, "age_groups_scenarios.csv"))
fwrite(age_burden_table, file.path(dir_tables, "age_groups_scenarios_burden.csv"))
fwrite(heterogeneity, file.path(dir_tables, "age_groups_scenarios_heterogeneity.csv"))
fwrite(sensitivity_fit, file.path(dir_tables, "sensitivity_scenarios.csv"))
fwrite(lag_fit, file.path(dir_tables, "lags_scenarios.csv"))
fwrite(lag_burden_table, file.path(dir_tables, "lags_scenarios_burden.csv"))

cat("\nFits with enough deaths in every category, of", nrow(scenarios), "scenarios, by what is fitted and model\n")
drawn <- with_model(fit[analysis != "complete" & estimable == TRUE & enough_deaths == TRUE])
print(dcast(drawn[, .N, by = .(analysis, variant, model)], analysis + variant ~ model, value.var = "N", fill = 0))
cat("\nHeterogeneity between age groups: tests and those with p below 0.05\n")
print(heterogeneity[!is.na(p_value), .(tests = .N, below_0.05 = sum(p_value < 0.05)), by = .(set, model)])
message("Wrote the tables of every scenario in each model: ", elapsed())
