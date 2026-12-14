# 42_age_groups.R
# Vulnerability by age, for every cause of death: the compound model of the
# plan fitted on the deaths of each age group.
#
# Inputs
#   Data/Derived/case_crossover.csv, exposure_lagged.csv   (script 21)
#   Data/Derived/exposure_2009_2020.csv                    (script 13)
#   Output/Tables/selection_exposures.csv                  (script 33), the exposure chosen
#   Output/Tables/models_main_or.csv,
#     models_main_interaction.csv                          (script 30), as checks
#   Output/Tables/burden_estimates.csv                     (script 31), as a check
# Outputs
#   Output/Tables/age_groups_models.csv          odds ratios and interaction by age group
#   Output/Tables/age_groups_heterogeneity.csv   the age groups of a set against one another
#   Output/Tables/age_groups_burden.csv          excess and attributable deaths by age group
#
# The age groups are those of age_groups: groups of config/config.yml: the
# three of the analysis plan and others, which may overlap (65 years or more
# holds 85 years or more). For every cause group of age_groups: outcomes, every
# age group and all ages together, and every single-day lag, the compound
# model
#   logit P = b10 E10 + b01 E01 + b11 E11        (reference E00)
# is fitted on the deaths of the group, with the functions of the headline
# models of script 30 (Code/01_functions.R), for two exposures (column
# definition): the working definitions and the exposure chosen in deliverable
# 3 (script 33).
#
# 1. Models. One row per exposure, cause, age group and lag: the deaths of
#    each category, the odds ratios and the interaction measures. A group with
#    a category without deaths, or whose fit fails, keeps its row marked as
#    not estimable; enough_deaths says whether every exposed category has at
#    least scenarios: min_deaths_per_category deaths.
# 2. Heterogeneity. The age groups of a set that covers every age without
#    overlap (age_groups: sets, partition) hold different deaths, so their
#    estimates are independent. Cochran's Q test (heterogeneity_q()) compares
#    them: the log odds ratio of each category, and the REOI. Only the groups
#    with enough deaths enter the test.
# 3. Burden. Excess and attributable deaths of each age group with its own
#    odds ratios, as in script 31:
#      excess        (deaths on E00 days / E00 days) x (OR - 1) x days in the category
#      attributable  deaths observed on the days of the category x (OR - 1) / OR
#    with the deaths of the age group on the days of each municipality and
#    year.
#
# The script stops if, for the working definitions, the fits of the age groups
# of the plan and of all ages differ from those of script 30, or their excess
# deaths from those of script 31.

suppressPackageStartupMessages(library(survival))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

conf_level <- get_param("models", "conf_level")
lags <- unlist(get_param("design", "lags_days"))
heatwave_main <- get_param("models", "heatwave_main")
series_main <- get_param("air_pollution", "ozone_series_main")
method_main <- get_param("air_pollution", "interpolation_method_main")
ozone_flag_main <- paste0(series_main, "_", method_main, "_gt_p", get_param("models", "ozone_cutoff_main"))
age_labels <- unlist(get_param("mortality", "age_labels"))
min_deaths <- get_param("scenarios", "min_deaths_per_category")
rules <- get_param("age_groups")
outcomes <- unlist(rules$outcomes)
stopifnot(anyDuplicated(outcomes) == 0, all(outcomes %in% names(get_param("mortality", "cause_groups"))))
categories <- c("e10", "e01", "e11")
z <- stats::qnorm(1 - (1 - conf_level) / 2)

# ---- Age groups and sets ---------------------------------------------------------

groups <- rbindlist(lapply(rules$groups, function(g) {
  stopifnot(!is.null(g$label), !is.null(g$from))
  data.table(age_group = as.character(g$label), age_from = as.integer(g$from),
             age_to = if (is.null(g$to)) NA_integer_ else as.integer(g$to))
}))
stopifnot(nrow(groups) > 0, anyDuplicated(groups$age_group) == 0, !"all" %in% groups$age_group,
          all(groups$age_from >= 0), groups[!is.na(age_to), all(age_to >= age_from)])
sets <- rules$sets
for (name in names(sets)) {
  members <- groups[match(unlist(sets[[name]]$groups), age_group)]
  stopifnot(!anyNA(members$age_group), length(sets[[name]]$partition) == 1, !is.null(sets[[name]]$label))
  if (isTRUE(sets[[name]]$partition)) {
    # Groups that follow one another from age 0 on, the last one without an upper end
    setorder(members, age_from)
    n <- nrow(members)
    stopifnot(n >= 2, members$age_from[1] == 0, is.na(members$age_to[n]), !anyNA(members$age_to[-n]),
              all(members$age_from[-1] == members$age_to[-n] + 1))
  }
}
in_group <- function(age, label) {
  if (label == "all") return(rep(TRUE, length(age)))
  g <- groups[age_group == label]
  age >= g$age_from & (is.na(g$age_to) | age <= g$age_to)
}

# The exposure chosen in deliverable 3: the scenario with the best fit for the
# first outcome of the choice (script 33)
deciding <- unlist(get_param("selection", "outcomes"))[1]
chosen <- fread(file.path(dir_tables, "selection_exposures.csv"), encoding = "UTF-8")[
  outcome == deciding & best == TRUE]
stopifnot(nrow(chosen) == 1)
definitions <- list(
  working = list(heatwave = heatwave_main, ozone = ozone_flag_main),
  chosen = list(heatwave = chosen$heatwave, ozone = chosen$ozone)
)

cc <- fread(derived_path("case_crossover.csv"), encoding = "UTF-8")
cc[, `:=`(date = as.Date(date), case_date = as.Date(case_date))]
lagged <- fread(derived_path("exposure_lagged.csv"), encoding = "UTF-8")
lagged[, date := as.Date(date)]
exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8")
exposure[, date := as.Date(date)]
stopifnot(!anyNA(cc$age_years), all(age_labels %in% groups$age_group))
# The groups with the cuts of the plan are the age groups of the death records
for (label in age_labels) stopifnot(identical(in_group(cc$age_years, label), cc$age_group == label))

# Category of the compound exposure of every warm-season day of the study, by
# lag: the days of the burden (as in scripts 31 and 40)
study_days <- exposure[in_study_period == TRUE & warm_season == TRUE, .(com, date, year)]
flag_columns <- unique(unlist(definitions))
day_flags <- merge(study_days,
                   lagged_exposure(exposure[, c("com", "date", flag_columns), with = FALSE],
                                   flag_columns, lags),
                   by = c("com", "date"))
setorder(day_flags, com, date)
stopifnot(nrow(day_flags) == nrow(study_days))
day_category <- function(lag, definition) {
  tolower(as.character(compound_category(day_flags[[paste0(definition$heatwave, "_lag", lag)]],
                                         day_flags[[paste0(definition$ozone, "_lag", lag)]])))
}

# ---- 1 and 3. Models and burden of every cause and age group --------------------

jobs <- CJ(outcome = outcomes, age_group = c("all", groups$age_group), sorted = FALSE)
fits <- CJ(definition = names(definitions), lag = lags, sorted = FALSE)
empty_estimates <- as.data.table(setNames(rep(list(NA_real_), length(compound_wide_columns())),
                                          compound_wide_columns()))

run_group <- function(i) {
  job <- jobs[i]
  rows <- cc[in_group(age_years, job$age_group)]
  rows <- rows[select_case_rows(rows, job$outcome, "all", age_labels)]
  case_rows <- rows[case == 1]
  label <- function(k) {
    cbind(definition = fits$definition[k], heatwave = definitions[[fits$definition[k]]]$heatwave,
          ozone = definitions[[fits$definition[k]]]$ozone, job, lag = fits$lag[k])
  }
  if (nrow(case_rows) == 0) {
    # No death of the cause in the age group: nothing to fit
    none <- cbind(data.table(deaths = 0L, deaths_e00 = 0L, deaths_e10 = 0L, deaths_e01 = 0L, deaths_e11 = 0L,
                             estimable = FALSE, enough_deaths = FALSE),
                  empty_estimates, fit_warnings = "not estimable: no deaths")
    return(list(models = rbindlist(lapply(seq_len(nrow(fits)), function(k) cbind(label(k), none))),
                burden = NULL))
  }
  collapsed <- prepare_model_data(rows, lagged, job$outcome, "all", age_labels)
  daily <- merge(day_flags[, .(com, date, year)],
                 case_rows[, .(deaths = .N), by = .(com, date = case_date)],
                 by = c("com", "date"), all.x = TRUE)
  daily[is.na(deaths), deaths := 0L]
  setorder(daily, com, date)
  stopifnot(sum(daily$deaths) == nrow(case_rows),          # every death falls on a study day
            identical(daily$com, day_flags$com), all(daily$date == day_flags$date))
  model_rows <- list()
  burden_rows <- list()
  for (k in seq_len(nrow(fits))) {
    definition <- definitions[[fits$definition[k]]]
    d <- attach_compound_exposure(collapsed, lagged, definition$heatwave, definition$ozone, fits$lag[k])
    fitted <- try_compound(d, conf_level, min_deaths)
    model_rows[[k]] <- cbind(label(k), compound_wide(d, conf_level, min_deaths, fitted))
    cells <- burden_cells(cbind(daily, category = day_category(fits$lag[k], definition)))
    burden <- if (fitted$flags$estimable) {
      model_burden(cells, stats::coef(fitted$result$fit), stats::vcov(fitted$result$fit), conf_level)
    } else {
      model_burden(cells, NULL, NULL, conf_level)
    }
    burden[, `:=`(deaths_total = nrow(case_rows),
                  excess_pct_of_deaths = 100 * excess / nrow(case_rows),
                  attributable_pct_of_deaths = 100 * attributable / nrow(case_rows))]
    burden_rows[[k]] <- cbind(label(k), fitted$flags, burden, fit_warnings = fitted$fit_warnings)
  }
  list(models = rbindlist(model_rows), burden = rbindlist(burden_rows))
}
results <- run_parallel(seq_len(nrow(jobs)), run_group, "Age group")
models <- rbindlist(lapply(results, `[[`, "models"), use.names = TRUE)
burden <- rbindlist(lapply(results, `[[`, "burden"), use.names = TRUE)
age_range <- function(table) {
  out <- merge(table, groups, by = "age_group", all.x = TRUE, sort = FALSE)
  setcolorder(out, c("definition", "heatwave", "ozone", "outcome", "age_group", "age_from", "age_to"))
  out[]
}
models <- age_range(models)
burden <- age_range(burden)
stopifnot(nrow(models) == nrow(jobs) * nrow(fits), !anyNA(models$estimable),
          models[estimable == TRUE, !anyNA(or_e11) & !anyNA(estimate_reoi)],
          # every death of a cause is in one group of each set that covers every age
          all(vapply(names(sets), function(name) {
            if (!isTRUE(sets[[name]]$partition)) return(TRUE)
            together <- models[age_group %in% unlist(sets[[name]]$groups),
                               .(deaths = sum(deaths)), by = .(definition, outcome, lag)]
            whole <- models[age_group == "all", .(definition, outcome, lag, whole = deaths)]
            merge(together, whole, by = c("definition", "outcome", "lag"))[, all(deaths == whole)]
          }, logical(1))))

# The working definitions, the age groups of the plan and all ages: the fits
# of the headline models of script 30
script_30 <- merge(
  fread(file.path(dir_tables, "models_main_or.csv"), encoding = "UTF-8")[
    model == "compound" & term == "e11", .(outcome, age_group = subgroup, lag, or_e11_30 = or)],
  fread(file.path(dir_tables, "models_main_interaction.csv"), encoding = "UTF-8")[
    measure == "REOI", .(outcome, age_group = subgroup, lag, reoi_30 = estimate)],
  by = c("outcome", "age_group", "lag"))
ours <- models[definition == "working" & age_group %in% c("all", age_labels) & estimable == TRUE]
both <- merge(ours, script_30, by = c("outcome", "age_group", "lag"))
stopifnot(nrow(both) == nrow(ours), nrow(both) > 0,
          max(abs(both$or_e11 - both$or_e11_30)) < 1e-8, max(abs(both$estimate_reoi - both$reoi_30)) < 1e-8)
# and their excess deaths are those of script 31, for the outcomes it covers
script_31 <- fread(file.path(dir_tables, "burden_estimates.csv"), encoding = "UTF-8")[
  (or_source == "age-specific" & level == "age_group") | (or_source == "all ages" & level == "total"),
  .(outcome, age_group = fifelse(level == "total", "all", as.character(age_group)), lag, category,
    days_31 = exposure_days, observed_31 = observed, excess_31 = excess, excess_low_31 = excess_low)]
both <- merge(burden[definition == "working"], script_31, by = c("outcome", "age_group", "lag", "category"))
stopifnot(nrow(both) == script_31[outcome %in% outcomes, .N], nrow(both) > 0,
          all(both$exposure_days == both$days_31), all(both$observed == both$observed_31),
          max(abs(both$excess - both$excess_31)) < 1e-6,
          max(abs(both$excess_low - both$excess_low_31)) < 1e-6)

fwrite(models, file.path(dir_tables, "age_groups_models.csv"))
fwrite(burden, file.path(dir_tables, "age_groups_burden.csv"))

# ---- 2. Heterogeneity between the age groups of a set ---------------------------

# The estimate and the standard error of each measure, from its interval
measures <- rbind(
  rbindlist(lapply(categories, function(term) {
    models[, .(definition, outcome, age_group, lag, estimable, enough_deaths, measure = term,
               scale = "log odds ratio", estimate = log(get(paste0("or_", term))),
               se = (log(get(paste0("or_high_", term))) - log(get(paste0("or_low_", term)))) / (2 * z))]
  })),
  models[, .(definition, outcome, age_group, lag, estimable, enough_deaths, measure = "reoi",
             scale = "REOI", estimate = estimate_reoi, se = (high_reoi - low_reoi) / (2 * z))]
)
partitions <- names(sets)[vapply(sets, function(set) isTRUE(set$partition), logical(1))]
heterogeneity <- rbindlist(lapply(partitions, function(name) {
  members <- unlist(sets[[name]]$groups)
  tested <- measures[age_group %in% members & estimable == TRUE & enough_deaths == TRUE]
  tested[, age_group := factor(age_group, levels = members)]
  setorder(tested, definition, outcome, lag, measure, age_group)
  out <- tested[, c(list(set = name, groups_in_set = length(members),
                         age_groups_tested = paste(age_group, collapse = ", ")),
                    heterogeneity_q(estimate, se)),
                by = .(definition, outcome, lag, measure, scale)]
  # A cause without a group with enough deaths has its rows too, without a test
  every <- CJ(definition = names(definitions), outcome = outcomes, lag = lags,
              measure = c(categories, "reoi"), sorted = FALSE)
  every[, scale := fifelse(measure == "reoi", "REOI", "log odds ratio")]
  out <- merge(every, out, by = c("definition", "outcome", "lag", "measure", "scale"), all.x = TRUE,
               sort = FALSE)
  out[is.na(set), `:=`(set = name, groups_in_set = length(members), age_groups_tested = "", groups = 0L)]
  out
}))
heterogeneity <- merge(
  unique(models[, .(definition, heatwave, ozone)]), heterogeneity, by = "definition", sort = FALSE)
setcolorder(heterogeneity, c("definition", "heatwave", "ozone", "outcome", "set", "lag", "measure", "scale",
                             "groups_in_set", "groups", "age_groups_tested"))
stopifnot(nrow(heterogeneity) ==
            length(partitions) * length(definitions) * length(outcomes) * length(lags) * 4,
          heterogeneity[groups >= 2, !anyNA(p_value) & all(df == groups - 1)],
          heterogeneity[groups < 2, all(is.na(p_value))])
fwrite(heterogeneity, file.path(dir_tables, "age_groups_heterogeneity.csv"))

lag_main <- get_param("models", "lag_main")
message("Age groups written: ", nrow(models), " fits (", length(outcomes), " causes, ", nrow(groups),
        " age groups and all ages, ", length(definitions), " exposures, ", length(lags), " lags), ",
        models[estimable == FALSE, .N], " not estimable and ",
        models[estimable == TRUE & enough_deaths == FALSE, .N], " with fewer than ", min_deaths,
        " deaths in a category; ", heterogeneity[groups >= 2, .N], " heterogeneity tests")
print(models[definition == "working" & outcome == outcomes[1] & lag == lag_main,
             .(age_group, deaths, deaths_e11, or_e11 = round(or_e11, 3), or_low_e11 = round(or_low_e11, 3),
               or_high_e11 = round(or_high_e11, 3), reoi = round(estimate_reoi, 3))])
