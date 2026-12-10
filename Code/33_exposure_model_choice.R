# 33_exposure_model_choice.R
# Which definition of the compound exposure fits the deaths best under the
# models of the two reference studies, and which model estimates its
# association best. Every scenario of script 32 (heatwave definition and ozone
# cut-off) is fitted, at the lag of models: lag_main, with three models:
#   case_crossover     conditional logistic regression on the time-stratified
#                      case-crossover design, without covariates: the model of
#                      the plan and of Ma and others (2025)
#   two_stage          quasi-Poisson time series of each municipality, pooled by
#                      meta-analysis, with humidity and PM2.5: the model of Hu
#                      and others (2025)
#   case_time_series   conditional quasi-Poisson regression with one stratum per
#                      municipality, year and month and the day of the week as
#                      a covariate: a model of another type (Gasparrini, 2021)
# and each of the three also with the covariates of the others, so that the
# designs can be compared like for like.
#
# Inputs
#   Data/Derived/case_crossover.csv        (script 21), the deaths of each day
#   Data/Derived/exposure_2009_2020.csv    (script 13)
#   Output/Tables/scenario_definitions.csv, scenario_effects.csv   (script 32), as checks
#   Output/Tables/burden_population.csv    (script 31), the inhabitants of each municipality
# Outputs
#   Output/Tables/selection_fit.csv                every outcome, design, adjustment and scenario
#   Output/Tables/selection_exposures.csv          ranks of the scenarios, and the one chosen
#   Output/Tables/selection_stability.csv          the ranks with one warm season left out
#   Output/Tables/selection_negative_control.csv   the exposure of a later day in each model
#   Output/Tables/selection_seasons.csv            the warm seasons and their time terms
#   Output/Tables/selection_covariates.csv         knots of the covariate splines
#   Output/Tables/selection_causes.csv             the exposure chosen in every design, for each cause of death
#   Output/Tables/selection_causes_burden.csv      the deaths attributable to it, with the odds ratios of each design
#   Output/Tables/selection_causes_burden_by_municipality.csv   the same deaths in each municipality
#   Output/Tables/selection_burden.csv             the deaths attributable to every scenario, with the
#                                                  odds ratios of each design and set of covariates
#   Output/Tables/selection_scenario_causes.csv    every scenario in every design and set of covariates,
#                                                  for each cause of death
#   Output/Tables/selection_scenario_causes_burden.csv   the deaths attributable to each of them
#
# Data: for municipality m and day t of the warm seasons, the deaths Y_mt and
# the categories E10, E01, E11 of the scenario on the day whose exposure is
# used (reference E00).
#
# Models, each with coefficients b10, b01, b11 (log odds ratios or log rate
# ratios; with daily risks this small the two agree):
#   case_crossover     Y_mt of a stratum s (municipality, year, month, day of
#                      the week), given their total, are multinomial with
#                      probabilities proportional to exp(b'E_mt + g'Z_mt).
#                      It is the conditional logistic regression of scripts 30
#                      and 32 written for daily counts (Armstrong and others,
#                      2014); the script stops if its odds ratios differ from
#                      those of script 32.
#   case_time_series   the same with strata of municipality, year and month,
#                      and the day of the week among the covariates; standard
#                      errors multiplied by the square root of the dispersion.
#   two_stage          for each municipality, quasi-Poisson regression
#                        log E(Y_mt) = b_m'E_mt + season + ns(day of the season)
#                                      + day of the week + g_m'Z_mt
#                      and then b_m ~ N(b, S_m + Psi) over the municipalities,
#                      by restricted maximum likelihood.
#   Z: nothing, or natural cubic splines of the covariates of selection: covariates.
#
# Fit of a scenario within a model, on the scale of the deviance (the lower
# the better; every scenario of a model is fitted to the same deaths):
#   case_crossover     AIC  = -2 log L + 2 p
#   case_time_series   QAIC = -2 log L / phi0 + 2 p
#   two_stage          QAIC = sum over m of (deviance_m / phi0_m + 2 p_m)
# with p the number of coefficients and phi0 the dispersion of the model
# without the exposure terms. Akaike weights follow from the differences.
#
# Exposure chosen: among the scenarios whose categories have deaths in every
# municipality and at least scenarios: min_deaths_per_category deaths in all,
# the one with the lowest mean rank in the models of the two studies; a tie
# goes to the better rank in the model of the plan. The ranks are computed
# again leaving out one warm season at a time.
#
# Model chosen, for each scenario and set of covariates: the design of the
# plan (case_crossover), unless another design is more precise for every
# combination of the three coefficients and a Hausman test does not tell its
# estimates from those of the plan (selection: hausman_level). Among the
# designs that pass, the one with the smallest standard error of b11.
#
# Negative control: the categories of the scenario selection:
# negative_control_lead_days later enter each model next to those of the day.
# They cannot cause the deaths of the day: an odds ratio away from one points
# to confounding that the model leaves, or to exposure that the categories of
# the day do not capture.
#
# Every cause of death: the exposure chosen for the deciding outcome is fitted,
# with the same three designs and sets of covariates, to each cause group of
# mortality: cause_groups. The two-stage design is fitted to a cause only when
# every municipality has deaths of that cause in the three categories, which
# its pooled estimate needs. With the odds ratios of each fit, the deaths
# attributable to each category c as in script 32, with one odds ratio per
# category for all ages:
#   excess        (deaths on E00 days / E00 days) x (ORc - 1) x days in c, by
#                 municipality and calendar year, then added up (the formula
#                 of the analysis plan)
#   attributable  (ORc - 1) / ORc x deaths observed on the days in c
# The script stops if these fits differ from those of part 3 for the outcomes
# of the choice, if the case-crossover design without covariates differs from
# script 32 for any cause, or if its burden differs from that of script 32 for
# the outcomes of `burden`.
#
# Every scenario in each design: the same two estimates for every scenario of
# the outcomes of the choice, with the odds ratios of each design and set of
# covariates that gives an estimate for it. The script stops if they differ
# from those of script 32 for the case-crossover design without covariates.
#
# Every scenario for every cause of death: the fits of every scenario and the
# deaths attributable to it, for the cause groups that are not outcomes of the
# choice as well. Nothing is chosen or compared there, so the first stage of
# the two-stage design is fitted only where its pooled estimate exists, as for
# the exposure chosen. With few deaths of a cause in a category a model can
# have no finite estimate (every death of the informative strata on days of
# that category): the fit is then recorded as not estimable, with the reason.
# The script stops if these fits differ from those of the exposure chosen, or,
# where every category has at least scenarios: min_deaths_per_category deaths,
# from those of script 32 for the case-crossover design without covariates.

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

started <- Sys.time()
elapsed <- function() sprintf("%.0f s", as.numeric(difftime(Sys.time(), started, units = "secs")))

conf_level <- get_param("models", "conf_level")
lag_main <- get_param("models", "lag_main")
heatwave_main <- get_param("models", "heatwave_main")
method_main <- get_param("air_pollution", "interpolation_method_main")
ozone_flag_main <- paste0(get_param("air_pollution", "ozone_series_main"), "_", method_main,
                          "_gt_p", get_param("models", "ozone_cutoff_main"))
min_deaths <- get_param("scenarios", "min_deaths_per_category")
age_labels <- unlist(get_param("mortality", "age_labels"))
rules <- get_param("selection")
outcomes <- unlist(rules$outcomes)
causes <- names(get_param("mortality", "cause_groups"))       # every cause of death, for part 8
burden_outcomes <- unlist(get_param("burden", "outcomes"))
covariates <- unlist(rules$covariates)
lead_days <- rules$negative_control_lead_days
municipalities <- study_municipalities()
categories <- c("e10", "e01", "e11")
z <- stats::qnorm(1 - (1 - conf_level) / 2)
stopifnot(length(outcomes) >= 1, !anyDuplicated(outcomes),
          all(outcomes %in% causes), all(burden_outcomes %in% causes),
          length(covariates) >= 1, rules$covariate_spline_df >= 2, rules$time_df_per_month > 0,
          rules$hausman_level > 0, rules$hausman_level < 1, lead_days >= 1, min_deaths >= 1)

# The designs, the sets of covariates, and the models as each study specifies them
designs <- c("case_crossover", "two_stage", "case_time_series")
adjusted <- paste(covariates, collapse = "_")
adjustments <- c("none", adjusted)
models <- data.table(model = c("ma", "hu", "other"), design = designs,
                     adjustment = c("none", adjusted, "none"))
design_of <- setNames(models$design, models$model)

# ---- 1. Days, deaths, exposure and covariates -----------------------------------

definitions <- fread(file.path(dir_tables, "scenario_definitions.csv"), encoding = "UTF-8")
scenarios <- definitions[, .(heatwave, ozone, working)]
stopifnot(nrow(scenarios) > 1, anyDuplicated(scenarios[, .(heatwave, ozone)]) == 0,
          sum(scenarios$working) == 1,
          scenarios[working == TRUE, heatwave == heatwave_main & ozone == ozone_flag_main])
heatwaves <- unique(scenarios$heatwave)
ozone_flags <- unique(scenarios$ozone)
covariate_series <- paste0(covariates, "_", method_main)
# Every day that defines the later exposure comes after the day of death: the
# longest definition counts its days back, and the excess heat factor averages
# three days
longest_definition <- max(as.integer(sub("^hw_.*_([0-9]+)d$", "\\1", heatwaves)))
if (lead_days <= lag_main + longest_definition + 2) {
  stop("selection: negative_control_lead_days (", lead_days, ") is too short for the lag ", lag_main,
       " and heatwave definitions of up to ", longest_definition, " days: the later exposure would ",
       "use days up to the day of death.", call. = FALSE)
}

variables <- c(heatwaves, ozone_flags, covariate_series)
exposure <- fread(derived_path("exposure_2009_2020.csv"), encoding = "UTF-8",
                  select = c("com", "date", "year", "in_study_period", "warm_season", variables))
exposure[, date := as.Date(date)]
# The values of the day `lag_main` days before each day, and those of the day
# `lead_days` after that one (a negative lag is a later day)
shifted <- lagged_exposure(exposure[, c("com", "date", variables), with = FALSE], variables,
                           c(lag_main, lag_main - lead_days))
days <- merge(exposure[in_study_period == TRUE & warm_season == TRUE, .(com, date, year)], shifted,
              by = c("com", "date"))
setorder(days, com, date)
codes <- sort(unique(days$com))
n_municipalities <- length(codes)
dates <- days[com == codes[1], date]
n_days <- nrow(days)
stopifnot(setequal(codes, municipalities$code), n_days == n_municipalities * length(dates),
          all(days$com == rep(codes, each = length(dates))),
          all(days$date == rep(dates, times = n_municipalities)),       # the same days in every municipality
          all(days$year == data.table::year(days$date)))
days[, `:=`(month = data.table::month(date), weekday = data.table::wday(date))]
days[, stratum_weekday := .GRP, by = .(com, year, month, weekday)]   # of the case-crossover design
days[, stratum_month := .GRP, by = .(com, year, month)]
rows_of <- split(seq_len(n_days), days$com)                           # the days of each municipality
all_rows <- rep(TRUE, n_days)
all_dates <- rep(TRUE, length(dates))

# Deaths of every day, by cause: the days of death of the case-crossover dataset
cc <- fread(derived_path("case_crossover.csv"), encoding = "UTF-8",
            select = c("com", "case_date", "case", causes))
cc[, case_date := as.Date(case_date)]
deaths <- lapply(setNames(causes, causes), function(outcome) {
  case_rows <- cc[select_case_rows(cc, outcome, "all", age_labels) & case == 1]
  x <- merge(days[, .(com, date)], case_rows[, .(deaths = .N), by = .(com, date = case_date)],
             by = c("com", "date"), all.x = TRUE)
  x[is.na(deaths), deaths := 0L]
  setorder(x, com, date)
  stopifnot(sum(x$deaths) == nrow(case_rows),              # every death falls on a study day
            all(x$com == days$com), all(x$date == days$date))
  x$deaths
})
rm(cc)

# The three exposed categories of a scenario, `lag` days before each day
category_matrix <- function(heatwave, ozone, lag) {
  category <- compound_category(days[[paste0(heatwave, "_lag", lag)]],
                                days[[paste0(ozone, "_lag", lag)]])
  cbind(e10 = as.integer(category == "E10"), e01 = as.integer(category == "E01"),
        e11 = as.integer(category == "E11"))
}
exposure_of <- lapply(seq_len(nrow(scenarios)), function(i) {
  E <- category_matrix(scenarios$heatwave[i], scenarios$ozone[i], lag_main)
  if (anyNA(E)) stop("The exposure of a study day is not known at lag ", lag_main, ".", call. = FALSE)
  E
})
# The same days as script 32 counts for each scenario (it counts them at lag 0)
if (lag_main == 0) {
  counted <- t(vapply(exposure_of, colSums, numeric(3)))
  stopifnot(all(counted == as.matrix(definitions[, .(days_e10, days_e01, days_e11)])),
            all(definitions$municipality_days == n_days))
}

# Day of the week, as indicators
weekday_levels <- sort(unique(days$weekday))
weekday <- stats::model.matrix(~ factor(days$weekday, levels = weekday_levels))[, -1, drop = FALSE]
colnames(weekday) <- paste0("weekday", weekday_levels[-1])
weekday_one <- weekday[rows_of[[1]], , drop = FALSE]        # the same in every municipality

# Covariates: natural cubic splines with knots at equally spaced quantiles of
# the study days, the same basis in every municipality and model
spline_df <- rules$covariate_spline_df
covariate_knots <- list()
covariate_terms <- NULL
for (covariate in covariates) {
  series <- paste0(covariate, "_", method_main)
  value <- days[[paste0(series, "_lag", lag_main)]]
  if (anyNA(value)) {
    stop("The covariate ", series, " has no value on ", sum(is.na(value)), " study days at lag ",
         lag_main, ": the two-stage model needs it on every day.", call. = FALSE)
  }
  knots <- unname(stats::quantile(value, seq_len(spline_df - 1) / spline_df))
  covariate_terms <- cbind(covariate_terms,
                           spline_basis(value, knots, range(value), paste0(covariate, "_s")))
  covariate_knots[[covariate]] <- data.table(
    covariate = covariate, series = series, lag = lag_main, spline_df = spline_df,
    knot = seq_along(knots), quantile = seq_len(spline_df - 1) / spline_df, value = knots,
    boundary_low = min(value), boundary_high = max(value)
  )
}
covariate_knots <- rbindlist(covariate_knots)

# Time of the two-stage model: a level and a spline for each warm season
time_terms <- season_time_basis(dates, rules$time_df_per_month)
seasons <- attr(time_terms, "seasons")
season_of_date <- attr(time_terms, "season")
season_of_row <- rep(season_of_date, times = n_municipalities)
stopifnot(qr(cbind(time_terms, weekday_one))$rank == ncol(time_terms) + ncol(weekday_one))
message(sprintf("%d municipality-days, %d scenarios, %d warm seasons; time terms of the two-stage model: %d",
                n_days, nrow(scenarios), nrow(seasons), ncol(time_terms)))

# ---- 2. The three designs --------------------------------------------------------

# Conditional designs. `E` is the matrix of the exposure terms, or NULL for the
# model without them; `rows` the days used.
conditional_fit <- function(design, y, E, adjustment, rows) {
  Z <- if (adjustment != "none") covariate_terms
  if (design == "case_crossover") {
    X <- cbind(E, Z)
    stratum <- days$stratum_weekday
  } else {
    X <- cbind(E, weekday, Z)
    stratum <- days$stratum_month
  }
  if (is.null(X)) X <- matrix(0, n_days, 0)
  fit_conditional_poisson(y[rows], X[rows, , drop = FALSE], stratum[rows])
}
# AIC of the conditional logistic regression; QAIC of the conditional
# quasi-Poisson regression, with the dispersion of its model without exposure
conditional_criterion <- function(design, fit, without_exposure) {
  parameters <- length(fit$coefficients)
  if (design == "case_crossover") return(-2 * fit$loglik + 2 * parameters)
  -2 * fit$loglik / without_exposure$dispersion + 2 * parameters
}

# Two-stage design. Terms other than the exposure for municipality j on the
# dates kept; the terms of a season that is left out have no day and are dropped.
base_matrix <- function(j, adjustment, keep) {
  B <- cbind(time_terms, weekday_one,
             if (adjustment != "none") covariate_terms[rows_of[[j]], , drop = FALSE])
  B <- B[keep, , drop = FALSE]
  B[, colSums(B != 0) > 0, drop = FALSE]
}
first_stage_without_exposure <- function(y, adjustment, keep) {
  lapply(seq_len(n_municipalities), function(j) {
    fit_first_stage(y[rows_of[[j]]][keep], matrix(0L, sum(keep), 0), base_matrix(j, adjustment, keep),
                    start = NULL)
  })
}
first_stage <- function(y, E, adjustment, keep, without_exposure) {
  lapply(seq_len(n_municipalities), function(j) {
    rows <- rows_of[[j]][keep]
    fit_first_stage(y[rows], E[rows, , drop = FALSE], base_matrix(j, adjustment, keep),
                    start = without_exposure[[j]]$base_coefficients)
  })
}
quasi_aic <- function(fits, without_exposure) {
  sum(vapply(seq_along(fits), function(j) {
    fits[[j]]$deviance / without_exposure[[j]]$dispersion + 2 * fits[[j]]$parameters
  }, numeric(1)))
}
# Pooled coefficients of the terms `terms` over the municipalities where every
# term of the first stage is estimable
pool_first_stage <- function(fits, terms) {
  estimable <- Filter(function(fit) fit$estimable, fits)
  logged <- with_warnings(pool_coefficients(
    lapply(estimable, function(fit) fit$coefficients[terms]),
    lapply(estimable, function(fit) fit$covariance[terms, terms])
  ))
  c(logged$value, list(warnings = paste(unique(logged$warnings), collapse = " | ")))
}

# The models without the exposure terms of the deaths `y`, for every set of
# covariates. `two_stage`: whether the first stage is fitted too.
models_without_exposure <- function(y, two_stage = TRUE) {
  lapply(setNames(adjustments, adjustments), function(adjustment) {
    list(case_crossover = conditional_fit("case_crossover", y, NULL, adjustment, all_rows),
         case_time_series = conditional_fit("case_time_series", y, NULL, adjustment, all_rows),
         two_stage = if (two_stage) first_stage_without_exposure(y, adjustment, all_dates))
  })
}
without_exposure <- lapply(setNames(outcomes, outcomes), function(outcome) {
  models_without_exposure(deaths[[outcome]])
})
null_criteria <- rbindlist(lapply(outcomes, function(outcome) {
  rbindlist(lapply(adjustments, function(adjustment) {
    fits <- without_exposure[[outcome]][[adjustment]]
    data.table(
      outcome = outcome, adjustment = adjustment, design = designs,
      criterion_null = c(
        conditional_criterion("case_crossover", fits$case_crossover, fits$case_crossover),
        quasi_aic(fits$two_stage, fits$two_stage),
        conditional_criterion("case_time_series", fits$case_time_series, fits$case_time_series)
      )
    )
  }))
}))
message("Models without exposure fitted: ", elapsed())

# ---- 3. Every outcome, scenario, design and set of covariates --------------------

# Odds ratios with their intervals and the measures of additive interaction,
# from the three coefficients and their covariance matrix
describe <- function(beta, covariance) {
  se <- sqrt(diag(covariance))
  out <- list()
  for (term in categories) {
    out[[paste0("log_or_", term)]] <- beta[[term]]
    out[[paste0("se_", term)]] <- se[[term]]
    out[[paste0("or_", term)]] <- exp(beta[[term]])
    out[[paste0("or_low_", term)]] <- exp(beta[[term]] - z * se[[term]])
    out[[paste0("or_high_", term)]] <- exp(beta[[term]] + z * se[[term]])
  }
  out$cov_e10_e01 <- covariance["e10", "e01"]
  out$cov_e10_e11 <- covariance["e10", "e11"]
  out$cov_e01_e11 <- covariance["e01", "e11"]
  interaction <- additive_interaction(beta[categories], covariance[categories, categories], conf_level)
  for (k in seq_len(nrow(interaction))) {
    name <- tolower(interaction$measure[k])
    out[[name]] <- interaction$estimate[k]
    out[[paste0(name, "_low")]] <- interaction$low[k]
    out[[paste0(name, "_high")]] <- interaction$high[k]
  }
  out
}
# Comparison of a design with that of the plan: ratio of the standard errors
# and Hausman test, with the covariance matrix that each model reports
against_plan <- function(plan, other) {
  test <- hausman_test(plan$beta, other$beta, plan$covariance, other$covariance)
  ratio <- sqrt(diag(other$covariance)) / sqrt(diag(plan$covariance))
  list(se_ratio_e10 = ratio[["e10"]], se_ratio_e01 = ratio[["e01"]], se_ratio_e11 = ratio[["e11"]],
       hausman_defined = test$defined, hausman_statistic = test$statistic,
       hausman_df = test$df, hausman_p = test$p_value)
}

jobs <- CJ(outcome = outcomes, scenario = seq_len(nrow(scenarios)), sorted = FALSE)
# The deaths of `outcome` and scenario `i` in the three designs, with each set
# of covariates.
#   null_models   the models of those deaths without the exposure terms, by set
#                 of covariates (models_without_exposure())
#   first_stage_always   TRUE: the first stage of the two-stage design is fitted
#                 whatever the deaths of each municipality, which gives every
#                 scenario its criterion of fit; FALSE: only when the pooled
#                 estimate exists (parts 8 and 10, where no fit is compared)
#   strict        TRUE: a model that cannot be fitted stops the script; FALSE:
#                 its row says that it is not estimable, with the message of
#                 the fit in fit_warnings (part 10: with a handful of deaths of
#                 a cause in a category the estimate may not be finite)
fit_exposure <- function(outcome, i, null_models, first_stage_always = TRUE, strict = TRUE) {
  # The value of a fit, or the message of its error when the fit is allowed to fail
  attempt <- function(expression) {
    if (strict) expression else tryCatch(expression, error = function(e) conditionMessage(e))
  }
  y <- deaths[[outcome]]
  E <- exposure_of[[i]]
  by_municipality <- rowsum(E * y, days$com)             # deaths of each category in each municipality
  in_category <- colSums(by_municipality)
  label <- list(outcome = outcome, heatwave = scenarios$heatwave[i], ozone = scenarios$ozone[i],
                deaths = sum(y), deaths_e00 = sum(y) - sum(in_category),
                deaths_e10 = in_category[["e10"]], deaths_e01 = in_category[["e01"]],
                deaths_e11 = in_category[["e11"]],
                municipalities_estimable = sum(rowSums(by_municipality > 0) == length(categories)))
  # A category without deaths has no odds ratio; the two-stage model needs the
  # three categories in every municipality
  in_all <- all(in_category > 0)
  in_every_municipality <- label$municipalities_estimable == n_municipalities
  rows <- list()
  for (adjustment in adjustments) {
    null <- null_models[[adjustment]]
    estimate <- list()
    for (design in c("case_crossover", "case_time_series")) {
      row <- c(label, list(design = design, adjustment = adjustment, estimable = in_all,
                           criterion_name = if (design == "case_crossover") "AIC" else "QAIC"))
      fit <- if (in_all) attempt(conditional_fit(design, y, E, adjustment, all_rows))
      if (is.character(fit)) {
        row$estimable <- FALSE
        row$fit_warnings <- fit
      } else if (in_all) {
        # Conditional logistic regression has no dispersion; the conditional
        # quasi-Poisson regression multiplies its covariance by it
        scale <- if (design == "case_crossover") 1 else fit$dispersion
        estimate[[design]] <- list(beta = fit$coefficients[categories],
                                   covariance = scale * fit$covariance[categories, categories])
        row <- c(row, list(parameters = length(fit$coefficients), loglik = fit$loglik,
                           dispersion = fit$dispersion,
                           criterion = conditional_criterion(design, fit, null[[design]])),
                 describe(estimate[[design]]$beta, estimate[[design]]$covariance))
      }
      rows[[length(rows) + 1]] <- row
    }
    row <- c(label, list(design = "two_stage", adjustment = adjustment, estimable = in_every_municipality,
                         criterion_name = "QAIC"))
    # null$two_stage is a message when the models without exposure could not be fitted (part 10)
    first <- if (first_stage_always || in_every_municipality) {
      if (is.character(null$two_stage)) {
        paste("model without exposure:", null$two_stage)
      } else {
        attempt(first_stage(y, E, adjustment, all_dates, null$two_stage))
      }
    }
    pooled <- if (in_every_municipality && is.list(first)) attempt(pool_first_stage(first, categories))
    for (failed in Filter(is.character, list(first, pooled))) {
      row$estimable <- FALSE
      row$fit_warnings <- failed
    }
    if (is.list(first)) {
      dispersion <- vapply(first, `[[`, numeric(1), "dispersion")
      row <- c(row, list(parameters = sum(vapply(first, `[[`, numeric(1), "parameters")),
                         deviance = sum(vapply(first, `[[`, numeric(1), "deviance")),
                         dispersion = stats::median(dispersion), dispersion_min = min(dispersion),
                         dispersion_max = max(dispersion),
                         criterion = quasi_aic(first, null$two_stage)))
      stopifnot(sum(vapply(first, `[[`, logical(1), "estimable")) == label$municipalities_estimable)
    }
    if (is.list(pooled)) {
      estimate$two_stage <- list(beta = pooled$coefficients, covariance = pooled$covariance)
      row <- c(row, describe(pooled$coefficients, pooled$covariance),
               list(tau_e10 = pooled$tau[["e10"]], tau_e01 = pooled$tau[["e01"]],
                    tau_e11 = pooled$tau[["e11"]], heterogeneity_p = pooled$q_p,
                    fit_warnings = pooled$warnings))
    }
    rows[[length(rows) + 1]] <- row
    # The other designs against that of the plan, with the same covariates
    for (design in if (!is.null(estimate$case_crossover)) setdiff(names(estimate), "case_crossover")) {
      position <- length(rows) - if (design == "two_stage") 0 else 1
      stopifnot(rows[[position]]$design == design)
      rows[[position]] <- c(rows[[position]], against_plan(estimate$case_crossover, estimate[[design]]))
    }
  }
  rbindlist(rows, fill = TRUE)
}
fit_scenario <- function(job) {
  fit_exposure(jobs$outcome[job], jobs$scenario[job], without_exposure[[jobs$outcome[job]]])
}
fit <- rbindlist(run_parallel(seq_len(nrow(jobs)), fit_scenario, "Scenario fit"), fill = TRUE)
stopifnot(nrow(fit) == nrow(jobs) * length(designs) * length(adjustments),
          anyDuplicated(fit[, .(outcome, design, adjustment, heatwave, ozone)]) == 0,
          fit[estimable == TRUE, !anyNA(or_e11)], fit[estimable == FALSE, all(is.na(or_e11))],
          !anyNA(fit[design == "two_stage", criterion]))
message("Scenarios fitted: ", elapsed())

# The case-crossover design without covariates is the compound model of script
# 32: same deaths in each category, same odds ratios and same REOI. Returns the
# largest difference in units of the standard error: the two programs stop
# their iterations at different points, which shows where a category has few
# deaths.
effects_32 <- fread(file.path(dir_tables, "scenario_effects.csv"), encoding = "UTF-8")[lag == lag_main]
against_script_32 <- function(fitted) {
  mine <- fitted[design == "case_crossover" & adjustment == "none"]
  same <- merge(mine, effects_32, by = c("outcome", "heatwave", "ozone"), suffixes = c("", "_32"))
  stopifnot(nrow(same) == nrow(mine), nrow(same) > 0, all(same$estimable == same$estimable_32),
            same[, all(deaths_e10 == deaths_e10_32 & deaths_e01 == deaths_e01_32 &
                         deaths_e11 == deaths_e11_32 & deaths == deaths_32)])
  same[estimable == TRUE, max(
    abs(log_or_e10 - log(as.numeric(or_e10_32))) / se_e10,
    abs(log_or_e01 - log(as.numeric(or_e01_32))) / se_e01,
    abs(log_or_e11 - log(as.numeric(or_e11_32))) / se_e11,
    abs(reoi - as.numeric(estimate_reoi)) / ((reoi_high - reoi_low) / (2 * z))
  )]
}
stopifnot(nrow(fit[design == "case_crossover" & adjustment == "none"]) == nrow(jobs))
in_standard_errors <- against_script_32(fit)
message(sprintf("Largest difference with the odds ratios and the REOI of script 32: %.1e standard errors",
                in_standard_errors))
stopifnot(in_standard_errors < 1e-4)

# ---- 4. Fit of the scenarios within each model, and the exposure chosen ----------

fit <- merge(fit, null_criteria, by = c("outcome", "design", "adjustment"), sort = FALSE)
fit[, enough_deaths := deaths_e10 >= min_deaths & deaths_e01 >= min_deaths & deaths_e11 >= min_deaths]
fit[, eligible := enough_deaths & municipalities_estimable == n_municipalities]
ranked <- function(criterion, among) {
  out <- rep(NA_integer_, length(criterion))
  use <- among & !is.na(criterion)
  out[use] <- frank(criterion[use], ties.method = "min")
  out
}
fit[, `:=`(
  delta = criterion - min(criterion, na.rm = TRUE),
  delta_null = criterion - criterion_null,
  weight = { w <- rep(NA_real_, .N); w[!is.na(criterion)] <- akaike_weights(criterion[!is.na(criterion)]); w },
  rank = ranked(criterion, rep(TRUE, .N)),
  rank_eligible = ranked(criterion, eligible)
), by = .(outcome, design, adjustment)]
stopifnot(fit[eligible == TRUE, all(estimable) && !anyNA(rank_eligible)],
          fit[, uniqueN(eligible), by = .(outcome, heatwave, ozone)][, all(V1 == 1)])

# Ranks of the scenarios in the three models, as each study specifies its own
rank_columns <- function(d, by) {
  wide <- dcast(merge(d, models, by = c("design", "adjustment")),
                stats::as.formula(paste(paste(by, collapse = " + "), "~ model")),
                value.var = c("criterion", "delta", "weight", "rank", "rank_eligible"))
  wide[]
}
# The scenario chosen: lowest mean rank in the models of the two studies among
# the eligible scenarios; a tie goes to the better rank in the model of the plan
choose <- function(eligible, rank_ma, rank_hu) {
  mean_rank <- (rank_ma + rank_hu) / 2
  best <- rep(FALSE, length(eligible))
  candidates <- which(eligible)
  best[candidates[order(mean_rank[candidates], rank_ma[candidates])[1]]] <- TRUE
  list(mean_rank = mean_rank, best = best)
}
exposures <- rank_columns(fit, c("outcome", "heatwave", "ozone"))
exposures <- merge(unique(fit[, .(outcome, heatwave, ozone, deaths_e10, deaths_e01, deaths_e11,
                                  municipalities_estimable, enough_deaths, eligible)]),
                   exposures, by = c("outcome", "heatwave", "ozone"), sort = FALSE)
exposures <- merge(exposures, scenarios, by = c("heatwave", "ozone"), sort = FALSE)
exposures[, c("mean_rank_studies", "best") := choose(eligible, rank_eligible_ma, rank_eligible_hu),
          by = outcome]
stopifnot(nrow(exposures) == nrow(jobs), exposures[, sum(best), by = outcome][, all(V1 == 1)],
          exposures[best == TRUE, all(eligible)])
# Whether the scenario chosen shares its mean rank with another
exposures[, tied := eligible & mean_rank_studies == mean_rank_studies[best], by = outcome]

deciding <- outcomes[1]
best_scenario <- exposures[outcome == deciding & best == TRUE]
message(sprintf("Exposure chosen for %s mortality: %s with %s (ranks %d and %d of %d eligible scenarios)",
                deciding, best_scenario$heatwave, best_scenario$ozone, best_scenario$rank_eligible_ma,
                best_scenario$rank_eligible_hu, exposures[outcome == deciding, sum(eligible)]))

# ---- 5. The same ranks with one warm season left out ------------------------------

# Criteria of the three models for the deciding outcome without the days of
# one season (0: every day, as a check of this part against part 3)
criteria_without <- function(season) {
  keep_rows <- season_of_row != season
  keep_dates <- season_of_date != season
  y <- deaths[[deciding]]
  null <- list(ma = conditional_fit("case_crossover", y, NULL, "none", keep_rows),
               other = conditional_fit("case_time_series", y, NULL, "none", keep_rows),
               hu = first_stage_without_exposure(y, adjusted, keep_dates))
  rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
    E <- exposure_of[[i]]
    out <- data.table(season_left_out = season, heatwave = scenarios$heatwave[i],
                      ozone = scenarios$ozone[i], criterion_ma = NA_real_, criterion_hu = NA_real_,
                      criterion_other = NA_real_)
    if (all(colSums(E[keep_rows, , drop = FALSE] * y[keep_rows]) > 0)) {
      out$criterion_ma <- conditional_criterion(
        "case_crossover", conditional_fit("case_crossover", y, E, "none", keep_rows), null$ma)
      out$criterion_other <- conditional_criterion(
        "case_time_series", conditional_fit("case_time_series", y, E, "none", keep_rows), null$other)
    }
    out$criterion_hu <- quasi_aic(first_stage(y, E, adjusted, keep_dates, null$hu), null$hu)
    out
  }))
}
stability <- rbindlist(run_parallel(c(0L, seasons$season), criteria_without, "Leave one season out"))
# With every day, the criteria of part 3
whole <- merge(stability[season_left_out == 0], exposures[outcome == deciding],
               by = c("heatwave", "ozone"), suffixes = c("", "_all"))
relative_difference <- function(a, b) max(abs(a / b - 1), na.rm = TRUE)
stopifnot(nrow(whole) == nrow(scenarios),
          identical(is.na(whole$criterion_ma), is.na(whole$criterion_ma_all)),
          relative_difference(whole$criterion_ma, whole$criterion_ma_all) < 1e-10,
          relative_difference(whole$criterion_hu, whole$criterion_hu_all) < 1e-10,
          relative_difference(whole$criterion_other, whole$criterion_other_all) < 1e-10)
stability <- stability[season_left_out != 0]
stability <- merge(stability, exposures[outcome == deciding, .(heatwave, ozone, eligible)],
                   by = c("heatwave", "ozone"), sort = FALSE)
stability <- merge(stability, seasons[, .(season_left_out = season, first_day, last_day, days)],
                   by = "season_left_out", sort = FALSE)
for (model in models$model) {
  criterion <- paste0("criterion_", model)
  stability[, (paste0("delta_", model)) := get(criterion) - min(get(criterion), na.rm = TRUE),
            by = season_left_out]
  stability[, (paste0("rank_eligible_", model)) := ranked(get(criterion), eligible), by = season_left_out]
}
stability[, c("mean_rank_studies", "best") := choose(eligible, rank_eligible_ma, rank_eligible_hu),
          by = season_left_out]
stopifnot(stability[eligible == TRUE, !anyNA(rank_eligible_ma) && !anyNA(rank_eligible_hu)],
          stability[, sum(best), by = season_left_out][, all(V1 == 1)])
# How often each scenario comes first when a season is left out
first_counts <- stability[, .(
  seasons_best = sum(best),
  seasons_first_ma = sum(rank_eligible_ma == 1, na.rm = TRUE),
  seasons_first_hu = sum(rank_eligible_hu == 1, na.rm = TRUE),
  seasons_first_other = sum(rank_eligible_other == 1, na.rm = TRUE),
  worst_rank_ma = max(rank_eligible_ma), worst_rank_hu = max(rank_eligible_hu),
  worst_rank_other = max(rank_eligible_other)
), by = .(heatwave, ozone)]
first_counts[, outcome := deciding]
exposures <- merge(exposures, first_counts, by = c("outcome", "heatwave", "ozone"), all.x = TRUE,
                   sort = FALSE)
message("Seasons left out: ", elapsed())

# ---- 6. The design chosen for each scenario and set of covariates ----------------

# The table of fits `d` with the columns replaces_plan and chosen
design_rule <- function(d) {
  d[design != "case_crossover" & estimable == TRUE,
    replaces_plan := hausman_defined & hausman_p >= rules$hausman_level]
  d[, chosen := {
    passing <- which(!is.na(replaces_plan) & replaces_plan)
    out <- rep(FALSE, .N)
    if (!estimable[design == "case_crossover"]) {
      out                                                      # no estimate, no choice
    } else {
      out[if (length(passing) > 0) passing[which.min(se_e11[passing])] else which(design == "case_crossover")] <- TRUE
      out
    }
  }, by = .(outcome, adjustment, heatwave, ozone)]
  stopifnot(d[, sum(chosen), by = .(outcome, adjustment, heatwave, ozone)][, all(V1 <= 1)],
            d[design == "case_crossover" & estimable == TRUE,
              .N] == d[chosen == TRUE, .N])
  d
}
fit <- design_rule(fit)
best_design <- fit[outcome == deciding & adjustment == "none" & chosen == TRUE &
                     heatwave == best_scenario$heatwave & ozone == best_scenario$ozone, design]
message(sprintf("Design chosen for that exposure, without covariates: %s", best_design))

# ---- 7. Negative control: the exposure of a later day -----------------------------

negative_control <- function(i) {
  y <- deaths[[deciding]]
  E <- exposure_of[[i]]
  later <- category_matrix(scenarios$heatwave[i], scenarios$ozone[i], lag_main - lead_days)
  later_terms <- paste0("later_", categories)
  colnames(later) <- later_terms
  known <- stats::complete.cases(later)                  # the last days have no later exposure
  both <- cbind(E, later)
  result <- function(model, beta, covariance, days_used, units) {
    se <- sqrt(diag(covariance))
    data.table(model = model, term = categories, or = exp(beta), or_low = exp(beta - z * se),
               or_high = exp(beta + z * se), se = se, z = beta / se,
               p_value = 2 * stats::pnorm(-abs(beta / se)), days = days_used, municipalities = units)
  }
  rows <- list()
  for (model in c("ma", "other")) {
    design <- design_of[[model]]
    fitted <- conditional_fit(design, y, both, "none", all_rows)
    scale <- if (design == "case_crossover") 1 else fitted$dispersion
    rows[[model]] <- result(model, fitted$coefficients[later_terms],
                            scale * fitted$covariance[later_terms, later_terms], fitted$days,
                            n_municipalities)
  }
  # Two stages: the days with a later exposure; the municipalities where the
  # six categories have deaths are pooled
  first <- lapply(seq_len(n_municipalities), function(j) {
    keep <- known[rows_of[[j]]]
    rows_j <- rows_of[[j]][keep]
    base <- base_matrix(j, adjusted, keep)
    null <- fit_first_stage(y[rows_j], matrix(0L, length(rows_j), 0), base, start = NULL)
    fit_first_stage(y[rows_j], both[rows_j, , drop = FALSE], base, start = null$base_coefficients)
  })
  pooled <- pool_first_stage(first, later_terms)
  rows$hu <- result("hu", pooled$coefficients, pooled$covariance, sum(known), pooled$units)
  cbind(heatwave = scenarios$heatwave[i], ozone = scenarios$ozone[i], lead_days = lead_days,
        rbindlist(rows[models$model]))
}
controlled <- unique(c(which(scenarios$heatwave == best_scenario$heatwave &
                               scenarios$ozone == best_scenario$ozone), which(scenarios$working)))
negative <- rbindlist(run_parallel(controlled, negative_control, "Negative control"))
negative[, outcome := deciding]
negative <- merge(negative, scenarios, by = c("heatwave", "ozone"), sort = FALSE)
negative[, best := heatwave == best_scenario$heatwave & ozone == best_scenario$ozone]
message("Negative control fitted: ", elapsed())

# ---- 8. The exposure chosen, for every cause of death -----------------------------

chosen_index <- which(scenarios$heatwave == best_scenario$heatwave &
                        scenarios$ozone == best_scenario$ozone)
stopifnot(length(chosen_index) == 1)
E_chosen <- exposure_of[[chosen_index]]
# The two-stage design is fitted to the causes with deaths in the three
# categories in every municipality
pooled_cause <- vapply(causes, function(cause) {
  all(rowsum(E_chosen * deaths[[cause]], days$com) > 0)
}, logical(1))
fit_cause <- function(cause) {
  null_models <- if (cause %in% outcomes) without_exposure[[cause]] else {
    models_without_exposure(deaths[[cause]], two_stage = pooled_cause[[cause]])
  }
  fit_exposure(cause, chosen_index, null_models, first_stage_always = FALSE)
}
cause_fit <- rbindlist(run_parallel(causes, fit_cause, "Cause fit"), fill = TRUE)
stopifnot(nrow(cause_fit) == length(causes) * length(designs) * length(adjustments),
          anyDuplicated(cause_fit[, .(outcome, design, adjustment)]) == 0,
          all(cause_fit$heatwave == best_scenario$heatwave), all(cause_fit$ozone == best_scenario$ozone),
          cause_fit[estimable == TRUE, !anyNA(or_e11)], cause_fit[estimable == FALSE, all(is.na(or_e11))],
          cause_fit[design == "two_stage", all(estimable == pooled_cause[outcome])])
cause_fit[, enough_deaths := deaths_e10 >= min_deaths & deaths_e01 >= min_deaths & deaths_e11 >= min_deaths]

# The outcomes of the choice: the fits of part 3
again <- merge(cause_fit[outcome %in% outcomes],
               fit[heatwave == best_scenario$heatwave & ozone == best_scenario$ozone],
               by = c("outcome", "design", "adjustment"), suffixes = c("", "_3"))
stopifnot(nrow(again) == length(outcomes) * length(designs) * length(adjustments))
for (column in c("deaths_e10", "deaths_e01", "deaths_e11", "municipalities_estimable", "dispersion",
                 paste0("log_or_", categories), paste0("se_", categories), "cov_e10_e01", "cov_e10_e11",
                 "cov_e01_e11", "reoi", "reoi_low", "reoi_high")) {
  stopifnot(isTRUE(all.equal(again[[column]], again[[paste0(column, "_3")]], tolerance = 1e-10)))
}
# Every cause: the case-crossover design without covariates is the model of script 32
cause_standard_errors <- against_script_32(cause_fit)
message(sprintf("Every cause, largest difference with the odds ratios and the REOI of script 32: %.1e standard errors",
                cause_standard_errors))
stopifnot(cause_standard_errors < 1e-4)
cause_fit <- design_rule(cause_fit)

# Deaths attributable to each category of the exposure chosen, with the odds
# ratios of each fit: burden_cells() and attributable_deaths() of
# Code/01_functions.R, as in script 32, with one odds ratio per category for
# all ages
stopifnot(all(rowSums(E_chosen) <= 1))
category_chosen <- c("e00", categories)[1 + drop(E_chosen %*% seq_along(categories))]
# Inhabitants of each municipality over the study years (INE projections, read
# by script 31), for the deaths per inhabitants and year
inhabitants <- fread(file.path(dir_tables, "burden_population.csv"), encoding = "UTF-8")[
  , .(population = sum(total)), by = com]
stopifnot(setequal(inhabitants$com, days$com), !anyNA(inhabitants$population),
          all(inhabitants$population > 0))
# The odds ratios of one fit as attributable_deaths() takes them: the three
# coefficients and their covariance, one set for all ages
odds_ratios_of <- function(f) {
  stopifnot(nrow(f) == 1)
  beta <- c(e10 = f$log_or_e10, e01 = f$log_or_e01, e11 = f$log_or_e11)
  covariance <- matrix(c(f$se_e10^2, f$cov_e10_e01, f$cov_e10_e11,
                         f$cov_e10_e01, f$se_e01^2, f$cov_e01_e11,
                         f$cov_e10_e11, f$cov_e01_e11, f$se_e11^2),
                       3, 3, dimnames = list(categories, categories))
  stopifnot(all(is.finite(beta)), all(is.finite(covariance)))
  list(all = list(beta = beta, covariance = covariance))
}
cause_burden_levels <- lapply(causes, function(cause) {
  daily <- data.table(com = days$com, date = days$date, year = days$year,
                      category = category_chosen, deaths = deaths[[cause]])
  cells <- burden_cells(daily)
  cells[, age_group := "all"]
  exposed <- rbind(cells[, .(exposure_days = sum(days)), by = category],
                   cells[, .(category = "any", exposure_days = sum(days))])
  exposed_municipality <- rbind(cells[, .(exposure_days = sum(days)), by = .(com, category)],
                                cells[, .(category = "any", exposure_days = sum(days)), by = com])
  deaths_municipality <- daily[, .(deaths_total = sum(deaths)), by = com]
  fits <- cause_fit[outcome == cause & estimable == TRUE]
  levels <- lapply(seq_len(nrow(fits)), function(k) {
    f <- fits[k]
    model <- odds_ratios_of(f)
    burden <- attributable_deaths(cells, model, character(0), conf_level)
    burden <- merge(burden, exposed, by = "category", sort = FALSE)
    # The same odds ratios on the days and the deaths of each municipality
    by_municipality <- attributable_deaths(cells, model, "com", conf_level)
    by_municipality <- merge(merge(by_municipality, exposed_municipality, by = c("com", "category")),
                             deaths_municipality, by = "com")
    list(total = cbind(outcome = cause, design = f$design, adjustment = f$adjustment, burden,
                       deaths_total = sum(daily$deaths)),
         municipality = cbind(outcome = cause, design = f$design, adjustment = f$adjustment,
                              by_municipality))
  })
  list(total = rbindlist(lapply(levels, `[[`, "total")),
       municipality = rbindlist(lapply(levels, `[[`, "municipality")))
})
cause_burden <- rbindlist(lapply(cause_burden_levels, `[[`, "total"))
cause_burden[, `:=`(excess_pct_of_deaths = 100 * excess / deaths_total,
                    attributable_pct_of_deaths = 100 * attributable / deaths_total)]
stopifnot(nrow(cause_burden) == cause_fit[estimable == TRUE, .N] * (length(categories) + 1),
          !anyNA(cause_burden$excess), !anyNA(cause_burden$attributable))
cause_burden_municipality <- merge(rbindlist(lapply(cause_burden_levels, `[[`, "municipality")),
                                   inhabitants, by = "com")
# A municipality without deaths of a cause has no share of them
cause_burden_municipality[, `:=`(
  excess_pct_of_deaths = ifelse(deaths_total > 0, 100 * excess / deaths_total, NA_real_),
  attributable_pct_of_deaths = ifelse(deaths_total > 0, 100 * attributable / deaths_total, NA_real_),
  excess_per_100k = 1e5 * excess / population,
  attributable_per_100k = 1e5 * attributable / population
)]
n_municipalities <- uniqueN(days$com)
stopifnot(nrow(cause_burden_municipality) == nrow(cause_burden) * n_municipalities,
          anyDuplicated(cause_burden_municipality[, .(outcome, design, adjustment, com, category)]) == 0,
          !anyNA(cause_burden_municipality$excess), !anyNA(cause_burden_municipality$attributable))
# The municipalities add up to the total: the days, the deaths and the estimates
added <- merge(cause_burden_municipality[, .(exposure_days = sum(exposure_days), expected = sum(expected),
                                             observed = sum(observed), excess = sum(excess),
                                             attributable = sum(attributable)),
                                         by = .(outcome, design, adjustment, category)],
               cause_burden, by = c("outcome", "design", "adjustment", "category"), suffixes = c("", "_total"))
stopifnot(nrow(added) == nrow(cause_burden),
          added[, all(exposure_days == exposure_days_total & observed == observed_total)],
          added[, max(abs(expected - expected_total) / pmax(1, expected_total))] < 1e-10,
          added[, max(abs(excess - excess_total) / pmax(1, abs(excess_total)))] < 1e-10,
          added[, max(abs(attributable - attributable_total) / pmax(1, abs(attributable_total)))] < 1e-10)
# The burden of script 32, for its outcomes: the same days and deaths, and the
# same excess and attributable deaths up to the difference between the two programs
burden_32 <- fread(file.path(dir_tables, "scenario_burden.csv"), encoding = "UTF-8")[
  lag == lag_main & heatwave == best_scenario$heatwave & ozone == best_scenario$ozone]
same_burden <- merge(cause_burden[design == "case_crossover" & adjustment == "none"], burden_32,
                     by = c("outcome", "category"), suffixes = c("", "_32"))
stopifnot(nrow(same_burden) == length(burden_outcomes) * (length(categories) + 1),
          same_burden[, all(exposure_days == exposure_days_32 & observed == observed_32 &
                              deaths_total == deaths_total_32)],
          same_burden[, max(abs(expected - expected_32) / pmax(1, expected))] < 1e-8)
burden_standard_errors <- same_burden[, max(
  abs(excess - excess_32) / ((excess_high - excess_low) / (2 * z)),
  abs(attributable - attributable_32) / ((attributable_high - attributable_low) / (2 * z))
)]
message(sprintf("Burden of the exposure chosen, largest difference with script 32: %.1e standard errors",
                burden_standard_errors))
stopifnot(burden_standard_errors < 1e-4)
# and in each municipality
municipality_32 <- fread(file.path(dir_tables, "scenario_burden_by_municipality.csv"), encoding = "UTF-8")[
  lag == lag_main & heatwave == best_scenario$heatwave & ozone == best_scenario$ozone]
same_municipality <- merge(cause_burden_municipality[design == "case_crossover" & adjustment == "none"],
                           municipality_32, by = c("outcome", "com", "category"), suffixes = c("", "_32"))
stopifnot(nrow(same_municipality) == length(burden_outcomes) * (length(categories) + 1) * n_municipalities,
          same_municipality[, all(exposure_days == exposure_days_32 & observed == observed_32 &
                                    deaths_total == deaths_total_32 & population == population_32)],
          same_municipality[, max(abs(expected - expected_32) / pmax(1, expected))] < 1e-8)
# A municipality without days in a category has no deaths attributed and no interval
in_standard_errors <- function(mine, theirs, low, high) {
  standard_error <- (high - low) / (2 * z)
  ifelse(standard_error > 0, abs(mine - theirs) / standard_error,
         ifelse(abs(mine - theirs) < 1e-9, 0, Inf))
}
municipality_standard_errors <- same_municipality[, max(
  in_standard_errors(excess, excess_32, excess_low, excess_high),
  in_standard_errors(attributable, attributable_32, attributable_low, attributable_high)
)]
message(sprintf("The same in each municipality, largest difference with script 32: %.1e standard errors",
                municipality_standard_errors))
stopifnot(municipality_standard_errors < 1e-4)

# The model of each study among the designs and sets of covariates, and the
# causes in the order of the configuration
in_order <- function(d) {
  d <- merge(d, models, by = c("design", "adjustment"), all.x = TRUE, sort = FALSE)
  d[order(match(outcome, causes), match(design, designs), match(adjustment, adjustments))]
}
cause_fit <- in_order(cause_fit)
cause_burden <- in_order(cause_burden)
cause_burden_municipality <- in_order(cause_burden_municipality)
cause_burden_municipality <- merge(cause_burden_municipality,
                                   municipalities[, .(com = code, municipality = name)], by = "com")
cause_burden_municipality <- cause_burden_municipality[
  order(match(outcome, causes), match(design, designs), match(adjustment, adjustments), com,
        match(category, c(categories, "any")))]
# The criteria of fit compare scenarios within a model, not causes: they are left out
cause_fit[, c("criterion_name", "parameters", "loglik", "deviance", "criterion") := NULL]
setcolorder(cause_fit, c("outcome", "design", "adjustment", "model", "heatwave", "ozone", "deaths",
                         "deaths_e00", "deaths_e10", "deaths_e01", "deaths_e11",
                         "municipalities_estimable", "estimable", "enough_deaths"))
setcolorder(cause_burden, c("outcome", "design", "adjustment", "model", "category", "exposure_days",
                            "deaths_total"))
setcolorder(cause_burden_municipality, c("outcome", "design", "adjustment", "model", "com", "municipality",
                                         "category", "exposure_days", "deaths_total", "population"))
message("Causes fitted: ", elapsed())

# ---- 9. Every scenario: the deaths attributable to it in each design ---------------

# The two estimates of part 8 for every scenario of part 3 and the outcomes of
# the choice, with the odds ratios of each design and set of covariates that
# gives an estimate. The days, the deaths expected and those observed are the
# same for every design: where the designs differ in the odds ratios, they
# differ in the deaths.
# The deaths of `outcome_id` attributable to scenario `i` with the odds ratios
# of each fit of `fits` (rows of fit_exposure() with an estimate)
burden_of_fits <- function(i, outcome_id, fits) {
  E <- exposure_of[[i]]
  stopifnot(all(rowSums(E) <= 1), all(fits$outcome == outcome_id), all(fits$estimable),
            all(fits$heatwave == scenarios$heatwave[i]), all(fits$ozone == scenarios$ozone[i]))
  category <- c("e00", categories)[1 + drop(E %*% seq_along(categories))]
  daily <- data.table(com = days$com, date = days$date, year = days$year, category = category,
                      deaths = deaths[[outcome_id]])
  cells <- burden_cells(daily)
  cells[, age_group := "all"]
  exposed <- rbind(cells[, .(exposure_days = sum(days)), by = category],
                   cells[, .(category = "any", exposure_days = sum(days))])
  rbindlist(lapply(seq_len(nrow(fits)), function(k) {
    burden <- attributable_deaths(cells, odds_ratios_of(fits[k]), character(0), conf_level)
    burden <- merge(burden, exposed, by = "category", sort = FALSE)
    cbind(outcome = outcome_id, heatwave = scenarios$heatwave[i], ozone = scenarios$ozone[i],
          design = fits$design[k], adjustment = fits$adjustment[k], burden,
          deaths_total = sum(daily$deaths))
  }))
}
scenario_burden <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
  rbindlist(lapply(outcomes, function(outcome_id) {
    burden_of_fits(i, outcome_id, fit[outcome == outcome_id & heatwave == scenarios$heatwave[i] &
                                        ozone == scenarios$ozone[i] & estimable == TRUE])
  }))
}))
scenario_burden[, `:=`(excess_pct_of_deaths = 100 * excess / deaths_total,
                       attributable_pct_of_deaths = 100 * attributable / deaths_total)]
stopifnot(nrow(scenario_burden) == fit[estimable == TRUE, .N] * (length(categories) + 1),
          anyDuplicated(scenario_burden[, .(outcome, heatwave, ozone, design, adjustment, category)]) == 0,
          !anyNA(scenario_burden$excess), !anyNA(scenario_burden$attributable))
# The three categories add up to the row of the three together
added <- merge(scenario_burden[category != "any", .(excess = sum(excess), attributable = sum(attributable),
                                                     exposure_days = sum(exposure_days)),
                               by = .(outcome, heatwave, ozone, design, adjustment)],
               scenario_burden[category == "any"], by = c("outcome", "heatwave", "ozone", "design", "adjustment"),
               suffixes = c("", "_any"))
stopifnot(nrow(added) == fit[estimable == TRUE, .N], added[, all(exposure_days == exposure_days_any)],
          added[, max(abs(excess - excess_any) / pmax(1, abs(excess_any)))] < 1e-10,
          added[, max(abs(attributable - attributable_any) / pmax(1, abs(attributable_any)))] < 1e-10)
# The exposure chosen: the numbers of part 8
again <- merge(scenario_burden[heatwave == best_scenario$heatwave & ozone == best_scenario$ozone],
               cause_burden, by = c("outcome", "design", "adjustment", "category"), suffixes = c("", "_8"))
stopifnot(nrow(again) == cause_burden[outcome %in% outcomes, .N],
          isTRUE(all.equal(again$excess, again$excess_8, tolerance = 1e-12)),
          isTRUE(all.equal(again$excess_low, again$excess_low_8, tolerance = 1e-12)),
          isTRUE(all.equal(again$attributable, again$attributable_8, tolerance = 1e-12)))
# Every scenario: the case-crossover design without covariates is the model of script 32
every_32 <- fread(file.path(dir_tables, "scenario_burden.csv"), encoding = "UTF-8")[lag == lag_main]
same_scenarios <- merge(scenario_burden[design == "case_crossover" & adjustment == "none"], every_32,
                        by = c("outcome", "heatwave", "ozone", "category"), suffixes = c("", "_32"))
stopifnot(nrow(same_scenarios) == length(intersect(outcomes, burden_outcomes)) * nrow(scenarios) *
            (length(categories) + 1),
          same_scenarios[, all(exposure_days == exposure_days_32 & observed == observed_32 &
                                 deaths_total == deaths_total_32)],
          same_scenarios[, max(abs(expected - expected_32) / pmax(1, expected))] < 1e-8)
scenario_standard_errors <- same_scenarios[, max(
  in_standard_errors(excess, excess_32, excess_low, excess_high),
  in_standard_errors(attributable, attributable_32, attributable_low, attributable_high)
)]
message(sprintf("Burden of every scenario, largest difference with script 32: %.1e standard errors",
                scenario_standard_errors))
stopifnot(scenario_standard_errors < 1e-4)
scenario_burden <- merge(scenario_burden, models, by = c("design", "adjustment"), all.x = TRUE, sort = FALSE)
scenario_burden <- scenario_burden[order(match(outcome, outcomes), match(design, designs),
                                         match(adjustment, adjustments), heatwave, ozone,
                                         match(category, c(categories, "any")))]
setcolorder(scenario_burden, c("outcome", "design", "adjustment", "model", "heatwave", "ozone", "category",
                               "exposure_days", "deaths_total"))
message("Scenarios, deaths attributable in each design: ", elapsed())

# ---- 10. Every scenario, for every cause of death ----------------------------------

# Parts 3 and 9 for the causes that are not outcomes of the choice: every
# scenario in the three designs with each set of covariates, and the deaths
# attributable to it. No scenario is chosen and no fit is compared, so the first
# stage of the two-stage design is fitted only where its pooled estimate exists
# (as in part 8), and a model without a finite estimate is recorded as not
# estimable instead of stopping the script.
other_causes <- setdiff(causes, outcomes)
# The two-stage design needs its models without exposure for the causes with
# deaths in the three categories in every municipality in some scenario
pooled_somewhere <- vapply(other_causes, function(cause) {
  any(vapply(exposure_of, function(E) all(rowsum(E * deaths[[cause]], days$com) > 0), logical(1)))
}, logical(1))
# A municipality with a warm season without deaths of a cause has no finite
# level for that season: the first stage cannot be fitted to that cause, and
# its rows say so
without_exposure_causes <- setNames(run_parallel(other_causes, function(cause) {
  null_models <- models_without_exposure(deaths[[cause]], two_stage = FALSE)
  if (pooled_somewhere[[cause]]) {
    for (adjustment in adjustments) {
      null_models[[adjustment]]$two_stage <- tryCatch(
        first_stage_without_exposure(deaths[[cause]], adjustment, all_dates),
        error = function(e) conditionMessage(e)
      )
    }
  }
  null_models
}, "Models without exposure of a cause"), other_causes)
cause_jobs <- CJ(outcome = other_causes, scenario = seq_len(nrow(scenarios)), sorted = FALSE)
fit_cause_scenario <- function(job) {
  cause <- cause_jobs$outcome[job]
  i <- cause_jobs$scenario[job]
  fitted <- fit_exposure(cause, i, without_exposure_causes[[cause]], first_stage_always = FALSE,
                         strict = FALSE)
  list(fit = fitted, burden = burden_of_fits(i, cause, fitted[estimable == TRUE]))
}
cause_scenarios <- if (nrow(cause_jobs) > 0) {
  run_parallel(seq_len(nrow(cause_jobs)), fit_cause_scenario, "Scenario fit of a cause")
}
# With the outcomes of the choice, whose fits and deaths are those of parts 3 and 9.
# The columns are those of the table of part 8, without the rule of the design,
# which is applied to the outcomes of the choice only
shared <- function(d, columns) d[, intersect(columns, names(d)), with = FALSE]
fit_columns <- setdiff(names(cause_fit), c("model", "replaces_plan", "chosen"))
burden_columns <- setdiff(names(scenario_burden), "model")
scenario_cause_fit <- rbind(
  shared(fit, fit_columns),
  shared(rbindlist(lapply(cause_scenarios, `[[`, "fit"), fill = TRUE), fit_columns), fill = TRUE
)
scenario_cause_burden <- rbind(
  shared(scenario_burden, burden_columns),
  shared(rbindlist(lapply(cause_scenarios, `[[`, "burden"), fill = TRUE), burden_columns), fill = TRUE
)
scenario_cause_fit[, enough_deaths := deaths_e10 >= min_deaths & deaths_e01 >= min_deaths &
                     deaths_e11 >= min_deaths]
scenario_cause_burden[, `:=`(excess_pct_of_deaths = 100 * excess / deaths_total,
                             attributable_pct_of_deaths = 100 * attributable / deaths_total)]
stopifnot(setequal(names(scenario_cause_fit), fit_columns),
          setequal(names(scenario_cause_burden), burden_columns))
n_fits <- length(causes) * nrow(scenarios) * length(designs) * length(adjustments)
stopifnot(nrow(scenario_cause_fit) == n_fits,
          anyDuplicated(scenario_cause_fit[, .(outcome, design, adjustment, heatwave, ozone)]) == 0,
          scenario_cause_fit[estimable == TRUE, !anyNA(or_e11) && all(is.finite(c(se_e10, se_e01, se_e11)))],
          scenario_cause_fit[estimable == FALSE, all(is.na(or_e11))],
          !anyNA(scenario_cause_fit$enough_deaths),
          # A model that was fitted and has no estimate says why
          scenario_cause_fit[estimable == FALSE & design != "two_stage" & deaths_e10 > 0 & deaths_e01 > 0 &
                               deaths_e11 > 0, !anyNA(fit_warnings)],
          nrow(scenario_cause_burden) == scenario_cause_fit[estimable == TRUE, .N] * (length(categories) + 1),
          anyDuplicated(scenario_cause_burden[, .(outcome, heatwave, ozone, design, adjustment, category)]) == 0,
          !anyNA(scenario_cause_burden$excess), !anyNA(scenario_cause_burden$attributable))
not_fitted <- scenario_cause_fit[estimable == FALSE & !is.na(fit_warnings) & design != "two_stage"]
message(sprintf("Every scenario for every cause: %d fits, %d with an estimate; %d conditional fits without a finite estimate%s",
                n_fits, scenario_cause_fit[estimable == TRUE, .N], nrow(not_fitted),
                if (nrow(not_fitted) > 0) {
                  sprintf(" (at most %d deaths in their smallest category)",
                          not_fitted[, max(pmin(deaths_e10, deaths_e01, deaths_e11))])
                } else ""))
# A model with enough deaths in every category of every cause has its estimate
stopifnot(scenario_cause_fit[enough_deaths == TRUE & design != "two_stage", all(estimable)])
# The three categories add up to the row of the three together
added <- merge(scenario_cause_burden[category != "any", .(excess = sum(excess), attributable = sum(attributable),
                                                           exposure_days = sum(exposure_days)),
                                     by = .(outcome, heatwave, ozone, design, adjustment)],
               scenario_cause_burden[category == "any"],
               by = c("outcome", "heatwave", "ozone", "design", "adjustment"), suffixes = c("", "_any"))
stopifnot(nrow(added) == scenario_cause_fit[estimable == TRUE, .N],
          added[, all(exposure_days == exposure_days_any)],
          added[, max(abs(excess - excess_any) / pmax(1, abs(excess_any)))] < 1e-10,
          added[, max(abs(attributable - attributable_any) / pmax(1, abs(attributable_any)))] < 1e-10)
# The exposure chosen: the fits and the deaths of part 8, for every cause
again <- merge(scenario_cause_fit[heatwave == best_scenario$heatwave & ozone == best_scenario$ozone],
               cause_fit, by = c("outcome", "design", "adjustment"), suffixes = c("", "_8"))
stopifnot(nrow(again) == nrow(cause_fit), all(again$estimable == again$estimable_8))
for (column in c("deaths_e10", "deaths_e01", "deaths_e11", "municipalities_estimable",
                 paste0("log_or_", categories), paste0("se_", categories), "reoi", "reoi_low", "reoi_high")) {
  stopifnot(isTRUE(all.equal(again[[column]], again[[paste0(column, "_8")]], tolerance = 1e-10)))
}
again <- merge(scenario_cause_burden[heatwave == best_scenario$heatwave & ozone == best_scenario$ozone],
               cause_burden, by = c("outcome", "design", "adjustment", "category"), suffixes = c("", "_8"))
stopifnot(nrow(again) == nrow(cause_burden),
          isTRUE(all.equal(again$excess, again$excess_8, tolerance = 1e-10)),
          isTRUE(all.equal(again$excess_low, again$excess_low_8, tolerance = 1e-10)),
          isTRUE(all.equal(again$attributable, again$attributable_8, tolerance = 1e-10)))
# Every cause and scenario: the case-crossover design without covariates is the
# model of script 32. The deaths of each category are the same in every
# scenario; the estimates are compared where every category has enough deaths
# (with fewer, script 32 keeps estimates that are not finite here)
plan_fits <- merge(scenario_cause_fit[design == "case_crossover" & adjustment == "none"], effects_32,
                   by = c("outcome", "heatwave", "ozone"), suffixes = c("", "_32"))
stopifnot(nrow(plan_fits) == length(causes) * nrow(scenarios),
          plan_fits[, all(deaths_e10 == deaths_e10_32 & deaths_e01 == deaths_e01_32 &
                            deaths_e11 == deaths_e11_32 & deaths == deaths_32)],
          plan_fits[enough_deaths == TRUE, all(estimable_32)])
scenario_cause_standard_errors <- against_script_32(scenario_cause_fit[enough_deaths == TRUE])
message(sprintf("Every scenario for every cause, largest difference with script 32: %.1e standard errors",
                scenario_cause_standard_errors))
stopifnot(scenario_cause_standard_errors < 1e-4)
in_scenario_order <- function(d) {
  d <- merge(d, models, by = c("design", "adjustment"), all.x = TRUE, sort = FALSE)
  d[order(match(outcome, causes), match(design, designs), match(adjustment, adjustments), heatwave, ozone)]
}
scenario_cause_fit <- in_scenario_order(scenario_cause_fit)
scenario_cause_burden <- in_scenario_order(scenario_cause_burden)
scenario_cause_burden <- scenario_cause_burden[
  order(match(outcome, causes), match(design, designs), match(adjustment, adjustments), heatwave, ozone,
        match(category, c(categories, "any")))]
setcolorder(scenario_cause_fit, c("outcome", "design", "adjustment", "model", "heatwave", "ozone", "deaths",
                                  "deaths_e00", "deaths_e10", "deaths_e01", "deaths_e11",
                                  "municipalities_estimable", "estimable", "enough_deaths"))
setcolorder(scenario_cause_burden, c("outcome", "design", "adjustment", "model", "heatwave", "ozone", "category",
                                     "exposure_days", "deaths_total"))
message("Scenarios of every cause fitted: ", elapsed())

# ---- 11. Tables ------------------------------------------------------------------

fit <- merge(fit, exposures[, .(outcome, heatwave, ozone, working, best)],
             by = c("outcome", "heatwave", "ozone"), sort = FALSE)
fit[, design := factor(design, levels = designs)]
setorder(fit, outcome, design, adjustment, heatwave, ozone)
fit[, design := as.character(design)]
leading <- c("outcome", "design", "adjustment", "heatwave", "ozone", "working", "best", "deaths",
             "deaths_e00", "deaths_e10", "deaths_e01", "deaths_e11", "municipalities_estimable",
             "estimable", "enough_deaths", "eligible", "criterion_name", "parameters", "loglik",
             "deviance", "dispersion", "dispersion_min", "dispersion_max", "criterion",
             "criterion_null", "delta_null", "delta", "weight", "rank", "rank_eligible")
setcolorder(fit, leading)
setorder(exposures, outcome, heatwave, ozone)
setcolorder(exposures, c("outcome", "heatwave", "ozone", "working", "best", "tied", "eligible",
                         "enough_deaths", "municipalities_estimable", "mean_rank_studies"))
setorder(stability, season_left_out, heatwave, ozone)
setcolorder(stability, c("season_left_out", "first_day", "last_day", "days", "heatwave", "ozone",
                         "eligible", "best", "mean_rank_studies"))
setcolorder(negative, c("outcome", "heatwave", "ozone", "working", "best", "lead_days", "model"))

fwrite(fit, file.path(dir_tables, "selection_fit.csv"))
fwrite(exposures, file.path(dir_tables, "selection_exposures.csv"))
fwrite(stability, file.path(dir_tables, "selection_stability.csv"))
fwrite(negative, file.path(dir_tables, "selection_negative_control.csv"))
fwrite(seasons, file.path(dir_tables, "selection_seasons.csv"))
fwrite(covariate_knots, file.path(dir_tables, "selection_covariates.csv"))
fwrite(cause_fit, file.path(dir_tables, "selection_causes.csv"))
fwrite(cause_burden, file.path(dir_tables, "selection_causes_burden.csv"))
fwrite(cause_burden_municipality, file.path(dir_tables, "selection_causes_burden_by_municipality.csv"))
fwrite(scenario_burden, file.path(dir_tables, "selection_burden.csv"))
fwrite(scenario_cause_fit, file.path(dir_tables, "selection_scenario_causes.csv"))
fwrite(scenario_cause_burden, file.path(dir_tables, "selection_scenario_causes_burden.csv"))

cat("\nFit of the scenarios for", deciding, "mortality, lag", lag_main,
    ": the five with the lowest mean rank in the models of the two studies\n")
print(exposures[outcome == deciding & eligible == TRUE][order(mean_rank_studies, rank_eligible_ma)][
  1:5, .(heatwave, ozone, rank_ma = rank_eligible_ma, rank_hu = rank_eligible_hu,
         rank_other = rank_eligible_other, delta_ma = round(delta_ma, 1), delta_hu = round(delta_hu, 1),
         seasons_best)])
cat("\nThe three designs for that exposure\n")
print(fit[outcome == deciding & best == TRUE,
          .(design, adjustment, or_e10 = round(or_e10, 3), or_e01 = round(or_e01, 3),
            or_e11 = round(or_e11, 3), se_e11 = round(se_e11, 4), hausman_p = round(hausman_p, 3),
            chosen)])
cat("\nNegative control (", lead_days, "days later )\n")
print(negative[, .(heatwave, ozone, model, term, or = round(or, 3), or_low = round(or_low, 3),
                   or_high = round(or_high, 3))])
cat("\nThat exposure for every cause of death, in the model of each study and in the model of another type\n")
print(merge(cause_fit[!is.na(model), .(outcome, model, estimable, municipalities_estimable, deaths_e10,
                                       or_e10 = round(or_e10, 3), or_e01 = round(or_e01, 3),
                                       or_e11 = round(or_e11, 3), reoi = round(reoi, 3))],
            cause_burden[!is.na(model) & category == "any",
                         .(outcome, model, excess = round(excess), excess_low = round(excess_low),
                           excess_high = round(excess_high))],
            by = c("outcome", "model"), all.x = TRUE, sort = FALSE))
message("Wrote the tables of the choice of exposure and model: ", elapsed())
