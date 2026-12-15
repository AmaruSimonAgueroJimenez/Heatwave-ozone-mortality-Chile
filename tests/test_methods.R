# test_methods.R
# Checks of the shared functions against independent calculations.
# Run from the project root:  Rscript tests/test_methods.R
# Every check stops with an error when it fails.

suppressPackageStartupMessages(library(survival))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
set.seed(20261123)

check <- function(label, condition) {
  if (!isTRUE(condition)) stop("FAILED: ", label, call. = FALSE)
  cat("ok  ", label, "\n")
}

# ---- 1. Consecutive-day flag against run lengths ----------------------------
exceed <- rbinom(5000, 1, 0.3)
runs <- rle(exceed)
position_in_run <- unlist(lapply(runs$lengths, seq_len))
for (n in 2:4) {
  expected <- as.integer(exceed == 1 & position_in_run >= n)
  got <- consecutive_flag(exceed, n)
  check(sprintf("consecutive_flag, n = %d, equals the run-length definition", n),
        all(got[n:5000] == expected[n:5000]) && all(is.na(got[seq_len(n - 1)])))
}
with_gap <- c(1, 1, NA, 1, 1, 1)
check("consecutive_flag returns NA when the window holds a missing day",
      identical(consecutive_flag(with_gap, 2), c(NA, 1L, NA, NA, 1L, 1L)))

# ---- 2. Excess heat factor on a hand-made series ----------------------------
tmax <- c(rep(30, 40), 36, 37, 38)
tmin <- c(rep(14, 40), 18, 19, 20)
ehf <- excess_heat_factor(tmax, tmin, is_reference = rep(TRUE, 43), n_days = 3,
                          accl_days = 30, prob = 0.5)
# TAD uses the minimum of the next day: it is 22 on days 1 to 39, (30 + 18) / 2
# = 24 on day 40, (36 + 19) / 2 = 27.5 on day 41 and (37 + 20) / 2 = 28.5 on
# day 42. On day 42 the 3-day mean is (24 + 27.5 + 28.5) / 3, the reference
# (median) is 22 and the 30-day mean is (27 * 22 + 24 + 27.5 + 28.5) / 30.
mean_3d <- (24 + 27.5 + 28.5) / 3
expected_42 <- (mean_3d - 22) * max(1, mean_3d - (27 * 22 + 24 + 27.5 + 28.5) / 30)
check("excess_heat_factor matches the hand calculation",
      isTRUE(all.equal(ehf$ehf[42], expected_42)) && isTRUE(all.equal(ehf$tad[41], 27.5)))

# ---- 3. Daily ozone summaries -----------------------------------------------
# Day 1 is a flat day (the running means of the first hours of a series are
# incomplete), day 2 has eight hours at 50 ppb, day 3 has 10 valid hours.
hourly <- data.table(date = rep(as.Date("2015-01-01") + 0:2, each = 24), hour = rep(0:23, 3),
                     value = c(rep(10, 24), rep(10, 10), rep(50, 8), rep(10, 6),
                               rep(NA, 14), rep(20, 10)))
daily <- daily_from_hourly(hourly, min_hours = 12, mda8_min_hours = 6, mda8_min_windows = 18)
check("daily_from_hourly: 24-hour mean and MDA8 of a known day",
      isTRUE(all.equal(daily$mean24[2], (16 * 10 + 8 * 50) / 24)) &&
      isTRUE(all.equal(daily$mda8[2], 50)))
check("daily_from_hourly: a day with 10 valid hours has no 24-hour mean",
      is.na(daily$mean24[3]) && daily$n_hours[3] == 10)

# ---- 4. ICD-10 ranges -------------------------------------------------------
codes <- c("A00", "R99", "S00", "U07", "I21", "I20", "I26", "J44", "J45")
check("icd10_in_ranges: non-accidental A00-R99",
      identical(icd10_in_ranges(codes, "A00-R99"), c(TRUE, TRUE, FALSE, FALSE, rep(TRUE, 5))))
check("icd10_in_ranges: several ranges",
      identical(icd10_in_ranges(codes, c("I20-I25", "J41-J44")),
                c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE)))
# COVID-19 is named by codes of four characters, and the warm season by its months
check("icd10_codes_text, all_causes_codes: the codes of COVID-19 as the ICD-10 writes them",
      identical(icd10_codes_text(c("U071", "U072")), "U07.1 and U07.2") &&
      identical(icd10_codes_text("U071"), "U07.1") &&
      identical(icd10_codes_text(c("A000", "B011", "C022")), "A00.0, B01.1 and C02.2") &&
      identical(all_causes_codes(c("U071", "U072")), "every code except U07.1 and U07.2") &&
      inherits(try(icd10_codes_text("U07"), silent = TRUE), "try-error"))
covid_configured <- unlist(get_param("mortality_description", "covid19_codes"))
check("the codes of COVID-19 of the configuration lie outside every cause group of the plan",
      length(covid_configured) >= 1 &&
      !any(vapply(get_param("mortality", "cause_groups"),
                  function(ranges) any(icd10_in_ranges(substr(covid_configured, 1, 3), unlist(ranges))),
                  logical(1))))
check("warm_season_span: the season in words; months that do not follow one another stop it",
      identical(warm_season_span(c(11, 12, 1, 2, 3)), "November to March") &&
      identical(warm_season_span(c(1, 2)), "January to February") &&
      identical(warm_season_span(get_param("study", "warm_season_months")), "November to March") &&
      inherits(try(warm_season_span(c(11, 1, 2)), silent = TRUE), "try-error"))

# ---- 5. Referent days and lagged exposures ----------------------------------
toy_deaths <- data.table(id = 1:3, com = c(1L, 1L, 2L),
                         date = as.Date(c("2015-01-01", "2015-01-29", "2016-02-29")))
toy_cc <- build_case_crossover(toy_deaths)
same_stratum <- toy_cc[, all(year(date) == year(case_date) & month(date) == month(case_date) &
                             wday(date) == wday(case_date))]
check("build_case_crossover: referents share year, month and weekday with the day of death",
      same_stratum && identical(toy_cc[, .N, by = id]$N, c(5L, 5L, 5L)))
# The days are compared as calendar days: R stores the dates of a daily sequence
# as whole numbers from version 4.5.0 and as doubles before, so identical() on
# the Date vectors would depend on the R version.
thursdays <- toy_cc[id == 1, date]
check("build_case_crossover: the Thursdays of January 2015",
      inherits(thursdays, "Date") &&
        identical(format(thursdays, "%Y-%m-%d"),
                  c("2015-01-01", "2015-01-08", "2015-01-15", "2015-01-22", "2015-01-29")))
toy_exposure <- CJ(com = 1:2, date = as.Date("2015-01-01") + 0:9)
toy_exposure[, x := as.numeric(seq_len(.N)) + 100 * com]
toy_lagged <- lagged_exposure(toy_exposure, "x", 0:3)
check("lagged_exposure: lag k is the value k days earlier in the same municipality",
      toy_lagged[com == 2 & date == as.Date("2015-01-05"), x_lag2] ==
        toy_exposure[com == 2 & date == as.Date("2015-01-03"), x] &&
      is.na(toy_lagged[com == 2 & date == as.Date("2015-01-02"), x_lag3]) &&
      isTRUE(all.equal(toy_lagged$x_lag0, toy_exposure$x)))

# ---- 6. Additive interaction against msm::deltamethod -----------------------
b <- c(e10 = log(1.08), e01 = log(1.03), e11 = log(1.20))
V <- matrix(c(4, 1, 1.5, 1, 3, 1.2, 1.5, 1.2, 6), 3) * 1e-4
ours <- additive_interaction(b, V, conf_level = 0.95)
se_reoi <- msm::deltamethod(~ exp(x3) - exp(x1) - exp(x2) + 1, b, V)
se_ap <- msm::deltamethod(~ (exp(x3) - exp(x1) - exp(x2) + 1) / exp(x3), b, V)
se_log_s <- msm::deltamethod(~ log((exp(x3) - 1) / (exp(x1) + exp(x2) - 2)), b, V)
z <- qnorm(0.975)
check("additive_interaction: REOI = OR11 - OR10 - OR01 + 1",
      isTRUE(all.equal(ours$estimate[1], 1.20 - 1.08 - 1.03 + 1)))
check("additive_interaction: delta-method intervals equal msm::deltamethod",
      isTRUE(all.equal(ours$high[1] - ours$estimate[1], z * se_reoi)) &&
      isTRUE(all.equal(ours$high[2] - ours$estimate[2], z * se_ap)) &&
      isTRUE(all.equal(log(ours$high[3]) - log(ours$estimate[3]), z * se_log_s)))

# ---- 7. Case-crossover pipeline on simulated deaths with known effects ------
# Two binary exposures on a municipality-day grid, a seasonal baseline that the
# design must remove, and true odds ratios OR10 = 1.10, OR01 = 1.05, OR11 = 1.30.
grid <- CJ(com = 1:20, date = seq(as.Date("2011-11-01"), as.Date("2014-03-31"), by = "day"))
grid <- grid[month(date) %in% c(11, 12, 1, 2, 3)]
grid[, hw := rbinom(.N, 1, 0.15)]
grid[, oz := rbinom(.N, 1, plogis(-1 + 1.2 * hw))]          # correlated exposures
truth <- c(e10 = log(1.10), e01 = log(1.05), e11 = log(1.30))
grid[, baseline := 6 * exp(0.3 * cos(2 * pi * yday(date) / 365) + 0.1 * com / 20)]
grid[, rate := baseline * exp(truth[["e10"]] * (hw == 1 & oz == 0) +
                              truth[["e01"]] * (hw == 0 & oz == 1) +
                              truth[["e11"]] * (hw == 1 & oz == 1))]
grid[, n := rpois(.N, rate)]
deaths <- grid[rep(seq_len(.N), n), .(com, date)]
deaths[, id := .I]
cc <- build_case_crossover(deaths)
cc <- merge(cc, grid[, .(com, date, hw, oz)], by = c("com", "date"))
cc[, `:=`(e10 = as.integer(hw == 1 & oz == 0), e01 = as.integer(hw == 0 & oz == 1),
          e11 = as.integer(hw == 1 & oz == 1))]

individual <- clogit(case ~ e10 + e01 + e11 + strata(id), data = cc, method = "exact")
collapsed <- collapse_case_crossover(cc)
collapsed <- merge(collapsed, grid[, .(com, date, hw, oz)], by = c("com", "date"))
collapsed[, `:=`(e10 = as.integer(hw == 1 & oz == 0), e01 = as.integer(hw == 0 & oz == 1),
                 e11 = as.integer(hw == 1 & oz == 1))]
weighted <- fit_conditional_logit(collapsed, c("e10", "e01", "e11"))
check("collapsed weighted fit equals the individual conditional logistic fit (coefficients)",
      isTRUE(all.equal(unname(coef(weighted)), unname(coef(individual)), tolerance = 1e-6)))
check("collapsed weighted fit equals the individual fit (standard errors)",
      isTRUE(all.equal(unname(sqrt(diag(vcov(weighted)))), unname(sqrt(diag(vcov(individual)))),
                       tolerance = 1e-5)))
check("number of deaths carried by the collapsed fit", weighted$n_deaths == nrow(deaths))
z_scores <- (coef(weighted) - truth) / sqrt(diag(vcov(weighted)))
cat("     simulated deaths:", nrow(deaths), " estimates:",
    paste(sprintf("%.3f", exp(coef(weighted))), collapse = ", "),
    " truth: 1.100, 1.050, 1.300  z:", paste(sprintf("%.2f", z_scores), collapse = ", "), "\n")
check("estimates recover the true odds ratios (within 3 standard errors)",
      all(abs(z_scores) < 3))
interaction <- additive_interaction(coef(weighted), vcov(weighted), conf_level = 0.95)
true_reoi <- 1.30 - 1.10 - 1.05 + 1
check("the REOI interval covers the true value",
      interaction$low[1] <= true_reoi && true_reoi <= interaction$high[1])

# ---- 8. Compound model with further terms ------------------------------------
direct <- additive_interaction(coef(weighted), vcov(weighted), conf_level = 0.95)
shared <- compound_results(collapsed, conf_level = 0.95)
check("compound_results without adjustment equals the direct calculation",
      isTRUE(all.equal(shared$interaction[measure != "multiplicative ratio"], direct)) &&
      isTRUE(all.equal(unname(coef(shared$fit)), unname(coef(weighted)))))
collapsed[, noise := rnorm(.N)]
adjusted <- compound_results(collapsed, conf_level = 0.95, adjust = "noise")
check("compound_results keeps the three categories first when a covariate is added",
      identical(adjusted$or$term, c("e10", "e01", "e11", "noise")) &&
      max(abs(coef(adjusted$fit)[1:3] - coef(weighted))) < 0.01)

# A cause or a group with few deaths: the model where it can be fitted
wide <- compound_wide(collapsed, conf_level = 0.95, min_deaths = 20)
check("compound_wide: one row with the deaths of each category, the odds ratios and the REOI of compound_results",
      nrow(wide) == 1 && wide$estimable && wide$enough_deaths && wide$deaths == nrow(deaths) &&
      wide$deaths_e11 == collapsed[case == 1 & e11 == 1, sum(n_deaths)] &&
      isTRUE(all.equal(c(wide$or_e10, wide$or_e01, wide$or_e11), unname(exp(coef(weighted))))) &&
      isTRUE(all.equal(c(wide$estimate_reoi, wide$low_reoi, wide$high_reoi),
                       unname(unlist(direct[measure == "REOI", .(estimate, low, high)])))))
# The same deaths without those of the days with both exposures: that category has no odds ratio
no_both <- collapsed[!stratum %in% collapsed[case == 1 & e11 == 1, stratum]]
empty_row <- compound_wide(no_both, conf_level = 0.95, min_deaths = 20)
check("compound_wide: a category without deaths is not estimable; the row keeps its columns and its counts",
      identical(names(empty_row), names(wide)) && !empty_row$estimable && !empty_row$enough_deaths &&
      empty_row$deaths_e11 == 0 && empty_row$deaths == no_both[case == 1, sum(n_deaths)] &&
      all(is.na(unlist(empty_row[, compound_wide_columns(), with = FALSE]))) &&
      grepl("without deaths", empty_row$fit_warnings))
check("compound_flags: estimable with deaths in every category; enough deaths from the minimum on",
      identical(unlist(compound_flags(data.table(deaths_e10 = 25, deaths_e01 = 300, deaths_e11 = 19), 20)),
                c(estimable = TRUE, enough_deaths = FALSE)) &&
      compound_flags(data.table(deaths_e10 = 20, deaths_e01 = 20, deaths_e11 = 20), 20)$enough_deaths &&
      !compound_flags(data.table(deaths_e10 = 0, deaths_e01 = 20, deaths_e11 = 20), 20)$estimable)
check("try_compound: the results of compound_results when the model is estimable, with further terms too",
      isTRUE(all.equal(try_compound(collapsed, 0.95, 20, adjust = "noise")$result$or, adjusted$or)) &&
      is.null(try_compound(no_both, 0.95, 20)$result))

# ---- 9. Attributable deaths ---------------------------------------------------
# Two age groups with their own odds ratios, two municipalities.
models <- list(
  young = list(beta = c(e10 = log(1.10), e01 = log(1.02), e11 = log(1.25)),
               covariance = matrix(c(9, 2, 3, 2, 4, 2, 3, 2, 16), 3,
                                   dimnames = list(c("e10", "e01", "e11"),
                                                   c("e10", "e01", "e11"))) * 1e-4),
  old = list(beta = c(e10 = log(1.20), e01 = log(1.05), e11 = log(1.15)),
             covariance = matrix(c(16, 3, 4, 3, 6, 3, 4, 3, 25), 3,
                                 dimnames = list(c("e10", "e01", "e11"),
                                                 c("e10", "e01", "e11"))) * 1e-4)
)
cells <- CJ(com = 1:2, age_group = c("young", "old"), category = c("e10", "e01", "e11"))
cells[, expected := c(40, 300, 55, 90, 700, 130, 20, 150, 30, 60, 400, 80)]
cells[, observed := round(expected * 1.1)]
total <- attributable_deaths(cells, models, by = character(0), conf_level = 0.95)
by_com <- attributable_deaths(cells, models, by = "com", conf_level = 0.95)
by_age <- attributable_deaths(cells, models, by = "age_group", conf_level = 0.95)
or_of <- function(age, category) exp(models[[age]]$beta[[category]])
hand_excess <- cells[, sum(expected * (mapply(or_of, age_group, category) - 1))]
hand_attributable <- cells[, sum(observed * (1 - 1 / mapply(or_of, age_group, category)))]
check("attributable_deaths: excess = expected x (OR - 1), summed over cells",
      isTRUE(all.equal(total[category == "any", excess], hand_excess)))
check("attributable_deaths: attributable = observed x (OR - 1) / OR",
      isTRUE(all.equal(total[category == "any", attributable], hand_attributable)))
check("attributable_deaths: categories add up to 'any', groups add up to the total",
      isTRUE(all.equal(total[category != "any", sum(excess)], total[category == "any", excess])) &&
      isTRUE(all.equal(by_com[category == "any", sum(excess)], total[category == "any", excess])) &&
      isTRUE(all.equal(by_age[category == "any", sum(excess)], total[category == "any", excess])))
# Delta-method interval against simulation of the odds ratios
draws <- 200000
simulated <- Reduce(`+`, lapply(names(models), function(age) {
  beta <- mvtnorm::rmvnorm(draws, models[[age]]$beta, models[[age]]$covariance)
  expected <- cells[age_group == age, .(expected = sum(expected)), by = category][
    match(c("e10", "e01", "e11"), category), expected]
  drop((exp(beta) - 1) %*% expected)
}))
delta_se <- total[category == "any", (excess_high - excess_low) / (2 * qnorm(0.975))]
cat("     excess deaths:", round(hand_excess, 1), " delta-method SE:", round(delta_se, 2),
    " simulated SE:", round(sd(simulated), 2), "\n")
check("attributable_deaths: delta-method standard error within 2% of the simulated one",
      abs(delta_se / sd(simulated) - 1) < 0.02)
# The formula of the analysis plan gives the same number: the population cancels
population <- 250000
age_share <- 0.12
reference_days <- 900
reference_deaths <- 2700
exposure_days <- 140
baseline_rate <- reference_deaths / reference_days / (population * age_share)
plan <- population * age_share * baseline_rate * (1.25 - 1) * exposure_days
counts <- reference_deaths / reference_days * exposure_days * (1.25 - 1)
check("burden: Population x Age share x Baseline rate x (OR - 1) x Days does not depend on the population",
      isTRUE(all.equal(plan, counts)))

# ---- 10. Local percentiles and linear combinations ---------------------------
reference <- data.table(com = rep(1:2, each = 200), value = c(rnorm(200, 28, 3), rnorm(200, 18, 4)))
x <- c(27, 31, 15, 22)
com <- c(1L, 1L, 2L, 2L)
by_hand <- c(mean(reference[com == 1, value] <= 27), mean(reference[com == 1, value] <= 31),
             mean(reference[com == 2, value] <= 15), mean(reference[com == 2, value] <= 22)) * 100
check("local_percentile: share of the reference values of the same municipality at or below",
      isTRUE(all.equal(local_percentile(x, com, reference), by_hand)))
weights <- matrix(c(1, 1, 0, 0, 0, 1), 2, byrow = TRUE,
                  dimnames = list(NULL, c("e10", "e01", "e11")))
combined <- combine_coefficients(weighted, weights, conf_level = 0.95)
se_sum <- msm::deltamethod(~ x1 + x2, coef(weighted), vcov(weighted))
check("combine_coefficients: sum of two coefficients and its standard error",
      isTRUE(all.equal(combined$log_or[1], sum(coef(weighted)[c("e10", "e01")]))) &&
      isTRUE(all.equal(combined$se[1], se_sum)) &&
      isTRUE(all.equal(combined$or[2], unname(exp(coef(weighted)["e11"])))))
# The association of each exposure at each level of the other (Code/32)
strata <- combine_coefficients(weighted, matrix(c(0, -1, 1, -1, 0, 1), 2, byrow = TRUE,
                                                dimnames = list(NULL, c("e10", "e01", "e11"))),
                               conf_level = 0.95)
ratio <- compound_results(collapsed, conf_level = 0.95)$interaction[measure == "multiplicative ratio",
                                                                    estimate]
or_of_term <- function(term) unname(exp(coef(weighted)[term]))
check("combine_coefficients: heatwave at high ozone is OR11 / OR01, ozone in a heatwave is OR11 / OR10",
      isTRUE(all.equal(strata$or[1], or_of_term("e11") / or_of_term("e01"))) &&
      isTRUE(all.equal(strata$or[2], or_of_term("e11") / or_of_term("e10"))))
check("each of the two, over the odds ratio at the other level, is the multiplicative ratio",
      isTRUE(all.equal(strata$or[1] / or_of_term("e10"), ratio)) &&
      isTRUE(all.equal(strata$or[2] / or_of_term("e01"), ratio)))

# ---- 11. Distributed lags: effects at lags 0 and 1 only ----------------------
# A persistent exposure (as a heatwave) with true odds ratios 1.15 at lag 0 and
# 1.08 at lag 1, none at lags 2 and 3. Single-lag models attribute part of it
# to the later lags; the model with all the lags does not.
grid2 <- CJ(com = 1:30, date = seq(as.Date("2012-11-01"), as.Date("2015-03-31"), by = "day"))
grid2[, x := as.integer(stats::filter(rnorm(.N), rep(1, 3), sides = 1) > 1.2), by = com]
grid2[is.na(x), x := 0L]
for (k in 0:3) grid2[, (paste0("x_lag", k)) := shift(x, k, fill = 0L), by = com]
grid2 <- grid2[month(date) %in% c(11, 12, 1, 2, 3)]
true_lag <- c(log(1.15), log(1.08), 0, 0)
grid2[, n := rpois(.N, 8 * exp(true_lag[1] * x_lag0 + true_lag[2] * x_lag1))]
deaths2 <- grid2[rep(seq_len(.N), n), .(com, date)]
deaths2[, id := .I]
cc2 <- collapse_case_crossover(build_case_crossover(deaths2))
cc2 <- merge(cc2, grid2[, c("com", "date", paste0("x_lag", 0:3)), with = FALSE],
             by = c("com", "date"))
together <- fit_conditional_logit(cc2, paste0("x_lag", 0:3))
single_lag2 <- fit_conditional_logit(cc2, "x_lag2")
z_together <- (coef(together) - true_lag) / sqrt(diag(vcov(together)))
cat("     all lags together:", paste(sprintf("%.3f", exp(coef(together))), collapse = ", "),
    " truth: 1.150, 1.080, 1.000, 1.000;  lag 2 alone:",
    sprintf("%.3f", exp(coef(single_lag2))), "\n")
check("distributed lags: the model with all the lags recovers the true lag structure",
      all(abs(z_together) < 3))
check("distributed lags: the single-lag model at lag 2 picks up the earlier lags",
      coef(single_lag2) / sqrt(vcov(single_lag2)[1, 1]) > 2)
cumulative <- combine_coefficients(together, matrix(1, 1, 4, dimnames = list(NULL, paste0("x_lag", 0:3))),
                                   conf_level = 0.95)
check("distributed lags: the cumulative interval covers the true cumulative odds ratio",
      cumulative$or_low <= 1.15 * 1.08 && 1.15 * 1.08 <= cumulative$or_high)

# ---- 12. Cross-basis of dlnm against a spline built by hand -------------------
# Temperature percentile with a non-linear effect at lags 0 and 1. The model
# fitted on the cross-basis of dlnm and the model fitted on one spline basis
# per lag span the same space: their cumulative odds ratios coincide.
suppressPackageStartupMessages(library(dlnm))
grid3 <- CJ(com = 1:25, date = seq(as.Date("2012-11-01"), as.Date("2015-03-31"), by = "day"))
grid3[, p := 100 * pnorm(as.numeric(arima.sim(list(ar = 0.6), .N)) * sqrt(1 - 0.36)), by = com]
for (k in 0:3) grid3[, (paste0("p_lag", k)) := shift(p, k), by = com]
grid3 <- grid3[month(date) %in% c(11, 12, 1, 2, 3) & !is.na(p_lag3)]
effect <- function(p) 0.004 * pmax(p - 50, 0)
grid3[, n := rpois(.N, 6 * exp(effect(p_lag0) + 0.5 * effect(p_lag1)))]
deaths3 <- grid3[rep(seq_len(.N), n), .(com, date)]
deaths3[, id := .I]
cc3 <- collapse_case_crossover(build_case_crossover(deaths3))
cc3 <- merge(cc3, grid3[, c("com", "date", paste0("p_lag", 0:3)), with = FALSE],
             by = c("com", "date"))
knots <- c(50, 90)
boundary <- c(0, 100)
history <- as.matrix(cc3[, paste0("p_lag", 0:3), with = FALSE])
cross_basis <- crossbasis(history, lag = c(0, 3),
                          argvar = list(fun = "ns", knots = knots, Boundary.knots = boundary),
                          arglag = list(fun = "integer"))
dlnm_terms <- paste0("cb", seq_len(ncol(cross_basis)))
cc3[, (dlnm_terms) := as.data.table(unclass(cross_basis)[, seq_len(ncol(cross_basis))])]
fit_dlnm <- fit_conditional_logit(cc3, dlnm_terms)
predicted <- crosspred(cross_basis, coef = coef(fit_dlnm), vcov = vcov(fit_dlnm),
                       model.link = "logit", at = c(90, 99), cen = 50)
hand_terms <- character(0)
for (k in 0:3) {
  basis <- spline_basis(cc3[[paste0("p_lag", k)]], knots, boundary, paste0("s", k, "_"))
  cc3[, (colnames(basis)) := as.data.table(basis)]
  hand_terms <- c(hand_terms, colnames(basis))
}
fit_hand <- fit_conditional_logit(cc3, hand_terms)
contrast <- sweep(spline_basis(c(90, 99), knots, boundary, "s"), 2,
                  spline_basis(50, knots, boundary, "s")[1, ])
hand_weights <- do.call(cbind, lapply(0:3, function(k) contrast))
colnames(hand_weights) <- hand_terms
hand <- combine_coefficients(fit_hand, hand_weights, conf_level = 0.95)
cat("     cumulative odds ratio at P90 and P99 against P50: dlnm",
    paste(sprintf("%.4f", predicted$allRRfit), collapse = ", "), " by hand",
    paste(sprintf("%.4f", hand$or), collapse = ", "),
    " truth", paste(sprintf("%.4f", exp(1.5 * effect(c(90, 99)))), collapse = ", "), "\n")
check("dlnm cross-basis and the hand-built spline give the same cumulative odds ratios",
      isTRUE(all.equal(unname(predicted$allRRfit), hand$or, tolerance = 1e-6)) &&
      isTRUE(all.equal(unname(predicted$allRRlow), hand$or_low, tolerance = 1e-6)))
check("the cumulative interval at P90 covers the true value",
      hand$or_low[1] <= exp(1.5 * effect(90)) && exp(1.5 * effect(90)) <= hand$or_high[1])

# ---- 13. Parallel runs: same results, and a failed job stops the run --------
square <- function(i) i^2
check("run_parallel returns the results of lapply, in the same order",
      identical(run_parallel(1:9, square, "Squares"), lapply(1:9, square)))
check("run_parallel keeps a job that returns NULL",
      identical(run_parallel(1:3, function(i) NULL, "Nothing"), list(NULL, NULL, NULL)))
message_failed <- tryCatch(
  run_parallel(as.list(as.Date("2020-01-01") + 0:5),
               function(day) if (day == as.Date("2020-01-04")) stop("no variogram") else day,
               "Interpolation"),
  error = function(e) conditionMessage(e)
)
check("run_parallel stops and names the job that failed",
      identical(message_failed, "Interpolation failed on job 4 of 6 (2020-01-04): no variogram"))
if (n_workers() > 1) {
  # A worker killed from outside, as the system does when memory runs out.
  # The job kills its process only inside a worker, not when it is run again.
  main_process <- Sys.getpid()
  survived <- suppressMessages(run_parallel(1:6, function(i) {
    if (i == 2 && Sys.getpid() != main_process) tools::pskill(Sys.getpid(), tools::SIGKILL)
    i^2
  }, "Models"))
  check("run_parallel runs again the jobs of a worker process that died, and loses none",
        identical(survived, lapply(1:6, square)))
} else {
  cat("     one worker process: the check of a dying worker does not apply\n")
}

# ---- 14. Inputs are checked against the manifest ----------------------------
input_folder <- tempfile("inputs_")
dir.create(file.path(input_folder, "months"), recursive = TRUE)
writeLines(c("a;b", "1;2"), file.path(input_folder, "single.csv"))
writeLines("first month", file.path(input_folder, "months", "m1.txt"))
writeLines("second month", file.path(input_folder, "months", "m2.txt"))
describe <- function(input, file, path) {
  data.table(input = input, file = file, bytes = file.size(path), md5 = unname(tools::md5sum(path)))
}
test_manifest <- rbind(
  describe("single", "single.csv", file.path(input_folder, "single.csv")),
  describe("months", c("m1.txt", "m2.txt"), file.path(input_folder, "months", c("m1.txt", "m2.txt")))
)
check("verify_input accepts a file and a folder that match the manifest",
      isTRUE(verify_input("single", file.path(input_folder, "single.csv"), test_manifest)) &&
      isTRUE(verify_input("months", file.path(input_folder, "months"), test_manifest)))
stopped <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
writeLines(c("a;b", "1;3"), file.path(input_folder, "single.csv"))       # same size, other content
check("verify_input stops when a file has the same size and other content",
      stopped(verify_input("single", file.path(input_folder, "single.csv"), test_manifest)))
writeLines("second month, edited", file.path(input_folder, "months", "m2.txt"))
check("verify_input stops when one file of a folder changed",
      stopped(verify_input("months", file.path(input_folder, "months"), test_manifest)))
stopifnot(file.rename(file.path(input_folder, "months", "m1.txt"),
                      file.path(input_folder, "months", "m0.txt")))
check("verify_input stops when a file of a folder is missing",
      stopped(verify_input("months", file.path(input_folder, "months"), test_manifest)))
check("verify_input stops for an input that the manifest does not list",
      stopped(verify_input("other", file.path(input_folder, "single.csv"), test_manifest)))
manifest <- read_input_manifest()
check("the manifest lists every input the analysis needs and nothing else",
      all(manifest$input %in% names(get_param("inputs"))) &&
      all(setdiff(names(get_param("inputs")), unlist(get_param("optional_inputs"))) %in% manifest$input))
check("the manifest lists, for the folder inputs, the files the scripts read",
      setequal(manifest[input == "sinca_hourly_dir", file], sinca_hourly_files()) &&
      setequal(manifest[input == "cams_eac4_dir", file], cams_month_files()))

# ---- 15. Reanalysis months cover every local day of the study ---------------
months <- cams_month_files()
offset <- get_param("reanalysis", "utc_offset_hours")
local_days <- study_dates()
# UTC time of the first and of the last 3-hourly record of the local days
first_record <- as.POSIXct(format(min(local_days)), tz = "UTC") - offset * 3600
last_record <- as.POSIXct(format(max(local_days)), tz = "UTC") + 21 * 3600 - offset * 3600
month_of <- function(time) sprintf(get_param("reanalysis", "file_pattern"), format(time, "%Y%m", tz = "UTC"))
cat("     reanalysis files:", length(months), "from", months[1], "to", months[length(months)], "\n")
check("the months read hold the first and the last record of the local study days",
      month_of(first_record) == months[1] && month_of(last_record) == months[length(months)] &&
      !anyDuplicated(months))

# ---- 16. Sorting of text does not depend on the language of the computer ----
check("accented names sort after the others on every machine (C collation)",
      identical(sort(c("Ñuñoa", "Macul", "Zapallar")), c("Macul", "Zapallar", "Ñuñoa")) &&
      identical(Sys.getlocale("LC_COLLATE"), "C"))

# ---- 17. Comparison of tables between two runs ------------------------------
reference_dir <- tempfile("reference_")
new_dir <- tempfile("new_")
dir.create(reference_dir)
dir.create(new_dir)
base_table <- data.table(term = c("e10", "e01", "e11"), or = c(1.067, 1.032, 1.095),
                         deaths = c(1802L, 27597L, 7344L), note = c("a", NA, "c"))
write_pair <- function(file, new_table) {
  fwrite(base_table, file.path(reference_dir, file))
  fwrite(new_table, file.path(new_dir, file))
}
write_pair("same.csv", base_table)
write_pair("last_digits.csv", copy(base_table)[, or := or * (1 + 1e-12)])
write_pair("changed_number.csv", copy(base_table)[2, or := 1.033])
write_pair("changed_text.csv", copy(base_table)[1, term := "e00"])
write_pair("changed_missing.csv", copy(base_table)[3, or := NA])
write_pair("fewer_rows.csv", base_table[1:2])
fwrite(base_table, file.path(reference_dir, "windows_line_ends.csv"))
fwrite(base_table, file.path(new_dir, "windows_line_ends.csv"), eol = "\r\n")
fwrite(base_table, file.path(reference_dir, "gone.csv"))
fwrite(base_table, file.path(new_dir, "added.csv"))
# A column of numbers that comes back as text: decimals next to a whole number
# too large for an integer (the upper limit of a synergy index can be that
# large). An identifier made of whole numbers only has to match exactly.
large <- data.table(term = c("a", "b", "c"),
                    high = c(0.00923273775541214, 6129602301290210000, 2.57561610785827e+88),
                    id = c("6129602301290210001", "6129602301290210002", "6129602301290210003"))
fwrite(large, file.path(reference_dir, "large_numbers.csv"))
fwrite(copy(large)[, high := high * (1 + 1e-13)], file.path(new_dir, "large_numbers.csv"))
fwrite(large, file.path(reference_dir, "changed_identifier.csv"))
fwrite(copy(large)[3, id := "6129602301290210004"], file.path(new_dir, "changed_identifier.csv"))
compared <- compare_tables(reference_dir, new_dir, tolerance = 1e-8)
status_of <- function(name) compared$status[compared$file == paste0(name, ".csv")]
print(compared)
check("compare_tables tells identical tables, last-digit noise and real differences apart",
      status_of("same") == "identical" && status_of("windows_line_ends") == "identical" &&
      status_of("last_digits") == "within tolerance" &&
      all(vapply(c("changed_number", "changed_text", "changed_missing", "fewer_rows"),
                 status_of, character(1)) == "different") &&
      status_of("gone") == "only in reference" && status_of("added") == "only in new")
check("compare_tables reports the size of the largest difference",
      abs(compared[file == "changed_number.csv", max_difference] - 0.001 / 1.033) < 1e-9)
check("compare_tables compares as numbers a column of numbers that was read as text",
      status_of("large_numbers") == "within tolerance" &&
      abs(compared[file == "large_numbers.csv", max_difference] - 1e-13) < 1e-14)
check("compare_tables wants an identifier of whole numbers to match exactly",
      status_of("changed_identifier") == "different")

# ---- 18. Software: packages and Quarto --------------------------------------
source(here::here("Code", "00_packages.R"))
check("every package of the project is installed, and none is installed again",
      identical(install_missing_packages(project_packages, allow = FALSE), character(0)))
message_missing <- tryCatch(
  install_missing_packages(c("data.table", "a.package.that.does.not.exist"), allow = FALSE),
  error = function(e) conditionMessage(e)
)
check("a missing package stops with the command that installs it, when installing is not allowed",
      grepl("a.package.that.does.not.exist", message_missing, fixed = TRUE) &&
      grepl("install.packages(c(\"a.package.that.does.not.exist\"))", message_missing, fixed = TRUE))
used <- unique(unlist(lapply(
  c(list.files(here::here("Code"), pattern = "\\.R$", full.names = TRUE),
    list.files(here::here("docs"), pattern = "^[^p].*\\.qmd$", full.names = TRUE),
    here::here("tests", "test_methods.R")),
  function(file) {
    lines <- readLines(file, warn = FALSE)
    lines <- sub("#.*$", "", lines)
    c(unlist(regmatches(lines, gregexpr("(?<=library\\()[A-Za-z0-9.]+(?=\\))", lines, perl = TRUE))),
      unlist(regmatches(lines, gregexpr("[A-Za-z][A-Za-z0-9.]*(?=::)", lines, perl = TRUE))))
  }
)))
base_packages <- rownames(installed.packages(priority = "base"))
check("the list of packages names every package the code loads",
      all(setdiff(used, base_packages) %in% project_packages))
check("Quarto is found on this machine", file.exists(quarto_command()))

# ---- 19. Linear algebra threads, graphics devices, figure files, kriging variance
check("one thread is asked of the linear algebra library before the worker processes start",
      all(Sys.getenv(c("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")) == "1"))
# A device that cannot load its library only warns and opens nothing, as
# cairo_pdf() does on a Mac without XQuartz
device_that_fails <- function(file) warning("failed to load cairo DLL")
devices_before <- grDevices::dev.list()
check("device_opens: the standard pdf device opens, a device that only warns does not",
      device_opens(grDevices::pdf) && !device_opens(device_that_fails) &&
      identical(grDevices::dev.list(), devices_before))
check("pdf_figure_device names a device that opens on this machine",
      pdf_figure_device()$name %in% c("cairo_pdf", "pdf") &&
      (pdf_figure_device()$name == "cairo_pdf") == device_opens(grDevices::cairo_pdf))
# write_figure() of Code/02_plot_style.R: 2 by 1 inches at 300 dpi are 600 by 300 pixels
# (width and height are the fifth and sixth four-byte numbers of a PNG file)
source(here::here("Code", "02_plot_style.R"))
figure_folder <- file.path(tempdir(), "write_figure_check")
dir.create(figure_folder, showWarnings = FALSE)
toy_plot <- ggplot(data.frame(x = 1:3, y = c(2, 1, 3)), aes(x, y)) + geom_line()
suppressMessages(write_figure(toy_plot, "toy", width_mm = 50.8, height_mm = 25.4, png_dpi = 300,
                              pdf_device = pdf_figure_device(), folder = figure_folder))
png_size <- readBin(file.path(figure_folder, "toy.png"), "integer", n = 6, size = 4, endian = "big")[5:6]
check("write_figure: a PDF and a PNG with the size and the resolution asked",
      file.size(file.path(figure_folder, "toy.pdf")) > 0 && identical(png_size, c(600L, 300L)) &&
      identical(grDevices::dev.list(), devices_before))
check("kriging_sd: a variance below zero within rounding counts as zero, missing stays missing",
      identical(kriging_sd(c(4, 0, -3.7e-08, NA), rounding = 1e-6), c(2, 0, 0, NA)))
message_variance <- tryCatch(kriging_sd(c(4, -0.5), rounding = 1e-6), error = function(e) conditionMessage(e))
check("kriging_sd stops when a variance is below zero by more than the rounding",
      grepl("below zero by more than the rounding", message_variance, fixed = TRUE))

# ---- 20. Scripts of the pipeline: the list and the rule of the reports -------
pipeline <- read_pipeline()
registered <- unlist(lapply(pipeline, `[[`, "writes"), use.names = FALSE)
script_of <- setNames(rep(names(pipeline), lengths(lapply(pipeline, `[[`, "writes"))), basename(registered))
check("config/pipeline.yml lists the scripts of Code/ from 10 on, in their order",
      identical(names(pipeline), sort(list.files(here::here("Code"), pattern = "^[1-9][0-9]_.*\\.R$"))))
check("config/pipeline.yml: every file is in the tables, the figures or the derived data, under one name",
      all(grepl("^(Output/(Tables|Figures)|Data/Derived)/[^/]+$", registered)) &&
      !anyDuplicated(basename(registered)))
# A file is named in a script by its name, or without the extension when it is a figure
names_file <- function(text, file) {
  grepl(file, text, fixed = TRUE) ||
    (grepl("\\.(png|pdf)$", file) && grepl(sub("\\.(png|pdf)$", "", file), text, fixed = TRUE))
}
script_text <- lapply(setNames(nm = names(pipeline)), function(script) {
  paste(readLines(here::here("Code", script), warn = FALSE), collapse = "\n")
})
check("config/pipeline.yml: every script names the files it is said to write",
      all(vapply(names(pipeline), function(script) {
        all(vapply(basename(unlist(pipeline[[script]]$writes)), names_file, logical(1),
                   text = script_text[[script]]))
      }, logical(1))))
check("config/pipeline.yml: the scripts a script needs are those whose files it names",
      all(vapply(names(pipeline), function(script) {
        others <- script_of[script_of != script]
        named <- unique(others[vapply(names(others), function(file) {
          grepl(file, script_text[[script]], fixed = TRUE)
        }, logical(1))])
        setequal(named, unlist(pipeline[[script]]$needs))
      }, logical(1))))

# The rule, on four scripts that only write their files: b needs a, c needs b
toy_root <- file.path(tempdir(), "pipeline_check")
unlink(toy_root, recursive = TRUE)
dir.create(toy_root)
toy <- list(a.R = list(needs = list(), writes = list("a.txt")),
            b.R = list(needs = list("a.R"), writes = list("b1.txt", "b2.txt")),
            c.R = list(needs = list("b.R"), writes = list("c.txt")),
            d.R = list(needs = list(), writes = list("d.txt")))
ran <- character(0)
toy_run <- function(script) {
  ran <<- c(ran, script)
  for (file in unlist(toy[[script]]$writes)) writeLines(script, file.path(toy_root, file))
}
toy_ask <- function(scripts, run = toy_run) {
  ran <<- character(0)
  run_missing_scripts(scripts, pipeline = toy, run = run, root = toy_root)
  ran
}
check("run_missing_scripts: a script that has not been run is run after the scripts it needs",
      identical(toy_ask(c("d.R", "c.R")), c("a.R", "b.R", "c.R", "d.R")))
check("run_missing_scripts: nothing is run when every file exists",
      identical(toy_ask(c("c.R", "d.R")), character(0)))
unlink(file.path(toy_root, "b2.txt"))
check("run_missing_scripts: a script whose files exist is not run again",
      identical(toy_ask("c.R"), character(0)))
unlink(file.path(toy_root, "c.txt"))
check("run_missing_scripts: of the scripts it needs, only those with a missing file are run",
      identical(toy_ask("c.R"), c("b.R", "c.R")))
unlink(file.path(toy_root, "d.txt"))
message_not_written <- tryCatch(toy_ask("d.R", run = function(script) NULL),
                                error = function(e) conditionMessage(e))
check("run_missing_scripts stops when a script ran and one of its files is still missing",
      grepl("d.R ran but did not write", message_not_written, fixed = TRUE) &&
      grepl("d.txt", message_not_written, fixed = TRUE))
message_unknown <- tryCatch(toy_ask("z.R"), error = function(e) conditionMessage(e))
check("run_missing_scripts stops for a script that the list does not have",
      grepl("Not in config/pipeline.yml: z.R", message_unknown, fixed = TRUE))

# The R reports: every file of the list that a report names in its code
# belongs to a script that the report asks for
for (report in list.files(here::here("docs"), pattern = "^[^p_].*\\.qmd$")) {
  lines <- readLines(here::here("docs", report), warn = FALSE)
  fence <- grep("^```", lines)
  stopifnot(length(fence) %% 2 == 0)
  chunks <- Map(function(from, to) lines[from:to], fence[c(TRUE, FALSE)], fence[c(FALSE, TRUE)])
  runs <- vapply(chunks, function(chunk) {
    grepl("^```\\{r", chunk[1]) && !any(grepl("^#\\| eval: false", chunk))
  }, logical(1))
  code <- paste(c(unlist(chunks[runs]),
                  unlist(regmatches(lines, gregexpr("`r [^`]+`", lines)))), collapse = "\n")
  call <- regmatches(code, regexpr("run_missing_scripts\\(c\\([^)]*\\)\\)", code))
  asked <- if (length(call) == 1) unlist(regmatches(call, gregexpr("[0-9]{2}_[a-z_0-9]+\\.R", call))) else character(0)
  quoted <- function(name) grepl(paste0("\"", name, "\""), code, fixed = TRUE)
  named <- unique(script_of[vapply(names(script_of), function(file) {
    quoted(file) || (grepl("\\.(png|pdf)$", file) && quoted(sub("\\.(png|pdf)$", "", file)))
  }, logical(1))])
  check(sprintf("%s asks for the scripts whose files it reads", report),
        length(asked) > 0 && all(asked %in% names(pipeline)) && all(named %in% asked))
}

# ---- 21. Maps: polygons of the region, urban sectors, abbreviations, reference thresholds ----
map_rules <- get_param("maps")
study_codes <- sort(study_municipalities()$code)
shapes <- read_map_shapes(here::here(map_rules$region_polygons_file), map_rules$region_municipalities,
                          study_codes, map_rules$margin_km, get_param("interpolation", "crs_epsg"))
study_box <- sf::st_bbox(shapes$study)
check("the polygons of the region hold the study municipalities and the other municipalities",
      identical(shapes$study$com, study_codes) &&
      nrow(shapes$study) + nrow(shapes$others) == map_rules$region_municipalities &&
      !any(shapes$others$com %in% study_codes))
check("the frame of the maps is the study municipalities and the margin",
      isTRUE(all.equal(unname(shapes$frame[c("xmax", "ymax")] - study_box[c("xmax", "ymax")]),
                       rep(map_rules$margin_km * 1000, 2))) &&
      isTRUE(all.equal(unname(study_box[c("xmin", "ymin")] - shapes$frame[c("xmin", "ymin")]),
                       rep(map_rules$margin_km * 1000, 2))))
# The urban sectors, the area a map can be limited to
mapped <- read_map_municipalities(map_rules, get_param("interpolation", "crs_epsg"))
urban <- mapped$shapes$urban
urban_km2 <- as.numeric(sf::st_area(urban)) / 1e6
study_km2 <- as.numeric(sf::st_area(mapped$shapes$study)) / 1e6
check("the urban sectors: one valid polygon per study municipality, a part of it in some and the whole of it in others",
      identical(urban$com, study_codes) && all(sf::st_is_valid(urban)) && all(urban_km2 > 0) &&
      all(urban_km2 <= study_km2 * (1 + 1e-9)) && any(urban_km2 < 0.5 * study_km2) &&
      any(urban_km2 > study_km2 * (1 - 1e-9)))
frame_ratio <- function(frame) unname((frame[["xmax"]] - frame[["xmin"]]) / (frame[["ymax"]] - frame[["ymin"]]))
urban_box <- sf::st_bbox(urban)
urban_frame <- mapped$shapes$urban_frame
check("the frame of the urban sectors holds them with the margin and has the proportions of the other frame",
      isTRUE(all.equal(frame_ratio(urban_frame), frame_ratio(mapped$shapes$frame))) &&
      all(urban_frame[c("xmin", "ymin")] <= urban_box[c("xmin", "ymin")] - map_rules$margin_km * 1000 + 1e-6) &&
      all(urban_frame[c("xmax", "ymax")] >= urban_box[c("xmax", "ymax")] + map_rules$margin_km * 1000 - 1e-6) &&
      identical(mapped$shapes$frame, shapes$frame))
whole_area <- map_area(mapped$shapes, "whole")
urban_area <- map_area(mapped$shapes, "urban")
check("map_area: the whole municipalities, or the urban sectors over the whole municipalities",
      identical(whole_area$painted$com, study_codes) && is.null(whole_area$context) &&
      identical(whole_area$frame, mapped$shapes$frame) &&
      identical(urban_area$painted$com, study_codes) && identical(urban_area$context$com, study_codes) &&
      identical(urban_area$frame, urban_frame) &&
      !identical(whole_area$label_columns, urban_area$label_columns) &&
      all(c(whole_area$label_columns, urban_area$label_columns) %in% names(mapped$municipalities)) &&
      stopped(map_area(mapped$shapes, "rural")) && stopped(map_area(shapes, "urban")))
check("config: the areas of the maps are known, and the maps open with one of them",
      length(map_rules$areas) >= 1 && all(names(map_rules$areas) %in% c("whole", "urban")) &&
      !anyDuplicated(names(map_rules$areas)) && map_rules$default_area %in% names(map_rules$areas))
label_inside <- function(polygons, x, y) {
  vapply(seq_along(x), function(i) {
    point <- sf::st_sfc(sf::st_point(c(x[i], y[i])), crs = sf::st_crs(polygons))
    lengths(sf::st_within(point, polygons[i])) > 0
  }, logical(1))
}
unshifted <- mapped$municipalities[, label_east_km == 0 & label_north_km == 0]
check("the label of a municipality lies inside its polygon and inside its urban sector, unless the file shifts it",
      all(label_inside(sf::st_geometry(mapped$shapes$study), mapped$municipalities$label_x,
                       mapped$municipalities$label_y)[unshifted]) &&
      all(label_inside(sf::st_geometry(urban), mapped$municipalities$urban_label_x,
                       mapped$municipalities$urban_label_y)[unshifted]))
check("map_area_note: nothing for the whole municipalities, two lines for the urban sectors, one piece in a caption",
      length(map_area_note("whole")) == 0 && length(map_area_note("urban")) == 2 &&
      map_area_caption("whole") == "" &&
      identical(map_area_caption("urban"), paste0(" ", paste(map_area_note("urban"), collapse = " "))) &&
      stopped(map_area_note("rural")))
count_in <- function(lines, text) sum(lengths(regmatches(lines, gregexpr(text, lines, fixed = TRUE))))
picture_whole <- map_canvas(mapped$shapes, mapped$municipalities, 180, map_rules$label_size_pt, "whole")("toy")
picture_urban <- map_canvas(mapped$shapes, mapped$municipalities, 180, map_rules$label_size_pt, "urban")("toy")
n_study <- length(study_codes)
check("map_canvas: one shape and one label per municipality on each area, in pictures of the same size",
      count_in(picture_whole, 'class="mx-mun"') == n_study && count_in(picture_urban, 'class="mx-mun"') == n_study &&
      count_in(picture_whole, 'class="mx-label"') == n_study && count_in(picture_urban, 'class="mx-label"') == n_study &&
      identical(sub('.*viewBox="([^"]+)".*', "\\1", picture_whole[1]), sub('.*viewBox="([^"]+)".*', "\\1", picture_urban[1])) &&
      count_in(picture_whole, 'id="mx-clip-toy-whole"') == 1 && count_in(picture_urban, 'id="mx-clip-toy-urban"') == 1)
check("map_canvas: the urban sectors are drawn over the whole municipalities, with the note of the area",
      count_in(picture_whole, 'class="mx-context"') == 0 && count_in(picture_urban, 'class="mx-context"') == n_study &&
      count_in(picture_whole, 'class="mx-note"') == 0 &&
      count_in(picture_urban, 'class="mx-note"') == length(map_area_note("urban")) &&
      count_in(picture_whole, 'data-area="whole"') == 1 && count_in(picture_urban, 'data-area="urban"') == 1)
toy_map_values <- data.table(com = study_codes, value = as.numeric(seq_along(study_codes)))
check("map_of_values draws on either area and refuses values that lack a municipality",
      inherits(map_of_values(mapped$shapes, "whole", toy_map_values, "value", "Title", "Unit"), "ggplot") &&
      inherits(map_of_values(mapped$shapes, "urban", toy_map_values, "value", "Title", "Unit"), "ggplot") &&
      stopped(map_of_values(mapped$shapes, "urban", toy_map_values[-1], "value", "Title", "Unit")))

# The cut of an urban sector, on squares: a municipality of 10 km by 10 km whose
# western half is urban. The source draws its border 100 m to the west, and
# the urban polygon of a neighbour spills 150 m over its eastern border.
square <- function(x0, y0, x1, y1) {
  sf::st_sfc(sf::st_polygon(list(rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0)))), crs = 32719)
}
km2_of <- function(geometry) sum(as.numeric(sf::st_area(geometry))) / 1e6
toy_polygon <- square(0, 0, 10000, 10000)
toy_own <- square(-100, 0, 5000, 10000)
toy_limit <- sf::st_union(c(toy_own, square(9850, 0, 15000, 10000)))
west_half <- square(0, 0, 5000, 10000)
toy_sector <- cut_urban_sector(toy_polygon, toy_own, toy_limit, own_distance_m = 250, min_piece_km2 = 0.05,
                               whole_share = 0.95)
check("cut_urban_sector: the urban area of the municipality itself, without what a neighbour spills over the border",
      isTRUE(all.equal(km2_of(toy_sector), 50)) && km2_of(sf::st_sym_difference(toy_sector, west_half)) < 1e-9)
# A hole of one hectare in the urban area and one urban hectare outside it are slivers
toy_hole <- square(2000, 2000, 2100, 2100)
toy_speck <- square(5100, 100, 5200, 200)
toy_ragged <- sf::st_union(c(sf::st_difference(toy_own, toy_hole), toy_speck))
toy_sector_ragged <- cut_urban_sector(toy_polygon, toy_own, toy_ragged, own_distance_m = 250,
                                      min_piece_km2 = 0.05, whole_share = 0.95)
check("cut_urban_sector: a small urban piece is dropped and a small piece that is not urban is filled",
      km2_of(sf::st_sym_difference(toy_sector_ragged, west_half)) < 1e-9 &&
      isTRUE(all.equal(km2_of(cut_urban_sector(toy_polygon, toy_own, toy_ragged, 250, 0.005, 0.95)), 50)))
toy_almost <- square(-100, 0, 9600, 10000)
check("cut_urban_sector: a municipality almost all inside the limit is urban in whole; one outside it stops",
      identical(cut_urban_sector(toy_polygon, toy_almost, toy_almost, 250, 0.05, 0.95), toy_polygon) &&
      isTRUE(all.equal(km2_of(cut_urban_sector(toy_polygon, toy_almost, toy_almost, 250, 0.05, 0.97)), 96)) &&
      stopped(cut_urban_sector(toy_polygon, square(20000, 0, 30000, 10000), square(20000, 0, 30000, 10000),
                               250, 0.05, 0.95)))

# Rounded coordinates: a vertex left on top of the one before it is dropped, and
# so is a hole that the rounding closes
ring <- rbind(c(0, 0), c(1.004, 0), c(1.0041, 0.0003), c(1, 1), c(0, 1), c(0, 0))
hole <- rbind(c(0.5, 0.5), c(0.501, 0.5), c(0.501, 0.501), c(0.5, 0.5))
rounded <- round_polygon_coordinates(sf::st_sfc(sf::st_polygon(list(ring, hole)), crs = 4326), 2)
check("round_polygon_coordinates: repeated vertices and closed holes are dropped; a polygon that vanishes stops",
      identical(unname(sf::st_coordinates(rounded)[, c("X", "Y")]),
                rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0))) &&
      stopped(round_polygon_coordinates(sf::st_sfc(sf::st_polygon(list(hole)), crs = 4326), 2)))
# Two squares joined by a neck narrower than the last decimal: the rounding
# closes the neck, which leaves a polygon that folds over itself
neck <- sweep(rbind(c(0, 0), c(0.01, 0), c(0.01, 0.0046), c(0.02, 0.0047), c(0.02, 0), c(0.03, 0),
                    c(0.03, 0.01), c(0.02, 0.01), c(0.02, 0.0053), c(0.01, 0.0054), c(0.01, 0.01),
                    c(0, 0.01), c(0, 0)), 2, c(-70.70, -33.50), "+")
necked <- sf::st_sfc(sf::st_polygon(list(neck)), crs = 4326)
repaired <- valid_rounded_polygons(necked, decimals = 3, speck_m2 = 100, crs_m = 32719)
repaired_xy <- sf::st_coordinates(repaired)[, c("X", "Y")]
check("valid_rounded_polygons: a polygon that the rounding folds is repaired, with rounded coordinates",
      !isTRUE(sf::st_is_valid(sf::st_set_crs(round_polygon_coordinates(necked, 3), NA))) &&
      isTRUE(sf::st_is_valid(repaired)) && isTRUE(sf::st_is_valid(sf::st_set_crs(repaired, NA))) &&
      length(sf::st_cast(sf::st_cast(repaired, "MULTIPOLYGON"), "POLYGON")) == 2 &&
      isTRUE(all.equal(repaired_xy, round(repaired_xy, 3))) &&
      identical(valid_rounded_polygons(rounded, 2, 100, 32719), rounded))

abbreviations <- fread(here::here(map_rules$abbreviations_file), encoding = "UTF-8")
check("every study municipality, and no other, has an abbreviation of three capital letters of its own",
      setequal(abbreviations$code, study_codes) && !anyDuplicated(abbreviations$code) &&
      !anyDuplicated(abbreviations$abbreviation) && all(nchar(abbreviations$abbreviation) == 3) &&
      all(abbreviations$abbreviation == toupper(abbreviations$abbreviation)))
published <- fread(here::here(get_param("temperature", "reference_thresholds_file")))
check("the thresholds of the reference repository: one row per study municipality, in increasing order",
      setequal(published$com, study_codes) && !anyDuplicated(published$com) && !anyNA(published) &&
      identical(names(published), c("com", paste0("p", unlist(get_param("temperature", "percentile_thresholds"))))) &&
      all(published$p90 < published$p95 & published$p95 < published$p99))

# ---- 22. Deaths: days with too few records, rates, sets of referent days -----
counts <- rpois(400, 80)
counts_cut <- counts
counts_cut[c(150, 151)] <- round(0.3 * counts[c(150, 151)])
flagged <- flag_deficit_days(counts_cut, window = 29, level = 0.01)
check("flag_deficit_days flags the two days that lost most of their events, and no other day",
      identical(which(flagged$deficit), c(150L, 151L)) &&
      !any(flag_deficit_days(counts, window = 29, level = 0.01)$deficit))
check("flag_deficit_days: the count expected is the median of the other days of the window",
      flagged$expected[200] == median(counts_cut[c(186:199, 201:214)]) &&
      flagged$expected[1] == median(counts_cut[2:15]) &&
      flagged$expected[400] == median(counts_cut[386:399]) &&
      isTRUE(all.equal(flagged$p_low[200], ppois(counts_cut[200], flagged$expected[200]))) &&
      isTRUE(all.equal(flagged$ratio, counts_cut / flagged$expected)))

exact <- poisson.test(37, 52000, conf.level = 0.9)$conf.int
check("poisson_rate: the rate and the exact interval of poisson.test",
      isTRUE(all.equal(unname(poisson_rate(37, 52000, 0.9)), c(37 / 52000, exact[1], exact[2]))))
check("poisson_rate: with no deaths the rate and its lower limit are zero",
      identical(unname(poisson_rate(0, 1000, 0.95)[c("rate", "lower")]), c(0, 0)) &&
      isTRUE(all.equal(poisson_rate(0, 1000, 0.95)[["upper"]], -log(0.025) / 1000)))
band_deaths <- c(3, 10, 40)
band_population <- c(50000, 20000, 8000)
standard_population <- c(60, 30, 10)
by_hand <- sum(c(0.6, 0.3, 0.1) * band_deaths / band_population)
adjusted <- standardised_rate(band_deaths, band_population, standard_population, 0.95)
check("standardised_rate: the mean of the rates of the age bands, weighted by the standard population",
      isTRUE(all.equal(adjusted[["rate"]], by_hand)) && adjusted[["lower"]] < by_hand &&
      by_hand < adjusted[["upper"]] &&
      isTRUE(all.equal(adjusted, standardised_rate(band_deaths, band_population,
                                                   1000 * standard_population, 0.95))))
check("standardised_rate: with the population of the group as the standard, it is the crude rate",
      isTRUE(all.equal(standardised_rate(band_deaths, band_population, band_population, 0.95)[["rate"]],
                       sum(band_deaths) / sum(band_population))))
check("standardised_rate: with one age band, or equal bands, the interval is the exact Poisson interval",
      isTRUE(all.equal(standardised_rate(37, 52000, 1, 0.95), poisson_rate(37, 52000, 0.95))) &&
      isTRUE(all.equal(standardised_rate(c(5, 12, 20), rep(10000, 3), rep(1, 3), 0.95),
                       poisson_rate(37, 30000, 0.95))))
# The example of Fay and Feuer (1997), with the data of Fleiss (1981): cases of
# Down's syndrome and births by age of the mother (six groups), for children
# of birth order five or more; the standard is the births of every birth
# order. The rate and the interval are those that the gamma method of the R
# package dsrTest gives for the same data, per 100,000 births.
example_cases <- c(0, 8, 63, 112, 262, 295)
example_births <- c(327, 30666, 123419, 149919, 104088, 34392)
example_standard <- c(230061, 329449, 114920, 39487, 14208, 3052) +
  c(72202, 326701, 208667, 83228, 28466, 5375) + c(15050, 175702, 207081, 117300, 45026, 8660) +
  c(2293, 68800, 132424, 98301, 46075, 9834) + example_births
check("standardised_rate: the published example of Fay and Feuer, 75.5 (67.7 to 188.3) per 100,000",
      isTRUE(all.equal(unname(1e5 * standardised_rate(example_cases, example_births, example_standard, 0.95)),
                       c(75.52901, 67.70212, 188.30017), tolerance = 1e-7)))
# Deaths drawn with known rates: the interval holds the true standardised rate
# at least as often as its level says (the interval of Fay and Feuer is cautious)
true_rates <- c(2e-4, 1e-3, 8e-3)
true_adjusted <- sum(c(0.6, 0.3, 0.1) * true_rates)
covered <- replicate(4000, {
  interval <- standardised_rate(rpois(3, true_rates * band_population), band_population,
                                standard_population, 0.95)
  interval[["lower"]] <= true_adjusted && true_adjusted <= interval[["upper"]]
})
check(sprintf("standardised_rate: the 95%% interval holds the true rate in %.1f%% of 4,000 simulated groups",
              100 * mean(covered)),
      mean(covered) >= 0.95 - 2 * sqrt(0.95 * 0.05 / 4000))
exact_binomial <- binom.test(37, 520, conf.level = 0.9)$conf.int
check("exact_share: the share and the exact interval of binom.test",
      isTRUE(all.equal(unname(exact_share(37, 520, 0.9)), c(37 / 520, exact_binomial[1], exact_binomial[2]))))
# With no event the upper limit p solves (1 - p)^n = alpha / 2, and with every
# event the lower limit solves p^n = alpha / 2
check("exact_share: with no event the lower limit is zero, and with every event the upper limit is one",
      identical(unname(exact_share(0, 50, 0.95)[c("share", "lower")]), c(0, 0)) &&
      isTRUE(all.equal(exact_share(0, 50, 0.95)[["upper"]], 1 - 0.025^(1 / 50))) &&
      identical(unname(exact_share(50, 50, 0.95)[c("share", "upper")]), c(1, 1)) &&
      isTRUE(all.equal(exact_share(50, 50, 0.95)[["lower"]], 0.025^(1 / 50))))

sets <- varies_within(value = c(0, 0, 0, 1, 0, 1, NA, 1, 1, 1),
                      set = c("a", "a", "a", "a", "b", "b", "c", "c", "d", "d"))
check("varies_within: a set varies when its days do not share one value; a missing day leaves it unknown",
      identical(sets$set, c("a", "b", "c", "d")) && identical(sets$days, c(4L, 2L, 2L, 2L)) &&
      identical(sets$varies, c(TRUE, TRUE, NA, FALSE)))
check("icd10_ranges_text writes a range of one category as the category",
      identical(icd10_ranges_text(list("I00-I99", "J00-J99")), "I00-I99, J00-J99") &&
      identical(icd10_ranges_text(list("I63-I63")), "I63"))
check("describe_values: the range of a number or a date, the rows that are TRUE, the values of a text",
      identical(describe_values(c(3, 1, NA, 20)), "1 to 20") &&
      identical(describe_values(as.Date(c("2010-02-01", "2009-12-31"))), "2009-12-31 to 2010-02-01") &&
      identical(describe_values(c(TRUE, FALSE, TRUE)), "TRUE in 2 rows") &&
      identical(describe_values(c("b", "a", NA, "b")), "a; b"))
chapters <- fread(here::here(get_param("mortality_description", "icd10_chapters_file")), encoding = "UTF-8")
chapter_from <- icd10_key(substr(chapters$codes, 1, 3))
chapter_to <- icd10_key(substr(chapters$codes, 5, 7))
check("the ICD-10 chapters: 22 ranges of codes that do not overlap",
      nrow(chapters) == 22 && !anyDuplicated(chapters$chapter) && all(chapter_from <= chapter_to) &&
      all(sort(chapter_from)[-1] > sort(chapter_to)[-22]))

# ---- 23. Maps that the reader chooses; configuration files -------------------
toy_codes <- 1:8
collection <- new_map_collection(toy_codes)
collection$add("few", "toy", "a", "Few values", "one line", "units", 0, "blue",
               data.table(com = toy_codes, value = c(1, 1, 2, 2, 3, 3, 3, NA)), missing_label = "No value")
collection$add("many", "toy", c("b", "c"), "Many values", c("first line", "second line"), "units", 1,
               "orange", data.table(com = rev(toy_codes), value = seq(7.46, 0.04, length.out = 8)))
toy_municipalities <- data.table(com = toy_codes, municipality = paste("Place", toy_codes),
                                 abbreviation = sprintf("P%02d", toy_codes))
toy_tables <- classify_maps(collection$collected(), toy_municipalities, max_values = 3,
                            classes_target = 4, family_order = "toy")
few <- toy_tables$values[map == "few"]
many <- toy_tables$values[map == "many"]
many_limits <- toy_tables$classes$many$limits
check("classify_maps: with few different values each value is a class; no value, no class",
      toy_tables$classes$few$kind == "values" && identical(few$com, toy_codes) &&
      identical(few$class, c(1L, 1L, 2L, 2L, 3L, 3L, 3L, NA)) &&
      few$colour[8] == toy_tables$missing_colour && uniqueN(few$colour[1:7]) == 3)
check("classify_maps: with many values, intervals closed on the left that hold every value as shown",
      toy_tables$classes$many$kind == "intervals" && identical(many$com, toy_codes) &&
      isTRUE(all.equal(many$shown, round(seq(0.04, 7.46, length.out = 8), 1))) &&
      !is.unsorted(many_limits, strictly = TRUE) && min(many$shown) >= many_limits[1] &&
      max(many$shown) <= many_limits[length(many_limits)] &&
      identical(many$class, findInterval(many$shown, many_limits, rightmost.closed = TRUE)) &&
      length(toy_tables$classes$many$colours) == length(many_limits) - 1)
check("classify_maps: the catalogue names the choices of the reader that show each map",
      identical(toy_tables$catalogue[map == "many", choices], "b;c") &&
      identical(toy_tables$catalogue[map == "few", choices], "a"))
# Maps whose values can be negative: orange above zero, blue below it
signed_collection <- new_map_collection(toy_codes)
signed_collection$add("two_sides", "toy", "a", "Two sides", "one line", "units", 1, "signed",
                      data.table(com = toy_codes, value = c(-7.2, -3.1, -0.4, 0.6, 1.9, 2.2, 4.8, 11.5)))
signed_collection$add("few_signed", "toy", "b", "Few values", "one line", "units", 0, "signed",
                      data.table(com = toy_codes, value = c(-2, -1, -1, 0, 0, 1, 1, 1)))
signed_collection$add("above", "toy", "c", "Above zero", "one line", "units", 1, "signed",
                      data.table(com = toy_codes, value = seq(0.04, 7.46, length.out = 8)))
signed_collection$add("above_orange", "toy", "d", "Above zero", "one line", "units", 1, "orange",
                      data.table(com = toy_codes, value = seq(0.04, 7.46, length.out = 8)))
signed_collection$add("below", "toy", "e", "Below zero", "one line", "units", 1, "signed",
                      data.table(com = toy_codes, value = -seq(0.04, 7.46, length.out = 8)))
signed_tables <- classify_maps(signed_collection$collected(), toy_municipalities, max_values = 4,
                               classes_target = 4, family_order = "toy")
two_sides <- signed_tables$classes$two_sides
two_below <- which(two_sides$limits[-1] <= 0)
two_above <- which(two_sides$limits[-length(two_sides$limits)] >= 0)
two_depth <- max(length(two_below), length(two_above))
shades_of <- function(ramp, n) tolower(if (n == 1) ramp[4] else grDevices::colorRampPalette(ramp)(n))
check("classify_maps, signed: zero is a limit, no class holds both signs, blue below and orange above",
      two_sides$kind == "intervals" && 0 %in% two_sides$limits &&
      length(two_below) + length(two_above) == length(two_sides$limits) - 1 &&
      identical(two_sides$colours[two_below],
                rev(shades_of(ramp_blue, two_depth)[seq_along(two_below)])) &&
      identical(two_sides$colours[two_above], shades_of(ramp_orange, two_depth)[seq_along(two_above)]))
few_signed <- signed_tables$classes$few_signed
check("classify_maps, signed: with few values, zero is grey and the colour deepens away from zero",
      few_signed$kind == "values" && identical(few_signed$limits, c(-2, -1, 0, 1)) &&
      identical(few_signed$colours, tolower(c(rev(shades_of(ramp_blue, 2)), map_zero_colour,
                                              shades_of(ramp_orange, 2)[1]))))
check("classify_maps, signed: values of one sign take the colours of that hue, the darkest furthest from zero",
      identical(signed_tables$classes$above$colours, signed_tables$classes$above_orange$colours) &&
      identical(signed_tables$classes$below$colours,
                rev(shades_of(ramp_blue, length(signed_tables$classes$below$colours)))) &&
      identical(signed_tables$classes$below$limits, -rev(signed_tables$classes$above$limits)))
signed_collection_zero <- new_map_collection(toy_codes)
signed_collection_zero$add("near_zero", "toy", "a", "Near zero", "one line", "units", 1, "signed",
                           data.table(com = toy_codes, value = c(-0.04, -0.03, -0.02, -0.01, -0.01, 0, 0.01, 0.02)))
near_zero <- classify_maps(signed_collection_zero$collected(), toy_municipalities, max_values = 4,
                           classes_target = 4, family_order = "toy")
check("classify_maps: numbers that round to zero are one class of zero, written without a sign",
      identical(near_zero$classes$near_zero$labels, "0.0") &&
      identical(near_zero$classes$near_zero$colours, tolower(map_zero_colour)) &&
      all(near_zero$values$class == 1L) && !any(grepl("-", format(near_zero$values$shown), fixed = TRUE)))
check("signed_class_colours refuses a class with values of both signs",
      stopped(signed_class_colours("intervals", c(-1, 1, 3))) &&
      !stopped(signed_class_colours("intervals", c(-1, 0, 3))))
# The file of a group of maps: one picture per area
toy_file <- file.path(tempdir(), "maps_toy.html")
toy_picture <- function(area) function(family) sprintf('<svg class="mx-svg" data-area="%s"></svg>', area)
toy_pictures <- list(urban = toy_picture("urban"), whole = toy_picture("whole"))
toy_dimensions <- list(list(id = "choice", label = "Shown", options = map_options(c(a = "A", b = "B", c = "C"))))
toy_areas <- c(urban = "Urban sectors", whole = "Whole municipalities")
toy_written <- write_map_explorer(toy_file, "toy", toy_dimensions, "a", toy_tables, toy_pictures, toy_areas,
                                  "whole", toy_municipalities, 600)
toy_html <- readLines(toy_file, encoding = "UTF-8")
toy_data <- jsonlite::fromJSON(sub('^<script type="application/json" class="mx-data">(.*)</script>$', "\\1",
                                   grep('class="mx-data"', toy_html, fixed = TRUE, value = TRUE)),
                               simplifyVector = FALSE)
check("write_map_explorer: one picture per area, shown only for the area the maps open with",
      toy_written == 2 &&
      identical(grep('<div class="mx-area"', toy_html, fixed = TRUE, value = TRUE),
                c('<div class="mx-area" data-area="urban" hidden>', '<div class="mx-area" data-area="whole">')) &&
      sum(grepl('<svg class="mx-svg"', toy_html, fixed = TRUE)) == 2 &&
      identical(vapply(toy_data$areas, `[[`, "", "id"), names(toy_areas)) &&
      identical(vapply(toy_data$areas, `[[`, "", "label"), unname(toy_areas)) &&
      identical(toy_data$default_area, "whole") && setequal(names(toy_data$maps), c("few", "many")))
check("write_map_explorer refuses an area without a picture, and to open with an area that is not offered",
      stopped(write_map_explorer(toy_file, "toy", toy_dimensions, "a", toy_tables, toy_pictures["urban"],
                                 toy_areas, "whole", toy_municipalities, 600)) &&
      stopped(write_map_explorer(toy_file, "toy", toy_dimensions, "a", toy_tables, toy_pictures, toy_areas,
                                 "rural", toy_municipalities, 600)))
check("new_map_collection refuses a map that lacks a municipality, and a name used twice",
      stopped(collection$add("short", "toy", "d", "Title", "line", "units", 0, "blue",
                             data.table(com = 1:7, value = 1))) &&
      stopped(collection$add("few", "toy", "e", "Title", "line", "units", 0, "blue",
                             data.table(com = toy_codes, value = 1))))

tracked_settings <- file.path(here::here("config"), c("config.yml", "pipeline.yml", "local.example.yml"))
check("the configuration files are plain ASCII, so that every computer reads them the same",
      all(file.exists(tracked_settings)) &&
      all(vapply(tracked_settings, function(file) {
        all(readBin(file, "raw", file.size(file)) < as.raw(128))
      }, logical(1))))
cut_file <- file.path(tempdir(), "cut.yml")
writeBin(c(charToRaw("first: 1\nsecond: caf"), as.raw(0xe9), charToRaw("\nthird: 3\n")), cut_file)
message_cut <- tryCatch(read_config(cut_file), error = function(e) conditionMessage(e))
check("read_config stops when a character cuts the reading of a file",
      is.character(message_cut) && grepl("Could not read", message_cut, fixed = TRUE))
check("the session uses UTF-8, the encoding of the files of the project",
      isTRUE(l10n_info()[["UTF-8"]]))

# ---- 24. Annex: dates of the emergency files, names of municipalities ---------
# The epidemiological week against a count of the weeks made by hand: every
# week from Sunday to Saturday belongs to the year that holds four or more of
# its days, and the weeks of a year are numbered in order
week_starts <- seq(as.Date("2007-12-30"), as.Date("2022-01-02"), by = "week")      # Sundays
stopifnot(all(format(week_starts, "%w") == "0"))
week_year <- vapply(seq_along(week_starts), function(i) {
  years <- as.integer(format(week_starts[i] + 0:6, "%Y"))
  as.integer(names(which.max(table(years))))             # seven days: one year holds four or more
}, integer(1))
week_number <- ave(seq_along(week_starts), week_year, FUN = seq_along)
all_days <- seq(as.Date("2008-01-06"), as.Date("2021-12-31"), by = "day")
by_hand <- week_number[findInterval(as.integer(all_days), as.integer(week_starts))]
check("epi_week: the week of every day of 2008 to 2021, against the weeks counted by hand",
      identical(epi_week(all_days), as.integer(by_hand)))
check("epi_week: 2008, 2014 and 2020 have 53 weeks, and 4 January 2009 opens week 1",
      identical(epi_week(as.Date(c("2009-01-03", "2009-01-04", "2015-01-03", "2021-01-02", "2012-01-01"))),
                c(53L, 1L, 53L, 53L, 1L)))
# Dates written as the files with the month first write them, read back
days_2009 <- seq(as.Date("2009-01-01"), as.Date("2009-12-31"), by = "day")
day_of_month <- as.integer(format(days_2009, "%d"))
as_those_files <- ifelse(day_of_month <= 12, format(days_2009, "%m/%d/%Y"), format(days_2009, "%d/%m/%Y"))
read_back <- read_written_dates(as_those_files, TRUE)
read_as_written <- read_written_dates(as_those_files, FALSE)
same_either_way <- day_of_month > 12 | day_of_month == as.integer(format(days_2009, "%m"))
check("read_written_dates: a year written month/day up to day 12 is read back day by day",
      all(read_back == days_2009))
check("read_written_dates: read day/month, those dates are wrong exactly when day and month can be exchanged",
      all((read_as_written == days_2009) == same_either_way))
check("read_written_dates: day/month dates as they are written",
      all(read_written_dates(c("07/01/2009", "13/07/2009", "29/02/2012"), FALSE) ==
            as.Date(c("2009-01-07", "2009-07-13", "2012-02-29"))))
check("read_written_dates stops at a date that is not a day of the calendar, or not written dd/mm/yyyy",
      stopped(read_written_dates("31/02/2009", FALSE)) && stopped(read_written_dates("1/2/2009", FALSE)))
check("plain_upper: capital letters without accents, whatever the source writes",
      identical(plain_upper(c("\u00d1u\u00f1oa", "\u00d1U\u00d1OA", "Maip\u00fa", "MAIPU", "Pe\u00f1alol\u00e9n",
                              "Estaci\u00f3n Central", "San Joaqu\u00edn")),
                c("NUNOA", "NUNOA", "MAIPU", "MAIPU", "PENALOLEN", "ESTACION CENTRAL", "SAN JOAQUIN")) &&
      !anyDuplicated(plain_upper(study_municipalities()$name)))
emergency_rules <- get_param("emergency")
check("the emergency files: one per public file, and those read month/day are among them",
      length(emergency_files()) == diff(unlist(emergency_rules$file_years)) + 1 &&
      identical(length(emergency_files()), length(emergency_official_files())) &&
      all(unlist(emergency_rules$day_month_exchanged_files) %in%
            seq(emergency_rules$file_years[[1]], emergency_rules$file_years[[2]])))

# ---- 25. Scenarios: cells of the burden, parts of the days with both exposures --
# Two municipalities and two years, with the days of each listed by hand
toy_days <- data.table(
  com = rep(c(1L, 2L), each = 12),
  date = rep(c(seq(as.Date("2010-01-01"), by = "day", length.out = 6),
               seq(as.Date("2011-01-01"), by = "day", length.out = 6)), 2),
  category = c("e00", "e00", "e00", "e10", "e11", "e11",     # municipality 1, 2010
               "e00", "e00", "e01", "e01", "e01", NA,        # municipality 1, 2011
               "e00", "e10", "e10", "e01", "e11", "e00",     # municipality 2, 2010
               "e00", "e00", "e00", "e00", "e11", "e01"),    # municipality 2, 2011
  deaths = c(4L, 6L, 5L, 7L, 9L, 8L,
             3L, 5L, 6L, 4L, 5L, 2L,
             10L, 12L, 9L, 11L, 15L, 8L,
             2L, 3L, 1L, 2L, 4L, 3L)
)
toy_days[, year := year(date)]
toy_cells <- burden_cells(toy_days)
# By hand: deaths per day on the days with neither exposure are 15/3, 8/2, 18/2 and 8/4
check("burden_cells: days and deaths of each category, in every municipality and year",
      identical(toy_cells$category, rep(c("e01", "e10", "e11"), 4)) &&
      identical(toy_cells$days, c(0L, 1L, 2L, 3L, 0L, 0L, 1L, 2L, 1L, 1L, 0L, 1L)) &&
      identical(toy_cells$observed, c(0L, 7L, 17L, 15L, 0L, 0L, 11L, 21L, 15L, 3L, 0L, 4L)))
check("burden_cells: expected deaths are the deaths per day of the days with neither exposure x days",
      isTRUE(all.equal(toy_cells$expected, c(0, 5, 10, 12, 0, 0, 9, 18, 9, 2, 0, 2))))
check("burden_cells: the deaths of the days without a category are counted apart",
      all(toy_cells$deaths_no_category == 2L))
check("burden_cells stops when a municipality and year has no day with neither exposure",
      stopped(burden_cells(toy_days[!(com == 1L & year == 2011L & category %in% "e00")])))

b <- c(e10 = log(1.08), e01 = log(1.03), e11 = log(1.20))
V <- matrix(c(4, 1, 1.5, 1, 3, 1.2, 1.5, 1.2, 6), 3, dimnames = list(names(b), names(b))) * 1e-4
toy_parts <- compound_day_parts(expected = 650, observed = 720, b, V, conf_level = 0.95)
toy_measures <- additive_interaction(b, V, conf_level = 0.95)
part_row <- function(name) toy_parts[part == name]
check("compound_day_parts: heatwave, ozone and interaction add up to the days with both exposures",
      isTRUE(all.equal(toy_parts[part != "total", sum(excess)], part_row("total")$excess)) &&
      isTRUE(all.equal(toy_parts[part != "total", sum(attributable)], part_row("total")$attributable)) &&
      isTRUE(all.equal(part_row("total")$excess, 650 * (1.20 - 1))) &&
      isTRUE(all.equal(part_row("total")$attributable, 720 * (1.20 - 1) / 1.20)))
check("compound_day_parts: the interaction part is expected x REOI and observed x AP, intervals included",
      isTRUE(all.equal(unlist(part_row("interaction")[, .(excess, excess_low, excess_high)],
                              use.names = FALSE),
                       650 * unlist(toy_measures[measure == "REOI", .(estimate, low, high)],
                                    use.names = FALSE))) &&
      isTRUE(all.equal(unlist(part_row("interaction")[, .(attributable, attributable_low,
                                                           attributable_high)], use.names = FALSE),
                       720 * unlist(toy_measures[measure == "AP", .(estimate, low, high)],
                                    use.names = FALSE))))
one_cell <- data.table(age_group = "all", category = c("e10", "e01", "e11"),
                       expected = c(0, 0, 650), observed = c(0, 0, 720))
whole_days <- attributable_deaths(one_cell, list(all = list(beta = b, covariance = V)),
                                  by = character(0), conf_level = 0.95)[category == "e11"]
columns <- c("excess", "excess_low", "excess_high", "attributable", "attributable_low",
             "attributable_high")
check("compound_day_parts: the total is the burden of the days with both of attributable_deaths",
      isTRUE(all.equal(unlist(part_row("total")[, ..columns]), unlist(whole_days[, ..columns]))))
z <- qnorm(0.975)
se_heatwave <- 720 * msm::deltamethod(~ (exp(x1) - 1) / exp(x3), b, V)
se_ozone <- 650 * msm::deltamethod(~ exp(x2) - 1, b, V)
check("compound_day_parts: delta-method intervals of the single parts equal msm::deltamethod",
      isTRUE(all.equal(part_row("heatwave")$attributable_high - part_row("heatwave")$attributable,
                       z * se_heatwave)) &&
      isTRUE(all.equal(part_row("ozone")$excess_high - part_row("ozone")$excess, z * se_ozone)))

# The burden of one model on the cells: the days of each category, and the
# deaths of attributable_deaths(); without a model, the days and the deaths only
toy_burden <- model_burden(toy_cells, b, V, conf_level = 0.95)
toy_direct <- attributable_deaths(copy(toy_cells)[, age_group := "all"],
                                  list(all = list(beta = b, covariance = V)), character(0), 0.95)
toy_without <- model_burden(toy_cells, NULL, NULL, conf_level = 0.95)
check("model_burden: the deaths of attributable_deaths with the days of each category, which add up to 'any'",
      identical(toy_burden$category, c("e10", "e01", "e11", "any")) &&
      isTRUE(all.equal(toy_burden[, !"exposure_days"], toy_direct)) &&
      identical(toy_burden$exposure_days, c(3L, 5L, 4L, 12L)) &&
      isTRUE(all.equal(toy_burden[category == "any", excess], toy_burden[category != "any", sum(excess)])))
check("model_burden: a model that is not estimable keeps the days and the deaths, without estimates",
      identical(names(toy_without), names(toy_burden)) &&
      isTRUE(all.equal(toy_without[, .(category, expected, observed, exposure_days)],
                       toy_burden[, .(category, expected, observed, exposure_days)])) &&
      all(is.na(toy_without$excess)) && all(is.na(toy_without$attributable_high)))

# ---- 26. Every figure of a report has its table --------------------------------
# A figure has its table when a table chunk follows it before the next figure
# or heading, or when its chunk names the tables with its values in a comment:
#   # Values of this figure: tbl-a, tbl-b
figures_without_table <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  in_chunk <- cumsum(grepl("^```", lines)) %% 2 == 1
  labelled <- in_chunk & grepl("^#\\| label: (fig|tbl)-", lines)
  label <- ifelse(labelled, trimws(sub("^#\\| label: ", "", lines)), NA_character_)
  heading <- !in_chunk & grepl("^#{1,6} ", lines)
  events <- which(labelled | heading)
  kind <- ifelse(heading[events], "heading", substr(label[events], 1, 3))
  tables <- label[labelled & startsWith(ifelse(is.na(label), "", label), "tbl-")]
  missing <- character(0)
  for (k in which(kind == "fig")) {
    followed <- k < length(events) && kind[k + 1] == "tbl"
    after <- lines[seq(events[k], length(lines))]
    chunk <- after[seq_len(which(grepl("^```", after))[1])]
    named <- grep("^# Values of this figure: ", chunk, value = TRUE)
    named <- trimws(unlist(strsplit(sub("^# Values of this figure: ", "", named), ",")))
    declared <- length(named) > 0 && all(named %in% tables)
    if (!followed && !declared) missing <- c(missing, label[events[k]])
  }
  missing
}
toy_page <- tempfile(fileext = ".qmd")
writeLines(c("## One", "```{r}", "#| label: fig-a", "plot(1)", "```", "```{r}", "#| label: tbl-a",
             "1", "```", "```{r}", "#| label: fig-b", "# Values of this figure: tbl-a", "plot(1)",
             "```", "## Two", "```{r}", "#| label: fig-c", "plot(1)", "```", "## Three", "```{r}",
             "#| label: tbl-c", "1", "```"), toy_page)
check("figures_without_table: a table after the figure or one named in its chunk counts; a table under another heading does not",
      identical(figures_without_table(toy_page), "fig-c"))
report_pages <- list.files(here::here("docs"), pattern = "^[^p_].*\\.qmd$", full.names = TRUE)
without_table <- unlist(lapply(report_pages, function(path) {
  missing <- figures_without_table(path)
  if (length(missing) > 0) paste(basename(path), missing)
}))
check(paste0("every figure of the reports has its table",
             if (length(without_table) > 0) paste0(": missing for ", paste(without_table, collapse = "; "))),
      length(report_pages) > 0 && length(without_table) == 0)

# ---- 27. Daily counts: conditional Poisson, two stages, choice between models ----
# The simulated deaths of section 7 as daily counts: `grid` has one row per
# municipality and day, with the deaths n and the exposures hw and oz; `truth`
# holds the true log odds ratios and `weighted` the conditional logistic fit.
counts <- copy(grid)
counts[, `:=`(e10 = as.integer(hw == 1 & oz == 0), e01 = as.integer(hw == 0 & oz == 1),
              e11 = as.integer(hw == 1 & oz == 1))]
setorder(counts, com, date)
counts[, stratum := .GRP, by = .(com, year(date), month(date), wday(date))]
counts[, month_stratum := .GRP, by = .(com, year(date), month(date))]
E <- as.matrix(counts[, .(e10, e01, e11)])
poisson_fit <- fit_conditional_poisson(counts$n, E, counts$stratum)
check("fit_conditional_poisson: with the strata of the case-crossover design, the coefficients of the conditional logistic regression",
      max(abs(poisson_fit$coefficients - coef(weighted))) < 1e-7)
check("fit_conditional_poisson: and its standard errors",
      max(abs(sqrt(diag(poisson_fit$covariance)) / sqrt(diag(vcov(weighted))) - 1)) < 1e-6)
check("fit_conditional_poisson: every death is in a stratum that is used",
      poisson_fit$events == nrow(deaths) && poisson_fit$days == nrow(counts))
few <- counts[com <= 3]
with_indicators <- glm(n ~ e10 + e01 + e11 + factor(stratum), family = poisson(), data = few)
conditional <- fit_conditional_poisson(few$n, as.matrix(few[, .(e10, e01, e11)]), few$stratum)
check("fit_conditional_poisson: the coefficients and standard errors of a Poisson regression with one indicator per stratum",
      max(abs(conditional$coefficients - coef(with_indicators)[2:4])) < 1e-6 &&
      max(abs(sqrt(diag(conditional$covariance)) / sqrt(diag(vcov(with_indicators)))[2:4] - 1)) < 1e-6)
check("fit_conditional_poisson: the dispersion is the Pearson chi-squared of that regression over its degrees of freedom",
      isTRUE(all.equal(conditional$dispersion,
                       sum(residuals(with_indicators, "pearson")^2) / with_indicators$df.residual,
                       tolerance = 1e-6)))
with_gap <- E
with_gap[1, 1] <- NA
other_strata <- counts$stratum != counts$stratum[1]
without_stratum <- fit_conditional_poisson(counts$n[other_strata], E[other_strata, ],
                                           counts$stratum[other_strata])
left_out <- fit_conditional_poisson(counts$n, with_gap, counts$stratum)
check("fit_conditional_poisson: a stratum with a missing value is left out whole",
      left_out$strata == poisson_fit$strata - 1 &&
      isTRUE(all.equal(left_out$coefficients, without_stratum$coefficients)))
no_terms <- fit_conditional_poisson(counts$n, E[, 0], counts$stratum)
check("fit_conditional_poisson: the model without terms has the log-likelihood of the model at zero",
      length(no_terms$coefficients) == 0 && isTRUE(all.equal(no_terms$loglik, poisson_fit$loglik_null)) &&
      poisson_fit$loglik > poisson_fit$loglik_null)
weekday <- model.matrix(~ factor(wday(counts$date)))[, -1]
colnames(weekday) <- paste0("weekday", 2:7)
by_month <- fit_conditional_poisson(counts$n, cbind(E, weekday), counts$month_stratum)
month_terms <- colnames(E)
z_month <- (by_month$coefficients[month_terms] - truth) / sqrt(diag(by_month$covariance)[month_terms])
check("fit_conditional_poisson: strata of municipality and month, with the day of the week as a covariate, recover the true odds ratios (within 3 standard errors)",
      all(abs(z_month) < 3))
check("fit_conditional_poisson: those strata give smaller standard errors than the strata that hold the day of the week",
      all(diag(by_month$covariance)[month_terms] < diag(poisson_fit$covariance)))

specification <- hausman_test(poisson_fit$coefficients, by_month$coefficients[month_terms],
                              poisson_fit$covariance, by_month$covariance[month_terms, month_terms])
distance <- mahalanobis(poisson_fit$coefficients - by_month$coefficients[month_terms], rep(0, 3),
                        poisson_fit$covariance - by_month$covariance[month_terms, month_terms])
check("hausman_test: the distance between the two estimates in the metric of the difference of their covariance matrices",
      specification$defined && isTRUE(all.equal(specification$statistic, distance)) &&
      isTRUE(all.equal(specification$p_value, pchisq(distance, 3, lower.tail = FALSE))))
cat("     Hausman test, weekday strata against month strata, simulated data: p =",
    sprintf("%.3f", specification$p_value), "\n")
check("hausman_test: deaths simulated without an effect of the day of the week do not reject the more precise model",
      specification$p_value > 0.001)
check("hausman_test: not defined when the second estimator is not the more precise of the two",
      !hausman_test(by_month$coefficients[month_terms], poisson_fit$coefficients,
                    by_month$covariance[month_terms, month_terms], poisson_fit$covariance)$defined)

first_days <- counts[com == 1, date]
time_terms <- season_time_basis(first_days, df_per_month = 1)
seasons <- attr(time_terms, "seasons")
check("season_time_basis: one run of days per warm season, with one degree of freedom per month",
      identical(seasons$days, c(152L, 151L, 151L)) && all(seasons$months == 5) &&
      all(seasons$time_df == 5) && ncol(time_terms) == sum(1 + seasons$time_df) &&
      qr(time_terms)$rank == ncol(time_terms))
check("season_time_basis: the terms of a season are zero outside it",
      all(time_terms[attr(time_terms, "season") != 1, grepl("^season1(_|$)", colnames(time_terms))] == 0) &&
      all(time_terms[attr(time_terms, "season") == 1, "season1"] == 1))
straight <- season_time_basis(first_days, df_per_month = 0.2)
check("season_time_basis: with one degree of freedom the term of a season is a straight line",
      all(attr(straight, "seasons")$time_df == 1) &&
      max(abs(diff(straight[attr(straight, "season") == 1, "season1_t1"], differences = 2))) < 1e-12)

one <- counts[com == 1]
exposure_one <- as.matrix(one[, .(e10, e01, e11)])
base_one <- cbind(time_terms, weekday[counts$com == 1, ])
first <- fit_first_stage(one$n, exposure_one, base_one, start = NULL)
# glm() stops its iterations early by default, which moves the dispersion in its fifth digit
quasi <- glm(one$n ~ 0 + exposure_one + base_one, family = quasipoisson(),
             control = glm.control(epsilon = 1e-12, maxit = 100))
check("fit_first_stage: coefficients, covariance, deviance, dispersion and parameters of the quasi-Poisson regression of glm()",
      first$estimable && max(abs(first$coefficients - coef(quasi)[1:3])) < 1e-6 &&
      isTRUE(all.equal(unname(first$covariance), unname(vcov(quasi)[1:3, 1:3]), tolerance = 1e-6)) &&
      isTRUE(all.equal(first$deviance, deviance(quasi))) &&
      isTRUE(all.equal(first$dispersion, summary(quasi)$dispersion, tolerance = 1e-6)) &&
      first$parameters == quasi$rank)
without_exposure <- fit_first_stage(one$n, exposure_one[, 0], base_one, start = NULL)
restarted <- fit_first_stage(one$n, exposure_one, base_one, start = without_exposure$base_coefficients)
check("fit_first_stage: the model without exposure has no category, and a fit started from it is the same fit",
      !without_exposure$estimable && is.null(without_exposure$coefficients) &&
      without_exposure$parameters == ncol(base_one) &&
      isTRUE(all.equal(restarted$coefficients, first$coefficients, tolerance = 1e-7)) &&
      isTRUE(all.equal(restarted$deviance, first$deviance)))
no_deaths <- one$n
no_deaths[exposure_one[, "e10"] == 1] <- 0L
limit <- fit_first_stage(no_deaths, exposure_one, base_one, start = NULL)
diverging <- suppressWarnings(glm(no_deaths ~ 0 + exposure_one + base_one, family = poisson(),
                                  control = glm.control(maxit = 200)))
check("fit_first_stage: a category with days and no deaths is not estimable; its days add nothing to the deviance and it counts as a parameter",
      !limit$estimable && is.null(limit$coefficients) && limit$parameters == diverging$rank &&
      abs(limit$deviance / deviance(diverging) - 1) < 1e-6)
no_days <- exposure_one
no_days[, "e10"] <- 0L
check("fit_first_stage: a category without days has no coefficient and is not counted",
      !fit_first_stage(one$n, no_days, base_one, start = NULL)$estimable &&
      fit_first_stage(one$n, no_days, base_one, start = NULL)$parameters == ncol(base_one) + 2)

# With the same covariance S in every municipality the restricted maximum
# likelihood estimates have a closed form: the mean of the coefficients, their
# sample covariance C over the number of municipalities, and C - S between
# municipalities
within <- matrix(c(4, 1, 1.5, 1, 3, 1.2, 1.5, 1.2, 6), 3) * 1e-4
between <- matrix(c(9, 2, 1, 2, 8, 3, 1, 3, 12), 3) * 1e-4
n_units <- 60
simulated <- mvtnorm::rmvnorm(n_units, c(0.10, 0.05, 0.25), within + between)
colnames(simulated) <- c("e10", "e01", "e11")
pooled <- pool_coefficients(lapply(seq_len(n_units), function(i) simulated[i, ]),
                            rep(list(within), n_units))
sample_covariance <- cov(simulated)
stopifnot(min(eigen(sample_covariance - within)$values) > 0)     # the closed form holds
cat("     pooled coefficients: largest relative difference with the closed form, covariance",
    sprintf("%.1e", max(abs(pooled$covariance / (sample_covariance / n_units) - 1))), " tau",
    sprintf("%.1e", max(abs(pooled$tau / sqrt(diag(sample_covariance - within)) - 1))), "\n")
check("pool_coefficients: the mean of the coefficients of the municipalities when all have the same covariance",
      max(abs(pooled$coefficients - colMeans(simulated))) < 1e-8 && pooled$units == n_units)
check("pool_coefficients: its covariance and the variance between municipalities equal the closed form",
      max(abs(pooled$covariance / (sample_covariance / n_units) - 1)) < 1e-3 &&
      max(abs(pooled$tau / sqrt(diag(sample_covariance - within)) - 1)) < 1e-3)

weights <- akaike_weights(c(100, 102, 110))
check("akaike_weights: they add up to one, and a difference of 2 in the criterion is a ratio of e",
      isTRUE(all.equal(sum(weights), 1)) && isTRUE(all.equal(weights[1] / weights[2], exp(1))) &&
      isTRUE(all.equal(weights[1] / weights[3], exp(5))))

# The three models of deliverable 3 for one set of daily deaths: the days of
# `counts`, in its order, without covariates
setting <- daily_models_setting(counts[, .(com, date)], NULL, time_df_per_month = 1)
check("daily_models_setting: the strata of the two conditional designs, the day of the week and the time terms of the days",
      all(setting$days$stratum_weekday == counts$stratum) &&
      all(setting$days$stratum_month == counts$month_stratum) &&
      all(setting$weekday == weekday) && isTRUE(all.equal(setting$time_terms, time_terms)) &&
      identical(setting$dates, first_days) && length(setting$codes) == 20)
three_designs <- data.table(design = c("case_crossover", "two_stage", "case_time_series"), adjusted = FALSE)
every_date <- rep(TRUE, length(setting$dates))
log_or_of <- function(row) unlist(row[, .(log_or_e10, log_or_e01, log_or_e11)])
se_of <- function(row) unlist(row[, .(se_e10, se_e01, se_e11)])
three <- fit_daily_models(setting, counts$n, E, three_designs, every_date, conf_level = 0.95)
plan_row <- three[design == "case_crossover"]
check("fit_daily_models: the case-crossover design is the conditional logistic regression of the plan, with the deaths of each category",
      plan_row$estimable && max(abs(log_or_of(plan_row) - coef(weighted))) < 1e-7 &&
      max(abs(se_of(plan_row) / sqrt(diag(vcov(weighted))) - 1)) < 1e-6 &&
      plan_row$deaths == nrow(deaths) && plan_row$deaths_e11 == counts[e11 == 1, sum(n)] &&
      plan_row$deaths_e00 == counts[e10 + e01 + e11 == 0, sum(n)])
month_row <- three[design == "case_time_series"]
check("fit_daily_models: the case time series design is the fit with strata of municipality and month, its standard errors multiplied by the square root of the dispersion",
      max(abs(log_or_of(month_row) - by_month$coefficients[month_terms])) < 1e-10 &&
      max(abs(se_of(month_row) - sqrt(by_month$dispersion * diag(by_month$covariance)[month_terms]))) < 1e-10 &&
      isTRUE(all.equal(month_row$dispersion, by_month$dispersion)))
# The two stages by hand, on the dates `keep`
two_stages <- function(n, keep) {
  fits <- lapply(setting$codes, function(code) {
    rows <- which(counts$com == code)
    base <- cbind(time_terms, weekday[rows, ])[keep, , drop = FALSE]
    base <- base[, colSums(base != 0) > 0, drop = FALSE]
    rows <- rows[keep]
    null <- fit_first_stage(n[rows], E[rows, 0], base, start = NULL)
    fit_first_stage(n[rows], E[rows, ], base, start = null$base_coefficients)
  })
  pool_coefficients(lapply(fits, `[[`, "coefficients"), lapply(fits, `[[`, "covariance"))
}
by_hand <- two_stages(counts$n, every_date)
two_row <- three[design == "two_stage"]
check("fit_daily_models: the two-stage design is fit_first_stage() in each municipality and pool_coefficients() over them",
      two_row$estimable && two_row$municipalities_estimable == 20 &&
      max(abs(log_or_of(two_row) - by_hand$coefficients)) < 1e-8 &&
      max(abs(se_of(two_row) - sqrt(diag(by_hand$covariance)))) < 1e-8 &&
      isTRUE(all.equal(two_row$heterogeneity_p, by_hand$q_p)))
described <- describe_categories(coef(weighted), vcov(weighted), conf_level = 0.95)
direct_interaction <- additive_interaction(coef(weighted), vcov(weighted), conf_level = 0.95)
check("describe_categories: the odds ratios with their intervals, the covariances and the measures of additive_interaction()",
      isTRUE(all.equal(described$or_e11, exp(coef(weighted)[["e11"]]))) &&
      isTRUE(all.equal(described$or_low_e10,
                       exp(coef(weighted)[["e10"]] - qnorm(0.975) * sqrt(vcov(weighted)["e10", "e10"])))) &&
      isTRUE(all.equal(described$cov_e10_e11, vcov(weighted)["e10", "e11"])) &&
      isTRUE(all.equal(c(described$reoi, described$reoi_low, described$reoi_high),
                       unlist(direct_interaction[measure == "REOI", .(estimate, low, high)]),
                       check.attributes = FALSE)) &&
      isTRUE(all.equal(described$ap, direct_interaction[measure == "AP", estimate])))
# Part of the dates: the first warm season
first_season <- attr(time_terms, "season") == 1
rows_kept <- rep(first_season, times = length(setting$codes))
part <- fit_daily_models(setting, counts$n, E, three_designs, first_season, conf_level = 0.95)
part_plan <- fit_conditional_poisson(counts$n[rows_kept], E[rows_kept, ], counts$stratum[rows_kept])
part_two <- two_stages(counts$n, first_season)
check("fit_daily_models: with part of the dates, every design is fitted to the deaths of those dates, and the time terms of the other seasons are left out",
      all(part$deaths == sum(counts$n[rows_kept])) &&
      max(abs(log_or_of(part[design == "case_crossover"]) - part_plan$coefficients)) < 1e-10 &&
      max(abs(log_or_of(part[design == "two_stage"]) - part_two$coefficients)) < 1e-8 &&
      max(abs(se_of(part[design == "two_stage"]) - sqrt(diag(part_two$covariance)))) < 1e-8)
no_both <- counts$n
no_both[E[, "e11"] == 1] <- 0L
none <- fit_daily_models(setting, no_both, E, three_designs, every_date, conf_level = 0.95)
check("fit_daily_models: a category without deaths leaves no model with an estimate, and the rows keep their counts",
      nrow(none) == 3 && !any(none$estimable) && all(none$deaths_e11 == 0) && all(is.na(none$or_e11)) &&
      all(none$municipalities_estimable == 0) && all(none$deaths == sum(no_both)))
one_short <- counts$n
one_short[counts$com == 1 & E[, "e10"] == 1] <- 0L
short <- fit_daily_models(setting, one_short, E, three_designs, every_date, conf_level = 0.95)
check("fit_daily_models: the two-stage design needs deaths in the three categories in every municipality; the conditional designs do not",
      short[design == "two_stage", !estimable && municipalities_estimable == 19 && is.na(or_e11)] &&
      short[design != "two_stage", all(estimable) && !anyNA(or_e11)])
told <- fit_daily_models(setting, counts$n, E, three_designs[design == "two_stage"], every_date, conf_level = 0.95,
                         null_two_stage = list(`FALSE` = "it could not be fitted"), strict = FALSE)
check("fit_daily_models: a first stage without exposure that could not be fitted leaves the two-stage model without an estimate, with the reason",
      !told$estimable && is.na(told$or_e11) &&
      told$fit_warnings == "model without exposure: it could not be fitted")
given <- fit_daily_models(setting, counts$n, E, three_designs[design == "two_stage"], every_date, conf_level = 0.95,
                          null_two_stage = list(`FALSE` = daily_first_stage(setting, counts$n, NULL, FALSE, every_date)))
check("fit_daily_models: the first stage without exposure can be given, and the fit is the same",
      isTRUE(all.equal(log_or_of(given), log_or_of(two_row), tolerance = 1e-10)))
# A covariate that changes from day to day, the same in every run of the tests
covariate <- cbind(z1 = sin(as.numeric(counts$date) / 5 + counts$com), z2 = cos(as.numeric(counts$date) / 11))
with_covariates <- daily_models_setting(counts[, .(com, date)], covariate, time_df_per_month = 1)
adjusted_row <- fit_daily_models(with_covariates, counts$n, E, data.table(design = "case_crossover", adjusted = TRUE),
                                 every_date, conf_level = 0.95)
adjusted_direct <- fit_conditional_poisson(counts$n, cbind(E, covariate), counts$stratum)
check("fit_daily_models: with covariates, the terms of the covariates of the setting enter the model",
      max(abs(log_or_of(adjusted_row) - adjusted_direct$coefficients[month_terms])) < 1e-10 &&
      max(abs(se_of(adjusted_row) - sqrt(diag(adjusted_direct$covariance)[month_terms]))) < 1e-10)
with_gap_exposure <- E
with_gap_exposure[1, "e10"] <- NA
check("fit_daily_models stops when the exposure of a day that is kept is not known, and not when that day is left out",
      inherits(try(fit_daily_models(setting, counts$n, with_gap_exposure, three_designs[1], every_date, 0.95),
                   silent = TRUE), "try-error") &&
      fit_daily_models(setting, counts$n, with_gap_exposure, three_designs[1],
                       setting$dates != setting$dates[1], 0.95)$estimable)

# ---- 28. Temperature series: readers, shared indicators, agreement ------------
# A file of points as delivered: year, month, day and one column per
# municipality, headed by its name, in an order that is not that of the codes
toy_places <- data.table(code = c(13101L, 13102L), name = c("Ñuñoa", "Alpha"))
toy_dates <- seq(as.Date("2000-02-27"), as.Date("2000-03-02"), by = "day")     # with 29 February
points_table <- data.table(year = year(toy_dates), month = month(toy_dates), day = mday(toy_dates),
                           Alpha = c(20.5, 21, 22.25, 23, 24), Other = 1:5,
                           `Ñuñoa` = c(30, 31.5, 32, 33, 34.75))
points_file <- file.path(tempdir(), "points.csv")
fwrite(points_table, points_file)
points_long <- read_cr2met_points(points_file, "tmax", toy_places)
check("read_cr2met_points: each municipality gets the column headed by its name, in long form",
      identical(names(points_long), c("com", "date", "tmax")) && nrow(points_long) == 10 &&
      identical(points_long[com == 13101L, tmax], points_table[["Ñuñoa"]]) &&
      identical(points_long[com == 13102L, tmax], points_table$Alpha) &&
      all(points_long[com == 13102L, date] == toy_dates) && any(format(points_long$date, "%m-%d") == "02-29"))
write_points <- function(table) {
  file <- tempfile(fileext = ".csv")
  fwrite(table, file)
  file
}
check("read_cr2met_points stops on a missing municipality, a repeated day, a missing-value code, other first columns",
      stopped(read_cr2met_points(points_file, "tmax", rbind(toy_places, data.table(code = 13103L, name = "Absent")))) &&
      stopped(read_cr2met_points(write_points(rbind(points_table, points_table[5])), "tmax", toy_places)) &&
      stopped(read_cr2met_points(write_points(copy(points_table)[3, Alpha := -9999]), "tmax", toy_places)) &&
      stopped(read_cr2met_points(write_points(setnames(copy(points_table), "day", "dia")), "tmax", toy_places)))

# The series of the configuration
series_rules <- get_param("temperature", "series")
series_inputs <- unlist(lapply(series_rules, function(rules) c(rules$tmax, rules$tmin)))
check("temperature series: the main one comes first, and each names a known layout and inputs of the configuration",
      identical(temperature_series_names()[1], get_param("temperature", "series_main")) &&
      setequal(temperature_series_names(), names(series_rules)) && length(series_rules) >= 2 &&
      all(vapply(series_rules, function(rules) rules$layout, "") %in% c("columns_by_code", "columns_by_name")) &&
      all(vapply(series_rules, function(rules) nzchar(rules$label), TRUE)) &&
      !anyDuplicated(series_inputs) && all(series_inputs %in% names(get_param("inputs"))) &&
      get_param("temperature", "series_of_reference_study") %in% names(series_rules))
check("read_temperature_series stops on a series that the configuration does not name",
      stopped(read_temperature_series("no_such_series", toy_places)))

# Percentiles by municipality, against their definition (type 7): for the
# values 1 to 101 the p-th percentile is p + 1
toy_percentiles <- tmax_percentiles(data.table(com = rep(1:2, each = 101), tmax = c(101:1, 2 * (1:101))),
                                    c(90, 95, 99))
check("tmax_percentiles: the percentiles of each municipality, with the default quantile of R",
      identical(names(toy_percentiles), c("com", "p90", "p95", "p99")) &&
      isTRUE(all.equal(unlist(toy_percentiles[com == 1, .(p90, p95, p99)], use.names = FALSE), c(91, 96, 100))) &&
      isTRUE(all.equal(unlist(toy_percentiles[com == 2, .(p90, p95, p99)], use.names = FALSE), c(182, 192, 200))))

# The shared calculation of the indicators, on two made-up municipalities:
# three years, of which the second is the reference year
toy_calendar <- seq(as.Date("2001-01-01"), as.Date("2003-12-31"), by = "day")
toy_series <- function(code, shift_c) {
  data.table(com = code, date = toy_calendar,
             tmax = round(24 + shift_c + 8 * sin(2 * pi * (yday(toy_calendar) - 15) / 365) +
                            rnorm(length(toy_calendar), 0, 2.5), 2),
             tmin = round(10 + shift_c + 5 * sin(2 * pi * (yday(toy_calendar) - 15) / 365) +
                            rnorm(length(toy_calendar), 0, 2), 2),
             temp_filled = FALSE)
}
toy_temp <- rbind(toy_series(1L, 0), toy_series(2L, 4))
# One day of the reference year was filled in, with a value above every other
toy_temp[com == 1L & date == as.Date("2002-07-01"), `:=`(tmax = 99, temp_filled = TRUE)]
# The last days of the first municipality are hot, and so is the first day of the second
toy_temp[com == 1L & date >= as.Date("2003-12-29"), tmax := 45]
toy_temp[com == 2L & date == as.Date("2001-01-01"), tmax := 45]
toy_rules <- list(percentile_reference_years = c(2002, 2002), percentile_thresholds = c(90, 95),
                  percentile_season = "all_year", absolute_threshold_celsius = 30,
                  min_consecutive_days = c(2, 3), include_ehf = TRUE,
                  ehf_acclimatisation_days = 30, ehf_reference_percentile = 95,
                  ehf_zero_tolerance = 1e-9)
toy_warm <- c(11, 12, 1, 2, 3)
toy_before <- copy(toy_temp)
toy_result <- temperature_indicators(toy_temp, toy_rules, toy_warm)
toy_days <- toy_result$days
by_hand <- toy_temp[year(date) == 2002 & temp_filled == FALSE,
                    .(p90 = quantile(tmax, 0.90, names = FALSE), p95 = quantile(tmax, 0.95, names = FALSE)), by = com]
check("temperature_indicators: thresholds from the reference years, without the days that were filled in",
      isTRUE(all.equal(as.data.frame(toy_result$thresholds_in_use), as.data.frame(by_hand))) &&
      setequal(toy_result$thresholds$season_rule, c("all_year", "warm_season")) &&
      nrow(toy_result$thresholds) == 4 && max(by_hand$p95) < 99)
check("temperature_indicators leaves its input as it was, and does not depend on the order of the rows",
      isTRUE(all.equal(toy_temp, toy_before)) &&
      isTRUE(all.equal(temperature_indicators(toy_temp[sample(.N)], toy_rules, toy_warm)$days, toy_days)))
toy_check <- merge(toy_before, by_hand, by = "com")
setorder(toy_check, com, date)
toy_check[, `:=`(hot_p90 = as.integer(tmax > p90), hot_30c = as.integer(tmax > 30))]
toy_check[, `:=`(hw_p90_2d = consecutive_flag(hot_p90, 2), hw_p90_3d = consecutive_flag(hot_p90, 3),
                 hw_30c_2d = consecutive_flag(hot_30c, 2)), by = com]
toy_check[, hw_ehf_3d := as.integer(excess_heat_factor(tmax, tmin, year(date) == 2002 & !temp_filled, 3, 30,
                                                       0.95)$ehf > toy_rules$ehf_zero_tolerance), by = com]
same_flag <- function(column) identical(toy_days[[column]], toy_check[[column]])
check("temperature_indicators: hot days strictly above the threshold, consecutive days and excess heat factor by hand",
      nrow(toy_days) == nrow(toy_check) && all(toy_days$com == toy_check$com) &&
      all(toy_days$date == toy_check$date) && same_flag("hot_p90") && same_flag("hot_30c") &&
      same_flag("hw_p90_2d") && same_flag("hw_p90_3d") && same_flag("hw_30c_2d") && same_flag("hw_ehf_3d") &&
      setequal(grep("^hw_", names(toy_days), value = TRUE),
               c(outer(c("hw_p90", "hw_p95", "hw_30c", "hw_ehf"), c("_2d", "_3d"), paste0))))
exact <- copy(toy_before)[com == 1L & date == as.Date("2003-06-01"), tmax := by_hand[com == 1L, p90]]
check("temperature_indicators: a day at the threshold is not a hot day",
      temperature_indicators(exact, toy_rules, toy_warm)$days[com == 1L & date == as.Date("2003-06-01"), hot_p90] == 0)
check("temperature_indicators counts consecutive days within each municipality, not across them",
      toy_days[com == 1L & date == as.Date("2003-12-31"), hw_30c_2d] == 1 &&
      toy_days[com == 2L & date == as.Date("2001-01-01"), hot_30c] == 1 &&
      is.na(toy_days[com == 2L & date == as.Date("2001-01-01"), hw_30c_2d]))
warm_rules <- modifyList(toy_rules, list(percentile_season = "warm_season"))
warm_by_hand <- toy_temp[year(date) == 2002 & temp_filled == FALSE & month(date) %in% toy_warm,
                         .(p90 = quantile(tmax, 0.90, names = FALSE), p95 = quantile(tmax, 0.95, names = FALSE)), by = com]
check("temperature_indicators: with the rule of the warm season, thresholds from its days only",
      isTRUE(all.equal(as.data.frame(temperature_indicators(toy_temp, warm_rules, toy_warm)$thresholds_in_use),
                       as.data.frame(warm_by_hand))) && !isTRUE(all.equal(warm_by_hand$p90, by_hand$p90)))

# A factor of zero is not a heatwave day, whatever the rounding of the computer:
# a constant series, 20 degrees, with a week that is warmer by less than the
# tolerance, then by an amount inside the band that the calculation refuses,
# then by two degrees
flat <- data.table(com = 1L, date = toy_calendar, tmax = 20, tmin = 20, temp_filled = FALSE)
warm_week <- flat$date >= as.Date("2003-07-01") & flat$date <= as.Date("2003-07-07")
warmer_by <- function(degrees) copy(flat)[warm_week, `:=`(tmax = tmax + degrees, tmin = tmin + degrees)]
tiny <- temperature_indicators(warmer_by(1e-10), toy_rules, toy_warm)$days[date == as.Date("2003-07-06")]
clear <- temperature_indicators(warmer_by(2), toy_rules, toy_warm)$days[date == as.Date("2003-07-06")]
check("temperature_indicators: a factor within the tolerance of zero is not a heatwave day, a clear one is",
      tiny$ehf_3d > 0 && tiny$ehf_3d < toy_rules$ehf_zero_tolerance && tiny$hw_ehf_3d == 0 &&
      tiny$hw_ehf_2d == 0 && clear$ehf_3d > 1 && clear$hw_ehf_3d == 1 &&
      temperature_indicators(flat, toy_rules, toy_warm)$days[!is.na(hw_ehf_3d), all(hw_ehf_3d == 0)])
check("temperature_indicators stops when the tolerance does not tell zero from the smallest factors",
      stopped(temperature_indicators(warmer_by(5e-8), toy_rules, toy_warm)) &&
      stopped(temperature_indicators(toy_temp, modifyList(toy_rules, list(ehf_zero_tolerance = 1e-3)), toy_warm)) &&
      stopped(temperature_indicators(toy_temp, modifyList(toy_rules, list(ehf_zero_tolerance = 0)), toy_warm)))
check("the tolerance of the excess heat factor is set, far below the hundredths of a degree of the series",
      get_param("temperature", "ehf_zero_tolerance") > 0 && get_param("temperature", "ehf_zero_tolerance") <= 1e-6)

# Agreement of two flags: 3 of 4 days agree, and 2 would by chance
check("cohen_kappa: a case by hand, identical flags, opposite flags, constant flags",
      isTRUE(all.equal(cohen_kappa(c(1, 1, 0, 0), c(1, 0, 0, 0)), 0.5)) &&
      isTRUE(all.equal(cohen_kappa(c(1, 0, 1, 0), c(1, 0, 1, 0)), 1)) &&
      isTRUE(all.equal(cohen_kappa(c(1, 0), c(0, 1)), -1)) &&
      is.na(cohen_kappa(c(0, 0, 0), c(0, 0, 0))) && stopped(cohen_kappa(c(1, 0), c(1, NA))))

# ---- 29. Homogeneity of the estimates of groups that do not overlap -----------
# Three log odds ratios with their standard errors
group_estimates <- c(0.10, 0.02, 0.21)
group_errors <- c(0.04, 0.03, 0.09)
homogeneity <- heterogeneity_q(group_estimates, group_errors)
by_hand_pooled <- sum(group_estimates / group_errors^2) / sum(1 / group_errors^2)
by_hand_q <- sum((group_estimates - by_hand_pooled)^2 / group_errors^2)
fixed_effect <- metafor::rma(yi = group_estimates, sei = group_errors, method = "FE")
check("heterogeneity_q: the weighted mean, Q and its p-value, by hand and against metafor::rma",
      isTRUE(all.equal(homogeneity$pooled, by_hand_pooled)) && isTRUE(all.equal(homogeneity$q, by_hand_q)) &&
      homogeneity$df == 2 && homogeneity$groups == 3 &&
      isTRUE(all.equal(homogeneity$q, as.numeric(fixed_effect$QE))) &&
      isTRUE(all.equal(homogeneity$p_value, as.numeric(fixed_effect$QEp))) &&
      isTRUE(all.equal(homogeneity$pooled, as.numeric(fixed_effect$beta))))
two_groups <- heterogeneity_q(group_estimates[1:2], group_errors[1:2])
z_of_difference <- (group_estimates[1] - group_estimates[2]) / sqrt(sum(group_errors[1:2]^2))
check("heterogeneity_q: with two groups, the square of the z statistic of their difference and its p-value",
      isTRUE(all.equal(two_groups$q, z_of_difference^2)) &&
      isTRUE(all.equal(two_groups$p_value, 2 * stats::pnorm(-abs(z_of_difference)))))
check("heterogeneity_q: equal estimates give Q = 0; one estimate has no test; a missing value stops it",
      isTRUE(all.equal(heterogeneity_q(c(0.3, 0.3, 0.3), c(0.1, 0.2, 0.05))$q, 0)) &&
      heterogeneity_q(c(0.3, 0.3, 0.3), c(0.1, 0.2, 0.05))$p_value == 1 &&
      is.na(heterogeneity_q(0.3, 0.1)$q) && heterogeneity_q(0.3, 0.1)$groups == 1 &&
      stopped(heterogeneity_q(c(0.3, NA), c(0.1, 0.1))))

cat("\nAll checks passed.\n")
