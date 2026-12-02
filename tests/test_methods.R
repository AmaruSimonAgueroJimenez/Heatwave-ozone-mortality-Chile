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

# ---- 21. Maps: polygons of the region, abbreviations, reference thresholds ----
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

cat("\nAll checks passed.\n")
