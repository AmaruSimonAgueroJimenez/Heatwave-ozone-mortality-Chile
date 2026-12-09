# 22_mortality_description.R
# Checks of the death records and description of the deaths in time and in
# space: completeness of the fields, cause coding, days with too few records,
# deaths per day, month and day of the week, the series of every cause group
# and of every chapter of the ICD-10, deaths by cause, age and sex in every
# municipality and year, rates per 100,000 inhabitants, and the maps of the
# municipalities for every cause, group and measure.
#
# Inputs
#   inputs$deis_deaths   DEIS death records: the fields that Code/20 does not
#                        keep (chapter and name of the cause, external cause)
#                        and the deaths of the months outside the warm season
#   inputs$population    INE projections by municipality, year, sex and age
#   Data/Derived/deaths_clean.csv                        from Code/20
#   Output/Tables/series_daily_all_municipalities.csv    from Code/18, the
#                        exposure of the days with the most deaths
#   config/icd10_chapters.csv               chapters of the ICD-10
#   config/metropolitan_region.geojson      polygons of the maps
#   config/urban_sectors.geojson            urban sectors, the area a map can
#                                           be limited to (Code/09)
#   config/municipality_abbreviations.csv   labels of the maps
# Outputs, in Output/Tables
#   mortality_fields.csv              completeness of each field of the records
#   mortality_chapters.csv            deaths by ICD-10 chapter and year
#   mortality_quality_by_year.csv     records, exclusions and ill-defined causes by year
#   mortality_top_categories.csv      most frequent categories of each cause group
#   mortality_top_categories_by_year.csv   deaths of those categories by year
#   mortality_calendar.csv            deaths of every day of the study years,
#                                     the count expected, the days flagged and
#                                     the deaths of COVID-19 left out of the counts
#   mortality_deficit_days.csv        the flagged days of the warm season,
#                                     with the exposure of the day
#   mortality_deficit_profile.csv     which deaths the flagged days lack: by
#                                     kind of cause, place, age group and sex
#   mortality_busiest_days.csv        days with the most non-accidental deaths
#   mortality_series_daily.csv        deaths per day by cause group
#   mortality_daily_summary.csv       distribution of the deaths per day
#   mortality_series_monthly.csv      deaths per day by month and year
#   mortality_by_weekday.csv          deaths per day by day of the week
#   mortality_month_profile.csv       deaths per day of each month of the warm
#                                     season against those of the whole season
#   mortality_chapters_monthly.csv    deaths per day by chapter of the ICD-10,
#                                     month and year
#   mortality_by_age_sex.csv          deaths by cause group, age group and sex
#   mortality_age_distribution.csv    deaths by cause group, sex and year of age
#   mortality_by_place.csv            deaths by cause group and place of death
#   mortality_summary_full.csv        deaths by municipality, year, cause
#                                     group, age group and sex
#   mortality_rates_by_municipality.csv   crude and age-standardised rates
#   mortality_rates_by_year.csv           the same by year, 33 municipalities
#   mortality_rates_by_period.csv         the same by period of several years
#   mortality_chapters_rates_by_year.csv      the rates of every chapter of
#   mortality_chapters_rates_by_period.csv    the ICD-10, by year and by period
#   mortality_standard_population.csv the standard population by age band
#                                     and its weights
#   mortality_rates_by_age.csv        rates by age band and sex, 33
#                                     municipalities and 12 years together
#   mortality_maps_catalogue.csv      what each map of the municipalities shows
#   mortality_maps_values.csv         the value of every municipality on every map
#   deaths_codebook.csv               variables of the deaths dataset
# Outputs, in Output/Figures
#   maps_mortality.html               the pictures and the values of the maps,
#                                     which docs/deliverable_2_mortality.qmd includes
#
# The outcome of the study is non-accidental mortality (A00-R99): all causes
# except the external ones. The group "all_causes" is every death of the
# records except those coded as COVID-19: the non-accidental deaths and the
# external causes (injuries). It is described here next to the cause groups of
# the analysis plan, under the name all_causes_label of Code/02_plot_style.R,
# and is not an outcome of the models.
#
# COVID-19 (mortality_description: covid19_codes) is in no group. The checks of
# the file (fields, chapters, records by year) count its deaths; the calendar,
# the series, the tables, the rates and the maps are those of every other cause.

suppressPackageStartupMessages(library(sf))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
source(here::here("Code", "02_plot_style.R"))

rules <- get_param("mortality_description")
map_rules <- get_param("maps")
figure_rules <- get_param("figures")
study_years <- get_param("mortality", "years")
warm_months <- get_param("study", "warm_season_months")
cause_groups <- get_param("mortality", "cause_groups")
age_breaks <- unlist(get_param("mortality", "age_breaks"))
age_labels <- unlist(get_param("mortality", "age_labels"))
open_age <- get_param("population", "open_age")
rate_breaks <- unlist(get_param("population", "rate_age_breaks"))
rate_labels <- unlist(get_param("population", "rate_age_labels"))
band_years <- rules$standard_age_band_years
conf_level <- rules$conf_level
rate_per <- rules$rate_per
period_years <- rules$rate_period_years
n_years <- diff(study_years) + 1
covid_codes <- unlist(rules$covid19_codes)           # underlying causes, as the records write them
stopifnot(
  identical(rules$standard_population, "study"),     # the only standard written so far
  open_age %% band_years == 0, all(rate_breaks %% band_years == 0), rate_breaks[1] == 0,
  length(rate_breaks) == 2, length(rate_labels) == 2, rules$top_categories >= 1,
  all(names(cause_groups) %in% names(cause_labels)), !"all_causes" %in% names(cause_groups),
  period_years >= 1, n_years %% period_years == 0,   # the study years in whole periods
  length(covid_codes) >= 1, all(grepl("^[A-Z][0-9]{3}$", covid_codes)),
  # COVID-19 is outside every cause group of the plan
  !any(vapply(cause_groups, function(ranges) any(icd10_in_ranges(substr(covid_codes, 1, 3), unlist(ranges))),
              logical(1)))
)

municipalities <- study_municipalities()
setnames(municipalities, c("code", "name"), c("com", "municipality"))
setorder(municipalities, com)

# The cause groups that are described: every death except those of COVID-19,
# then the groups of the plan
causes <- c("all_causes", names(cause_groups))
codes_of <- function(group) {
  if (group == "all_causes") all_causes_codes(covid_codes) else icd10_ranges_text(cause_groups[[group]])
}
cause_names <- c(all_causes = all_causes_label, cause_labels[names(cause_groups)])
cause_table <- data.table(cause = causes, cause_name = unname(cause_names[causes]),
                          codes = vapply(causes, codes_of, ""))

# ---- 1. The records of the study ---------------------------------------------

year_column <- "AÑO"                              # year of death, as the file names it
needed <- c(year_column, "FECHA_DEF", "SEXO_NOMBRE", "EDAD_TIPO", "EDAD_CANT", "COD_COMUNA",
            "DIAG1", "CAPITULO_DIAG1", "CODIGO_CATEGORIA_DIAG1", "GLOSA_CATEGORIA_DIAG1",
            "DIAG2", "LUGAR_DEFUNCION")
# The file is in Latin-1: its column names and its text are turned into UTF-8,
# and the columns are taken by their position, so that no name with an
# accented letter is compared between two encodings
header <- enc2utf8(names(fread(input_path("deis_deaths"), sep = ";", encoding = "Latin-1", nrows = 0)))
if (!all(needed %in% header)) {
  stop("Columns missing from the DEIS file: ", paste(setdiff(needed, header), collapse = ", "),
       call. = FALSE)
}
positions <- sort(match(needed, header))
raw <- fread(input_path("deis_deaths"), sep = ";", encoding = "Latin-1", select = positions)
stopifnot(ncol(raw) == length(positions))
setnames(raw, header[positions])
setnames(raw, year_column, "year_recorded")
raw[, GLOSA_CATEGORIA_DIAG1 := enc2utf8(GLOSA_CATEGORIA_DIAG1)]
raw[, date := as.Date(FECHA_DEF)]
input_records <- nrow(raw)

empty <- function(x) is.na(x) | !nzchar(trimws(as.character(x)))
icd10_form <- function(x) !is.na(x) & grepl("^[A-Z][0-9]{2}[0-9X]$", x)

# Completeness of each field: among all the records of the input file, and
# among the records of the study (residents of the study municipalities who
# died in the warm seasons of the study years)
in_study <- !is.na(raw$date) & raw$COD_COMUNA %in% municipalities$com &
  year(raw$date) >= study_years[1] & year(raw$date) <= study_years[2]
in_season <- in_study & is_warm_season(raw$date, warm_months)
injury <- icd10_form(raw$DIAG1) & substr(raw$DIAG1, 1, 1) %in% c("S", "T")
field_checks <- list(
  list("FECHA_DEF", "Date of death", "No date", is.na(raw$date)),
  list(year_column, "Year of death", "Not the year of the date of death",
       is.na(raw$year_recorded) | is.na(raw$date) | raw$year_recorded != year(raw$date)),
  list("COD_COMUNA", "Municipality of residence (code)", "No code", is.na(raw$COD_COMUNA)),
  list("SEXO_NOMBRE", "Sex", "Neither male nor female",
       !raw$SEXO_NOMBRE %in% c("Hombre", "Mujer")),
  list("EDAD_TIPO", "Unit of the age (years, months, days, hours)", "No unit, or one that is not known",
       !raw$EDAD_TIPO %in% 1:4),
  list("EDAD_CANT", "Age, in that unit", "No age", is.na(raw$EDAD_CANT)),
  list("DIAG1", "Underlying cause (ICD-10)", "Not written as an ICD-10 code", !icd10_form(raw$DIAG1)),
  list("DIAG2", "External cause, for injuries (ICD-10)",
       "An injury without external cause, or an external cause without injury",
       xor(injury, !empty(raw$DIAG2))),
  list("LUGAR_DEFUNCION", "Place of death", "No place", empty(raw$LUGAR_DEFUNCION))
)
fields <- rbindlist(lapply(field_checks, function(check) {
  data.table(field = check[[1]], content = check[[2]], counted = check[[3]],
             input_records = sum(check[[4]]), study_records = sum(check[[4]] & in_season))
}))
fwrite(fields, file.path(dir_tables, "mortality_fields.csv"))

# From here on: the residents of the study municipalities who died in the
# study years. `records` holds every month; `season` only the warm seasons,
# which are the records that Code/20 keeps.
records <- raw[in_study]
rm(raw)
stopifnot(all(icd10_form(records$DIAG1)))
records[, icd3 := substr(DIAG1, 1, 3)]
for (group in names(cause_groups)) {
  records[, (group) := icd10_in_ranges(icd3, unlist(cause_groups[[group]]))]
}
records[, warm_season := is_warm_season(date, warm_months)]
season <- records[warm_season == TRUE]

deaths <- fread(derived_path("deaths_clean.csv"), encoding = "UTF-8")
deaths[, date := as.Date(date)]
# The two readings of the records give the same deaths
stopifnot(
  nrow(deaths) == nrow(season), setequal(deaths$com, municipalities$com),
  all(vapply(names(cause_groups), function(group) sum(deaths[[group]]) == sum(season[[group]]),
             logical(1))),
  identical(deaths[, .N, keyby = .(date, com)]$N, season[, .N, keyby = .(date, COD_COMUNA)]$N)
)
calendar <- data.table(date = seq(as.Date(sprintf("%d-01-01", study_years[1])),
                                  as.Date(sprintf("%d-12-31", study_years[2])), by = "day"))
calendar[, warm_season := is_warm_season(date, warm_months)]
season_days <- calendar[warm_season == TRUE, date]

# ---- 2. Cause coding ---------------------------------------------------------

# Chapters of the ICD-10: every death belongs to the chapter the record names
chapters <- fread(here::here(rules$icd10_chapters_file), encoding = "UTF-8")
stopifnot(identical(names(chapters), c("chapter", "codes", "title")), !anyNA(chapters),
          !anyDuplicated(chapters$codes), all(season$CAPITULO_DIAG1 %in% chapters$codes))
for (range in unique(season$CAPITULO_DIAG1)) {
  stopifnot(all(icd10_in_ranges(season[CAPITULO_DIAG1 == range, icd3], range)))
}
by_chapter <- season[, .(deaths = .N), keyby = .(codes = CAPITULO_DIAG1, year = year(date))]
by_chapter <- merge(chapters, by_chapter, by = "codes", sort = FALSE)
by_chapter[, non_accidental := icd10_in_ranges(substr(codes, 1, 3), unlist(cause_groups$non_accidental)) &
             icd10_in_ranges(substr(codes, 5, 7), unlist(cause_groups$non_accidental))]
by_chapter <- by_chapter[order(match(codes, chapters$codes), year),
                         .(chapter, codes, title, non_accidental, year, deaths)]
stopifnot(sum(by_chapter[non_accidental == TRUE, deaths]) == sum(season$non_accidental),
          sum(by_chapter$deaths) == nrow(season))
fwrite(by_chapter, file.path(dir_tables, "mortality_chapters.csv"))

# The chapter of each death of the clean dataset, from its category: every
# category lies in one chapter, and each chapter has the same deaths on each
# day as in the records
in_chapter <- vapply(chapters$codes, function(range) icd10_in_ranges(deaths$icd3, range),
                     logical(nrow(deaths)))
stopifnot(all(rowSums(in_chapter) == 1))
chapter_of_death <- chapters$codes[max.col(in_chapter, ties.method = "first")]   # one per row of `deaths`
rm(in_chapter)
chapter_days_clean <- data.table(codes = chapter_of_death, date = deaths$date)[, .N, keyby = .(codes, date)]
chapter_days_records <- season[, .N, keyby = .(codes = CAPITULO_DIAG1, date)]
# (dates are compared by value: how a date is stored depends on the version of data.table)
stopifnot(nrow(chapter_days_clean) == nrow(chapter_days_records),
          all(chapter_days_clean$codes == chapter_days_records$codes),
          all(chapter_days_clean$date == chapter_days_records$date),
          all(chapter_days_clean$N == chapter_days_records$N))
# By year: the records, what falls outside non-accidental mortality, and the
# ill-defined causes among the non-accidental deaths
season[, ill_defined := icd10_in_ranges(icd3, unlist(rules$ill_defined_causes))]
stopifnot(all(season[ill_defined == TRUE, non_accidental]))
letter <- substr(season$icd3, 1, 1)
season[, outside := fcase(non_accidental, "none", letter %in% c("S", "T"), "injuries",
                          letter == "U", "special_codes", default = "other")]
stopifnot(!"other" %in% season$outside)
quality_by_year <- season[, .(
  records = .N, injuries = sum(outside == "injuries"), special_codes = sum(outside == "special_codes"),
  non_accidental = sum(non_accidental), ill_defined = sum(ill_defined),
  ill_defined_pct = 100 * sum(ill_defined) / sum(non_accidental)
), keyby = .(year = year(date))]
fwrite(quality_by_year, file.path(dir_tables, "mortality_quality_by_year.csv"))

# COVID-19 is in no group that is described: the outcome leaves it out, and so
# does the group of all the causes. Every code for special purposes of the
# records is one of covid_codes, so the deaths set aside here are the ones
# counted above as special codes. From here on `records`, `season` and
# `deaths` are the deaths from every other cause, and `chapter_series` their
# chapters.
is_covid <- function(code4) code4 %in% covid_codes
stopifnot(
  all(is_covid(records$DIAG1) == (substr(records$icd3, 1, 1) == "U")),
  identical(is_covid(season$DIAG1), season$outside == "special_codes"),
  identical(is_covid(deaths$icd10), substr(deaths$icd3, 1, 1) == "U"),
  sum(is_covid(deaths$icd10)) == sum(quality_by_year$special_codes)
)
dataset <- deaths                                  # every death of Code/20, for the codebook
covid_deaths <- sum(is_covid(deaths$icd10))
covid_by_day <- records[is_covid(DIAG1), .(covid19 = .N), by = date]     # every month of the study years
chapter_of_death <- chapter_of_death[!is_covid(deaths$icd10)]
records <- records[!is_covid(DIAG1)]
season <- season[!is_covid(DIAG1)]
deaths <- deaths[!is_covid(icd10)]
records[, all_causes := TRUE]
season[, all_causes := TRUE]
deaths[, all_causes := TRUE]
chapter_series <- chapters$codes[chapters$codes %in% chapter_of_death]
stopifnot(
  nrow(deaths) == nrow(season), length(chapter_of_death) == nrow(deaths),
  nrow(deaths) == nrow(dataset) - covid_deaths,
  # what is left is the outcome and the external causes
  all(season$outside %in% c("none", "injuries")),
  # no chapter of the series holds a code of COVID-19
  !any(vapply(chapter_series, function(range) any(icd10_in_ranges(substr(covid_codes, 1, 3), range)),
              logical(1)))
)

# The most frequent three-character categories of each cause group, with the
# name the records give them (in Spanish, as in the file)
# (the file writes the category of a few records in lower case)
stopifnot(identical(toupper(season$CODIGO_CATEGORIA_DIAG1), season$icd3))
category_names <- unique(season[, .(category = icd3, name = GLOSA_CATEGORIA_DIAG1)])
stopifnot(!anyDuplicated(category_names$category), !anyNA(category_names$name))
top_categories <- rbindlist(lapply(causes, function(cause) {
  counts <- season[get(cause) == TRUE, .(deaths = .N), by = .(category = icd3)]
  counts <- counts[order(-deaths, category)]
  counts[, `:=`(rank = seq_len(.N), categories = .N, share_pct = 100 * deaths / sum(deaths))]
  cbind(cause = cause, counts[rank <= rules$top_categories])
}))
top_categories <- merge(top_categories, category_names, by = "category", sort = FALSE)
top_categories <- top_categories[order(match(cause, causes), rank),
                                 .(cause, rank, category, name_in_the_records = name, deaths,
                                   share_pct, categories)]
fwrite(top_categories, file.path(dir_tables, "mortality_top_categories.csv"))

# The deaths of those categories in each calendar year, zero included: what
# moves the series of each cause group
category_years <- CJ(category = unique(top_categories$category), year = study_years[1]:study_years[2])
category_years <- merge(category_years,
                        season[, .(deaths = .N), by = .(category = icd3, year = year(date))],
                        by = c("category", "year"), all.x = TRUE)
category_years[is.na(deaths), deaths := 0L]
top_by_year <- merge(top_categories[, .(cause, rank, category)], category_years, by = "category",
                     allow.cartesian = TRUE)
top_by_year <- top_by_year[order(match(cause, causes), rank, year), .(cause, rank, category, year, deaths)]
# A category belongs whole to a cause group: its years add up to its deaths in the group
stopifnot(nrow(top_by_year) == nrow(top_categories) * n_years,
          identical(top_by_year[, .(deaths = sum(deaths)), by = .(cause, rank)]$deaths, top_categories$deaths))
fwrite(top_by_year, file.path(dir_tables, "mortality_top_categories_by_year.csv"))

# ---- 3. Calendar: days with too few records ----------------------------------

# Every day of the study years, in the warm season or not. The days are
# compared on the deaths of the group of all the causes, which is the largest
# count: every death except those of COVID-19, left out here as everywhere else.
daily_all <- merge(calendar,
                   records[, .(all_causes = sum(all_causes), non_accidental = sum(non_accidental)), by = date],
                   by = "date", all.x = TRUE)
stopifnot(!anyNA(daily_all$all_causes))                # no day of the study years without a death
checked <- flag_deficit_days(daily_all$all_causes, rules$calendar_window_days, rules$calendar_level)
checked_non_accidental <- flag_deficit_days(daily_all$non_accidental, rules$calendar_window_days,
                                            rules$calendar_level)
calendar_table <- cbind(
  daily_all,
  checked[, .(expected, ratio, p_low, deficit)],
  checked_non_accidental[, .(non_accidental_expected = expected, non_accidental_ratio = ratio)]
)
# Last column: the deaths of COVID-19 of the day, which the counts above leave out
calendar_table <- merge(calendar_table, covid_by_day, by = "date", all.x = TRUE)
calendar_table[is.na(covid19), covid19 := 0L]
stopifnot(nrow(calendar_table) == nrow(calendar), sum(calendar_table$covid19) == sum(covid_by_day$covid19),
          calendar_table[warm_season == TRUE, sum(covid19)] == covid_deaths)
fwrite(calendar_table, file.path(dir_tables, "mortality_calendar.csv"))

# Which deaths the flagged days of the warm season lack. The deaths of the
# flagged days are compared with those of the days around them: the other
# warm-season days of their windows that are not flagged. For each group of
# deaths, the count of the flagged days is set against the count expected
# there (deaths per day on the days around, times the number of flagged
# days), with the exact Poisson interval of the count; the expected count is
# taken as known. Deaths without the attribute (sex, age) are not listed.
half_window <- (rules$calendar_window_days - 1) / 2
flagged_days <- calendar_table[deficit == TRUE & warm_season == TRUE, date]
near <- unique(rep(as.integer(flagged_days), each = 2 * half_window + 1) + (-half_window:half_window))
around_days <- calendar_table[as.integer(date) %in% near & deficit == FALSE & warm_season == TRUE, date]
near_deaths <- deaths[date %in% c(flagged_days, around_days)]
near_deaths[, on_flagged_day := date %in% flagged_days]
near_deaths[, everything := "all"]
near_letter <- substr(near_deaths$icd3, 1, 1)
kinds_of_cause <- c("Non-accidental causes (A00-R99)", "Injuries (S00-T98)")
near_deaths[, kind_of_cause := fcase(non_accidental, kinds_of_cause[1],
                                     near_letter %in% c("S", "T"), kinds_of_cause[2])]
stopifnot(!anyNA(near_deaths$kind_of_cause), length(flagged_days) == 0 || length(around_days) > 0)
# One row per value of an attribute among `rows`; a value without deaths on
# the days around has no expected count and is left out when the flagged days
# have none either
profile_of <- function(rows, deaths_considered, attribute, attribute_name, values) {
  rbindlist(lapply(values, function(value) {
    chosen <- rows[get(attribute) == value & !is.na(get(attribute))]
    on_flagged <- chosen[on_flagged_day == TRUE, .N]
    around <- chosen[on_flagged_day == FALSE, .N]
    if (around == 0) {
      stopifnot(on_flagged == 0)
      return(NULL)
    }
    expected <- around / length(around_days) * length(flagged_days)
    relative <- 100 * poisson_rate(on_flagged, expected, conf_level)
    data.table(deaths_considered = deaths_considered, attribute = attribute_name, value = value,
               deaths_flagged_days = on_flagged, per_day_flagged = on_flagged / length(flagged_days),
               per_day_around = around / length(around_days), pct_of_around = relative[["rate"]],
               pct_lower = relative[["lower"]], pct_upper = relative[["upper"]])
  }))
}
empty_profile <- data.table(deaths_considered = character(), attribute = character(), value = character(),
                            deaths_flagged_days = integer(), per_day_flagged = numeric(),
                            per_day_around = numeric(), pct_of_around = numeric(),
                            pct_lower = numeric(), pct_upper = numeric())
deficit_profile <- if (length(flagged_days) == 0) empty_profile else {
  near_non_accidental <- near_deaths[non_accidental == TRUE]
  rbind(
    profile_of(near_deaths, "All deaths", "everything", "All", "all"),
    profile_of(near_deaths, "All deaths", "kind_of_cause", "Kind of cause", kinds_of_cause),
    profile_of(near_non_accidental, "Non-accidental deaths", "place", "Place of death",
               c("home", "hospital or clinic", "other")),
    profile_of(near_non_accidental, "Non-accidental deaths", "age_group", "Age group", age_labels),
    profile_of(near_non_accidental, "Non-accidental deaths", "sex", "Sex", c("female", "male"))
  )
}
deficit_profile[, `:=`(flagged_days = length(flagged_days), days_around = length(around_days))]
# The profile counts the deaths of the calendar: every death of the flagged
# days once, and each kind of cause adds up to them
flagged_counts <- calendar_table[deficit == TRUE & warm_season == TRUE,
                                 .(all_causes = sum(all_causes), non_accidental = sum(non_accidental))]
stopifnot(
  length(flagged_days) == 0 ||
    (deficit_profile[attribute == "All", deaths_flagged_days] == flagged_counts$all_causes &&
       deficit_profile[attribute == "Kind of cause", sum(deaths_flagged_days)] == flagged_counts$all_causes &&
       deficit_profile[value == kinds_of_cause[1], deaths_flagged_days] == flagged_counts$non_accidental &&
       deficit_profile[attribute == "Place of death", sum(deaths_flagged_days)] == flagged_counts$non_accidental)
)
fwrite(deficit_profile, file.path(dir_tables, "mortality_deficit_profile.csv"))

# Days of the warm season with the exposure of the 33 municipalities that day:
# the flagged days, and the days with the most non-accidental deaths
exposure_daily <- fread(file.path(dir_tables, "series_daily_all_municipalities.csv"), encoding = "UTF-8")
exposure_daily[, date := as.Date(date)]
stopifnot(setequal(exposure_daily$date, season_days))
day_names <- c("Sunday", "Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday")
with_exposure <- function(days) {
  described <- merge(
    days[, .(date, weekday = day_names[wday(date)], all_causes, expected, ratio, non_accidental,
             non_accidental_expected, non_accidental_ratio)],
    exposure_daily[, .(date, tmax_mean, tmax_highest, municipalities_with_heatwave = with_heatwave,
                       o3_mean, municipalities_with_high_ozone = with_high_ozone)],
    by = "date"
  )
  stopifnot(nrow(described) == nrow(days))
  described
}
fwrite(with_exposure(calendar_table[deficit == TRUE & warm_season == TRUE]),
       file.path(dir_tables, "mortality_deficit_days.csv"))
busiest <- calendar_table[warm_season == TRUE][order(-non_accidental, date)][seq_len(rules$busiest_days_listed)]
busiest <- with_exposure(busiest)[order(-non_accidental, date)]
fwrite(busiest, file.path(dir_tables, "mortality_busiest_days.csv"))

# ---- 4. Deaths per day, month and day of the week ----------------------------

daily <- merge(data.table(date = season_days),
               deaths[, lapply(.SD, sum), by = date, .SDcols = causes], by = "date", all.x = TRUE)
stopifnot(!anyNA(daily), nrow(daily) == length(season_days))
daily[, `:=`(year = year(date), month = month(date), weekday = day_names[wday(date)])]
# Warm season of each day: November and December belong to the season that
# ends in March of the next year
daily[, season := sprintf("%d/%02d", year - as.integer(month <= 3),
                          (year - as.integer(month <= 3) + 1L) %% 100L)]
setcolorder(daily, c("date", "year", "month", "weekday", "season"))
fwrite(daily, file.path(dir_tables, "mortality_series_daily.csv"))

daily_long <- melt(daily, id.vars = c("date", "year", "month", "weekday"), measure.vars = causes,
                   variable.name = "cause", value.name = "deaths", variable.factor = FALSE)
daily_summary <- daily_long[, .(
  deaths = sum(deaths), days = .N, mean = mean(deaths), sd = sd(deaths), min = min(deaths),
  p25 = quantile(deaths, 0.25, names = FALSE), median = median(deaths),
  p75 = quantile(deaths, 0.75, names = FALSE), max = max(deaths),
  days_without_deaths = sum(deaths == 0), variance_to_mean = var(deaths) / mean(deaths)
), by = cause][match(causes, cause)]
fwrite(daily_summary, file.path(dir_tables, "mortality_daily_summary.csv"))

monthly <- daily_long[, .(days = .N, deaths = sum(deaths), per_day = mean(deaths)),
                      keyby = .(cause, year, month)]
monthly <- monthly[order(match(cause, causes), year, month)]
fwrite(monthly, file.path(dir_tables, "mortality_series_monthly.csv"))

by_weekday <- daily_long[, .(days = .N, deaths = sum(deaths), per_day = mean(deaths)),
                         by = .(cause, weekday)]
by_weekday <- by_weekday[order(match(cause, causes), match(weekday, c(day_names[-1], day_names[1])))]
fwrite(by_weekday, file.path(dir_tables, "mortality_by_weekday.csv"))

# Profile within the warm season, the study years together: the deaths per
# day of each month against the deaths per day of the whole warm season, as
# an index (100: as many deaths per day as in the whole season). Given the
# deaths of the cause group in the whole period, those that fall in a month
# follow a binomial distribution when the daily counts are Poisson counts:
# the interval of the index is the exact interval of the share of the deaths
# that falls in the month, divided by the share of the days.
month_profile <- monthly[, .(days = sum(days), deaths = sum(deaths)), by = .(cause, month)]
month_profile[, `:=`(per_day = deaths / days, deaths_season = sum(deaths), days_share = days / sum(days)),
              by = cause]
stopifnot(all(month_profile$deaths_season > 0), !anyDuplicated(month_profile[, .(cause, month)]))
month_profile[, c("share", "share_lower", "share_upper") :=
                as.list(exact_share(deaths, deaths_season, conf_level)), by = .(cause, month)]
month_profile[, `:=`(index = 100 * share / days_share, index_lower = 100 * share_lower / days_share,
                     index_upper = 100 * share_upper / days_share)]
month_profile <- month_profile[order(match(cause, causes), match(month, warm_months)),
                               .(cause, month, days, deaths, per_day, index, index_lower, index_upper)]
# The index of the months, weighted by their days, is 100 in every cause group
stopifnot(
  nrow(month_profile) == length(causes) * length(warm_months),
  isTRUE(all.equal(month_profile[, .(mean_index = sum(days * index) / sum(days)), by = cause]$mean_index,
                   rep(100, length(causes)))),
  all(month_profile$index_lower <= month_profile$index), all(month_profile$index <= month_profile$index_upper)
)
fwrite(month_profile, file.path(dir_tables, "mortality_month_profile.csv"))

# The series by chapter of the ICD-10: the deaths of every chapter in every
# month of the warm seasons, zero included
month_days <- daily[, .(days = .N), by = .(year, month)]
chapters_monthly <- month_days[, .(codes = chapter_series), by = .(year, month, days)]
chapters_monthly <- merge(chapters_monthly,
                          season[, .(deaths = .N), by = .(codes = CAPITULO_DIAG1, year = year(date),
                                                          month = month(date))],
                          by = c("codes", "year", "month"), all.x = TRUE)
chapters_monthly[is.na(deaths), deaths := 0L]
chapters_monthly[, per_day := deaths / days]
chapters_monthly <- merge(chapters, chapters_monthly, by = "codes", sort = FALSE)
chapters_monthly <- chapters_monthly[order(match(codes, chapters$codes), year, month),
                                     .(chapter, codes, title, year, month, days, deaths, per_day)]
# Every death described is in the table, and the months of a year add up to
# the table by chapter and year, which also holds the chapter of COVID-19
chapters_yearly <- merge(chapters_monthly[, .(deaths = sum(deaths)), by = .(codes, year)][deaths > 0],
                         by_chapter[, .(codes, year, deaths_by_year = deaths)], by = c("codes", "year"))
stopifnot(
  nrow(chapters_monthly) == length(chapter_series) * nrow(month_days),
  sum(chapters_monthly$deaths) == nrow(season),
  nrow(chapters_yearly) == nrow(by_chapter[codes %in% chapter_series]),
  all(chapters_yearly$deaths == chapters_yearly$deaths_by_year),
  sum(by_chapter[!codes %in% chapter_series, deaths]) == covid_deaths
)
fwrite(chapters_monthly, file.path(dir_tables, "mortality_chapters_monthly.csv"))

# ---- 5. Cause, age and sex, in every municipality and year -------------------

# One row per death and cause group it belongs to
not_recorded <- "not recorded"
deaths[, age_label := fifelse(is.na(age_group), not_recorded, as.character(age_group))]
long <- melt(deaths[, c("id", "com", "year", "sex", "age_years", "age_label", "place", causes), with = FALSE],
             measure.vars = causes, variable.name = "cause", value.name = "in_group",
             variable.factor = FALSE)[in_group == TRUE]
long[, in_group := NULL]

by_age_sex <- long[, .(deaths = .N), by = .(cause, age_group = age_label, sex)]
by_age_sex <- by_age_sex[order(match(cause, causes), match(age_group, c(age_labels, not_recorded)),
                               match(sex, c("female", "male", "undetermined")))]
fwrite(by_age_sex, file.path(dir_tables, "mortality_by_age_sex.csv"))

age_distribution <- long[!is.na(age_years), .(deaths = .N), keyby = .(cause, sex, age_years)]
age_distribution <- age_distribution[order(match(cause, causes), sex, age_years)]
fwrite(age_distribution, file.path(dir_tables, "mortality_age_distribution.csv"))

by_place <- long[, .(deaths = .N), by = .(cause, place)]
by_place[, share_pct := 100 * deaths / sum(deaths), by = cause]
by_place <- by_place[order(match(cause, causes), match(place, c("home", "hospital or clinic", "other")))]
stopifnot(all(by_place$place %in% c("home", "hospital or clinic", "other")))
fwrite(by_place, file.path(dir_tables, "mortality_by_place.csv"))

# Every combination of municipality, year, cause group, age group and sex,
# with its deaths, zero included; the deaths without age or sex in rows of
# their own, only where there are any
grid <- CJ(com = municipalities$com, year = study_years[1]:study_years[2], cause = causes,
           age_group = age_labels, sex = c("female", "male"), sorted = FALSE)
counts <- long[, .(deaths = .N), by = .(com, year, cause, age_group = age_label, sex)]
summary_full <- merge(grid, counts, by = names(grid), all = TRUE)
summary_full[is.na(deaths), deaths := 0L]
summary_full <- merge(municipalities, summary_full, by = "com")
summary_full <- summary_full[order(com, year, match(cause, causes),
                                   match(age_group, c(age_labels, not_recorded)),
                                   match(sex, c("female", "male", "undetermined")))]
stopifnot(sum(summary_full$deaths) == nrow(long),
          summary_full[cause == "non_accidental", sum(deaths)] == sum(deaths$non_accidental))
fwrite(summary_full, file.path(dir_tables, "mortality_summary_full.csv"))

# ---- 6. Rates per 100,000 inhabitants ----------------------------------------

# Population by municipality, year, sex and age band. The last band is open.
population <- read_population(input_path("population"), municipalities$com, study_years, open_age)
band_of <- function(age) pmin(floor(age / band_years) * band_years, open_age)
population <- population[, .(population = sum(population)), keyby = .(com, year, sex, band = band_of(age))]
bands <- sort(unique(population$band))
standard <- population[, .(standard = sum(population)), keyby = band]     # the study population
stopifnot(identical(bands, seq(0, open_age, by = band_years)), !anyNA(long$age_years))
long[, band := band_of(age_years)]
# The study years in consecutive periods of period_years years: "2009-2011", ...
period_of <- function(year) {
  first <- study_years[1] + ((year - study_years[1]) %/% period_years) * period_years
  sprintf("%d-%d", first, first + period_years - 1)
}
population[, period := period_of(year)]
long[, period := period_of(year)]
# One row per death with its chapter of the ICD-10, as `long` has one row per
# death and cause group
chapter_rows <- data.table(year = deaths$year, period = period_of(deaths$year), sex = deaths$sex,
                           band = band_of(deaths$age_years), cause = chapter_of_death)
stopifnot(!anyNA(chapter_rows))

# The groups of people a rate is computed for: which deaths and which
# population each one takes
rate_groups <- list(
  all = list(name = "Both sexes, all ages", sexes = c("female", "male", "undetermined"), bands = bands),
  female = list(name = "Women", sexes = "female", bands = bands),
  male = list(name = "Men", sexes = "male", bands = bands),
  younger = list(name = sprintf("Ages %s", rate_labels[1]), sexes = c("female", "male", "undetermined"),
                 bands = bands[bands < rate_breaks[2]]),
  older = list(name = sprintf("Ages %s", sub("\\+$", " or more", rate_labels[2])),
               sexes = c("female", "male", "undetermined"), bands = bands[bands >= rate_breaks[2]])
)
group_table <- data.table(group = names(rate_groups),
                          group_name = vapply(rate_groups, `[[`, "", "name"))

# Rates of every series of deaths for one set of areas and periods. `by`
# names the columns that define the unit: the municipality, the year, the
# period, or none for the 33 municipalities and the 12 years together.
#   died_rows: one row per death and series it belongs to, in the column
#              `cause`: `long` for the cause groups, `chapter_rows` for the
#              chapters of the ICD-10
#   series: the series, in their order
rates_by <- function(by, died_rows, series) {
  stopifnot(all(died_rows$cause %in% series))
  rbindlist(lapply(names(rate_groups), function(group_id) {
    rule <- rate_groups[[group_id]]
    people <- population[sex %in% rule$sexes & band %in% rule$bands,
                         .(population = sum(population)), by = c(by, "band")]
    died <- died_rows[sex %in% rule$sexes & band %in% rule$bands, .(deaths = .N), by = c(by, "cause", "band")]
    # Every series in every unit and age band, with zero deaths where none
    cells <- people[rep(seq_len(nrow(people)), each = length(series))]
    cells[, cause := rep(series, times = nrow(people))]
    cells <- merge(cells, died, by = c(by, "cause", "band"), all.x = TRUE)
    cells[is.na(deaths), deaths := 0L]
    cells <- merge(cells, standard, by = "band")
    setorderv(cells, c(by, "cause", "band"))
    stopifnot(sum(cells$deaths) == sum(died$deaths),
              all(cells[, .N, by = c(by, "cause")]$N == length(rule$bands)))
    out <- cells[, {
      crude <- rate_per * poisson_rate(sum(deaths), sum(population), conf_level)
      adjusted <- rate_per * standardised_rate(deaths, population, standard, conf_level)
      .(deaths = sum(deaths), person_years = sum(population),
        crude_rate = crude[["rate"]], crude_lower = crude[["lower"]], crude_upper = crude[["upper"]],
        standardised_rate = adjusted[["rate"]], standardised_lower = adjusted[["lower"]],
        standardised_upper = adjusted[["upper"]])
    }, by = c(by, "cause")]
    cbind(group = group_id, out)
  }))
}

rates_municipality <- rbind(
  merge(rates_by("com", long, causes), municipalities, by = "com"),
  cbind(com = NA_integer_, municipality = "The 33 municipalities", rates_by(character(0), long, causes)),
  use.names = TRUE
)
rates_municipality[, deaths_per_year := deaths / n_years]
setcolorder(rates_municipality, c("cause", "group", "com", "municipality", "deaths", "deaths_per_year",
                                  "person_years"))
rates_municipality <- rates_municipality[order(match(cause, causes), match(group, names(rate_groups)),
                                               is.na(com), com)]
# With the study population as the standard, the standardised rate of the 33
# municipalities together is their crude rate
together <- rates_municipality[is.na(com) & group == "all"]
stopifnot(isTRUE(all.equal(together$crude_rate, together$standardised_rate)),
          together[cause == "non_accidental", deaths] == sum(deaths$non_accidental))
fwrite(rates_municipality, file.path(dir_tables, "mortality_rates_by_municipality.csv"))

rates_year <- rates_by("year", long, causes)
rates_year <- rates_year[order(match(cause, causes), match(group, names(rate_groups)), year)]
setcolorder(rates_year, c("cause", "group", "year", "deaths", "person_years"))
fwrite(rates_year, file.path(dir_tables, "mortality_rates_by_year.csv"))

# The same by period of period_years years: the deaths and the population of
# the years of the period, added
rates_period <- rates_by("period", long, causes)
rates_period <- rates_period[order(match(cause, causes), match(group, names(rate_groups)), period)]
setcolorder(rates_period, c("cause", "group", "period", "deaths", "person_years"))
# The periods hold the deaths and the person-years of their years
years_in_periods <- rates_year[, .(deaths = sum(deaths), person_years = sum(person_years)),
                               by = .(cause, group, period = period_of(year))]
stopifnot(
  nrow(rates_period) == length(causes) * length(rate_groups) * n_years / period_years,
  nrow(years_in_periods) == nrow(rates_period),
  all(rates_period$cause == years_in_periods$cause), all(rates_period$group == years_in_periods$group),
  all(rates_period$period == years_in_periods$period),
  all(rates_period$deaths == years_in_periods$deaths),
  all(rates_period$person_years == years_in_periods$person_years)
)
fwrite(rates_period, file.path(dir_tables, "mortality_rates_by_period.csv"))

# The rates of every chapter of the ICD-10, by year and by period, for the
# same groups of people
name_chapters <- function(rates, unit) {
  setnames(rates, "cause", "codes")
  rates <- merge(chapters, rates, by = "codes", sort = FALSE)
  rates <- rates[order(match(codes, chapters$codes), match(group, names(rate_groups)), get(unit))]
  setcolorder(rates, c("chapter", "codes", "title", "group", unit, "deaths", "person_years"))
  rates
}
chapter_rates_year <- name_chapters(rates_by("year", chapter_rows, chapter_series), "year")
chapter_rates_period <- name_chapters(rates_by("period", chapter_rows, chapter_series), "period")
# The chapters add up to every death described: their deaths and, because a
# rate is a sum over the deaths, their crude and their standardised rates add
# up to those of the group of all the causes
added <- chapter_rates_year[, .(deaths = sum(deaths), crude_rate = sum(crude_rate),
                                standardised_rate = sum(standardised_rate)), by = .(group, year)]
added <- merge(added, rates_year[cause == "all_causes", .(group, year, deaths_all = deaths,
                                                          crude_all = crude_rate,
                                                          standardised_all = standardised_rate)],
               by = c("group", "year"))
stopifnot(
  nrow(chapter_rates_year) == length(chapter_series) * length(rate_groups) * n_years,
  nrow(chapter_rates_period) == length(chapter_series) * length(rate_groups) * n_years / period_years,
  nrow(added) == length(rate_groups) * n_years, all(added$deaths == added$deaths_all),
  isTRUE(all.equal(added$crude_rate, added$crude_all)),
  isTRUE(all.equal(added$standardised_rate, added$standardised_all)),
  chapter_rates_period[group == "all", sum(deaths)] == nrow(deaths)
)
fwrite(chapter_rates_year, file.path(dir_tables, "mortality_chapters_rates_by_year.csv"))
fwrite(chapter_rates_period, file.path(dir_tables, "mortality_chapters_rates_by_period.csv"))

# What the standardised rates are built from: the standard population by age
# band with its weights, and the rates by age band of the 33 municipalities
# together over the study years, for both sexes, women and men, with the
# exact Poisson interval.
band_label <- function(band) {
  ifelse(band == open_age, sprintf("%d+", open_age), sprintf("%d-%d", band, band + band_years - 1))
}
standard_table <- standard[, .(age_band = band_label(band), from_age = band, person_years = standard,
                               weight = standard / sum(standard))]
stopifnot(isTRUE(all.equal(sum(standard_table$weight), 1)),
          sum(standard_table$person_years) == together[cause == "non_accidental", person_years])
fwrite(standard_table, file.path(dir_tables, "mortality_standard_population.csv"))

age_rate_groups <- c("all", "female", "male")
rates_age <- rbindlist(lapply(age_rate_groups, function(group_id) {
  rule <- rate_groups[[group_id]]
  people <- population[sex %in% rule$sexes, .(person_years = sum(population)), keyby = band]
  died <- long[sex %in% rule$sexes, .(deaths = .N), by = .(cause, band)]
  cells <- CJ(cause = causes, band = bands, sorted = FALSE)
  cells <- merge(cells, people, by = "band", sort = FALSE)
  cells <- merge(cells, died, by = c("cause", "band"), all.x = TRUE, sort = FALSE)
  cells[is.na(deaths), deaths := 0L]
  stopifnot(nrow(cells) == length(causes) * length(bands), sum(cells$deaths) == sum(died$deaths))
  cells[, c("rate", "lower", "upper") := as.list(rate_per * poisson_rate(deaths, person_years, conf_level)),
        by = .(cause, band)]
  cells[, .(cause, group = group_id, age_band = band_label(band), from_age = band, deaths, person_years,
            rate, lower, upper)]
}))
rates_age <- rates_age[order(match(cause, causes), match(group, age_rate_groups), from_age)]
# The rates by age, weighted by the standard population, give back the rate
# of the 33 municipalities together, for every cause group
weighted_back <- merge(rates_age[group == "all"], standard_table[, .(from_age, weight)], by = "from_age")[
  , .(rate = sum(weight * rate), deaths = sum(deaths)), by = cause]
weighted_back <- merge(weighted_back, together[, .(cause, crude_rate, deaths_together = deaths)], by = "cause")
stopifnot(nrow(weighted_back) == length(causes), all(weighted_back$deaths == weighted_back$deaths_together),
          isTRUE(all.equal(weighted_back$rate, weighted_back$crude_rate)))
fwrite(rates_age, file.path(dir_tables, "mortality_rates_by_age.csv"))

# ---- 7. Maps of the municipalities -------------------------------------------

# One map for each cause group, group of people and measure. The report shows
# them with docs/_maps.html, like the maps of the exposure of Code/19.
mapped <- read_map_municipalities(map_rules, get_param("interpolation", "crs_epsg"))
stopifnot(identical(mapped$municipalities$com, municipalities$com))
maps <- new_map_collection(municipalities$com)
# The deaths counted are those of the warm-season months only. The name, the
# title, the legend and the note of every map say so: a rate per inhabitants
# and year would otherwise read as an annual rate.
period_text <- sprintf("Warm-season months (%s) of %d to %d", warm_season_span(warm_months),
                       study_years[1], study_years[2])
per_inhabitants <- sprintf("per %s inhabitants", format(rate_per, big.mark = ",", scientific = FALSE))
rate_title <- sprintf("Deaths in the warm-season months %s and year", per_inhabitants)
rate_unit <- sprintf("Warm-season deaths %s and year", per_inhabitants)
measures <- list(
  deaths = list(label = "Warm-season deaths per year", title = "Deaths in the warm-season months, per year",
                unit = "Warm-season deaths per year", column = "deaths_per_year", hue = "blue", note = ""),
  crude = list(label = "Warm-season rate", title = rate_title, unit = rate_unit, column = "crude_rate",
               hue = "orange", note = "Crude rate, not an annual rate. "),
  standardised = list(label = "Warm-season rate standardised by age",
                      title = paste0(rate_title, ", standardised by age"),
                      unit = rate_unit, column = "standardised_rate", hue = "orange",
                      note = "Not an annual rate. Standard: the population of the 33 municipalities. ")
)
for (cause_id in causes) for (group_id in names(rate_groups)) for (measure in names(measures)) {
  shown <- measures[[measure]]
  rows <- rates_municipality[!is.na(com) & cause == cause_id & group == group_id]
  stopifnot(nrow(rows) == nrow(municipalities))
  maps$add(
    paste(cause_id, group_id, measure, sep = "__"), "mortality",
    paste(cause_id, group_id, measure, sep = "|"), shown$title,
    c(sprintf("%s (%s). %s", cause_names[[cause_id]], codes_of(cause_id), rate_groups[[group_id]]$name),
      paste0(shown$note, period_text)),
    shown$unit, 1, shown$hue, rows[, .(com, value = get(shown$column))]
  )
}
tables <- classify_maps(maps$collected(), mapped$municipalities, map_rules$classes_of_single_values,
                        map_rules$classes_target, family_order = "mortality")
fwrite(tables$catalogue, file.path(dir_tables, "mortality_maps_catalogue.csv"))
fwrite(tables$values, file.path(dir_tables, "mortality_maps_values.csv"))

# One picture for each area a map can be limited to: the urban sectors and the
# whole municipalities (maps$areas of config/config.yml)
map_areas <- unlist(map_rules$areas)
pictures <- map_pictures(mapped$shapes, mapped$municipalities, figure_rules$width_double_mm,
                         map_rules$label_size_pt, map_areas)
n_maps <- write_map_explorer(
  file.path(dir_figures, "maps_mortality.html"), "mortality",
  dimensions = list(
    list(id = "cause", label = "Cause of death", options = map_options(cause_names[causes])),
    list(id = "group", label = "Sex and age",
         options = map_options(setNames(group_table$group_name, group_table$group))),
    list(id = "measure", label = "Shown",
         options = map_options(vapply(measures, `[[`, "", "label")))
  ),
  default = c("non_accidental", "all", "standardised"),
  tables, pictures, map_areas, map_rules$default_area, mapped$municipalities, figure_rules$png_dpi
)

# ---- 8. Codebook of the deaths dataset ---------------------------------------

# The dataset of Code/20 keeps every death, those of COVID-19 included
dataset_columns <- names(dataset)
stopifnot(!any(c("all_causes", "age_label") %in% dataset_columns))
codebook <- data.table(
  variable = dataset_columns,
  description = vapply(dataset_columns, describe_death_variable, "", cause_groups = cause_groups,
                       cause_names = cause_names, age_labels = age_labels),
  values = vapply(dataset_columns, function(name) describe_values(dataset[[name]]), ""),
  missing = vapply(dataset_columns, function(name) sum(is.na(dataset[[name]])), integer(1))
)
fwrite(codebook, file.path(dir_tables, "deaths_codebook.csv"))

message(sprintf(
  "%s deaths described and %s of COVID-19 set aside; %d of %s days flagged for too few records; %d maps in maps_mortality.html",
  format(nrow(deaths), big.mark = ","), format(covid_deaths, big.mark = ","), sum(calendar_table$deficit),
  format(nrow(calendar_table), big.mark = ","), n_maps
))
print(calendar_table[deficit == TRUE, .(date, all_causes, expected, ratio)])
