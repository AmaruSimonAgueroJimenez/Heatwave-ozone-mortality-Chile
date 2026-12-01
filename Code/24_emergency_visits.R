# 24_emergency_visits.R
# Annex of deliverable 2. Emergency visits of the public network (DEIS,
# "Atenciones de urgencia") in the establishments of the study municipalities
# during the warm seasons of the study years: checks of the records, the clean
# dataset and its description in time, by cause, age group, kind of
# establishment and municipality.
#
# Inputs
#   inputs$deis_emergency_dir    emergency visits by establishment, day, cause
#                                and age group, one file per public yearly
#                                file: the extract that Code/07 cuts from them
#   inputs$deis_establishments   DEIS catalogue of health establishments, with
#                                the municipality of each one
#   config/emergency_causes.csv  the causes that are read, with the name the
#                                source gives them
# Outputs, in Data/Derived
#   emergency_visits.csv              one row per establishment, day and cause
# Outputs, in Output/Tables
#   emergency_date_reading.csv        how the dates of each file are read, and
#                                     the rows whose week agrees with each reading
#   emergency_flow.csv                from the rows of the extract to the visits
#   emergency_checks.csv              checks of the records
#   emergency_consistency.csv         totals against the sum of their parts, by year
#   emergency_causes_in_source.csv    every cause of the files, read or not
#   emergency_establishments.csv      the establishments: place, kind, days reported
#   emergency_network_by_year.csv     establishments that report, by year and
#                                     kind, and days written with a count of zero
#   emergency_by_cause_year.csv       visits by cause, year and age group
#   emergency_by_age.csv              visits by cause and age group
#   emergency_by_kind.csv             visits by cause and kind of establishment
#   emergency_by_municipality_year.csv   visits by municipality of the
#                                     establishment, year and cause
#   emergency_series_daily.csv        visits per day by cause
#   emergency_daily_summary.csv       distribution of the visits per day
#   emergency_series_monthly.csv      visits per day by month and year
#   emergency_by_weekday.csv          visits per day by day of the week
#   emergency_month_profile.csv       visits per day of each month of the warm
#                                     season against those of the whole season
#   emergency_codebook.csv            variables of the emergency dataset
#
# The source counts visits, not people, by the establishment that gave the
# care: the municipality of a visit is that of the establishment, not that of
# the residence of the patient. The establishments are those of the public
# network. Emergency visits are not an outcome of the analysis plan.
#
# Two things of the source are dealt with here and counted in the checks. Some
# yearly files write the month before the day when the day is 12 or less
# (emergency: day_month_exchanged_files in config/config.yml): each file is
# read as the configuration says, and the script stops unless that reading
# gives every row the epidemiological week the row carries. And an
# establishment has its rows written, all zero, for the days on which it does
# not report: a day whose count of all the visits is zero is a day without a
# report, not a day without visits.

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

rules <- get_param("emergency")
study_years <- unlist(rules$years)
warm_months <- unlist(get_param("study", "warm_season_months"))
age_columns <- unlist(rules$age_columns)
age_labels <- unlist(rules$age_labels)
main_causes <- unlist(rules$main_causes)
panel_years <- seq(rules$panel_years[[1]], rules$panel_years[[2]])
file_years <- seq(rules$file_years[[1]], rules$file_years[[2]])
month_first_files <- unlist(rules$day_month_exchanged_files)
stopifnot(identical(study_years, unlist(get_param("study", "years"))),
          all(seq(study_years[1], study_years[2]) %in% file_years), all(month_first_files %in% file_years),
          length(age_columns) == length(age_labels), length(age_columns) > 0,
          all(panel_years %in% seq(study_years[1], study_years[2])),
          rules$panel_min_share > 0, rules$panel_min_share <= 1)
age_names <- paste0("age_", c("under_1", "1_4", "5_14", "15_64", "65_plus"))
stopifnot(length(age_names) == length(age_columns))

municipalities <- study_municipalities()
setnames(municipalities, c("code", "name"), c("com", "municipality"))
setorder(municipalities, com)

# The causes that are read. cardiopulmonary is added to them below.
causes <- fread(here::here(rules$causes_file), encoding = "UTF-8")
stopifnot(
  identical(names(causes), c("id", "key", "name", "codes", "name_in_source", "section", "part_of")),
  !anyDuplicated(causes$id), !anyDuplicated(causes$key), !anyNA(causes$name_in_source),
  all(causes[part_of != "", part_of] %in% causes$key),
  all(setdiff(main_causes, "cardiopulmonary") %in% causes$key), "cardiopulmonary" %in% main_causes
)
cardiopulmonary_parts <- c("respiratory", "circulatory")
cause_keys <- c(causes$key, "cardiopulmonary")
cause_names <- c(setNames(causes$name, causes$key), cardiopulmonary = "Respiratory and circulatory systems")

calendar <- data.table(date = seq(as.Date(sprintf("%d-01-01", study_years[1])),
                                  as.Date(sprintf("%d-12-31", study_years[2])), by = "day"))
calendar <- calendar[is_warm_season(date, warm_months)]
day_names <- c("Sunday", "Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday")
# Warm season of each day: November and December belong to the season that
# ends in March of the next year
season_of <- function(date) {
  first <- year(date) - as.integer(month(date) <= 3)
  sprintf("%d/%02d", first, (first + 1L) %% 100L)
}

# ---- 1. The records ----------------------------------------------------------

folder <- input_path("deis_emergency_dir")           # every file checked against the manifest
needed <- c("IdEstablecimiento", "NEstablecimiento", "IdCausa", "GlosaCausa", "Total", age_columns,
            "fecha", "semana", "GLOSATIPOESTABLECIMIENTO")
# One file of the extract, with its dates read as the configuration says for
# it: day/month/year, or month/day/year when the day is 12 or less. Every row
# carries its epidemiological week, which tells the two readings apart: the
# reading set for the file must give every row the week it carries.
read_file <- function(file_year) {
  file <- file.path(folder, sprintf(rules$file_pattern, file_year))
  header <- names(fread(file, sep = ";", encoding = "Latin-1", nrows = 0))
  if (!all(needed %in% header)) {
    stop("Columns missing from ", basename(file), ": ", paste(setdiff(needed, header), collapse = ", "),
         call. = FALSE)
  }
  rows <- fread(file, sep = ";", encoding = "Latin-1", select = needed,
                colClasses = list(character = c("IdEstablecimiento", "NEstablecimiento", "GlosaCausa", "fecha",
                                                "GLOSATIPOESTABLECIMIENTO")))
  stopifnot(nrow(rows) > 0, is.integer(rows$semana), !anyNA(rows$semana))
  month_first <- file_year %in% month_first_files
  written <- rows[, .(rows = .N), by = .(fecha, semana)]
  agree <- function(reading) written[epi_week(read_written_dates(fecha, reading)) == semana, sum(rows)]
  # The rows that tell the readings apart: day and month both 12 or less, and different
  both_valid <- written[as.integer(substr(fecha, 1, 2)) <= 12L & substr(fecha, 1, 2) != substr(fecha, 4, 5),
                        sum(rows)]
  if (agree(month_first) != nrow(rows)) {
    stop("The dates of ", basename(file), " do not give every row its epidemiological week when read ",
         if (month_first) "month/day" else "day/month",
         ": see emergency: day_month_exchanged_files in config/config.yml.", call. = FALSE)
  }
  days <- unique(rows$fecha)
  rows[, date := read_written_dates(days, month_first)[match(fecha, days)]]
  reading <- data.table(
    file = basename(file), rows = nrow(rows), first_day = min(rows$date), last_day = max(rows$date),
    rows_read_two_ways = both_valid,
    week_agrees_day_month_pct = 100 * agree(FALSE) / nrow(rows),
    week_agrees_month_day_pct = 100 * agree(TRUE) / nrow(rows),
    reading = if (month_first) "month/day when the day is 12 or less" else "day/month"
  )
  list(rows = rows[, !c("fecha", "semana")], reading = reading)
}
read <- lapply(file_years, read_file)
date_reading <- rbindlist(lapply(read, `[[`, "reading"))
fwrite(date_reading, file.path(dir_tables, "emergency_date_reading.csv"))
raw <- rbindlist(lapply(read, `[[`, "rows"))
rm(read)
setnames(raw, c("IdCausa", "Total", "GLOSATIPOESTABLECIMIENTO"), c("cause_id", "total", "kind"))
setnames(raw, age_columns, age_names)
extract_rows <- nrow(raw)

# The code of the establishment comes with spaces after it in some years
raw[, establishment := trimws(IdEstablecimiento)]
raw[, IdEstablecimiento := NULL]
count_columns <- c("total", age_names)
stopifnot(
  all(raw$date %in% calendar$date),                  # warm-season days of the study years
  all(vapply(count_columns, function(column) is.integer(raw[[column]]), logical(1))),
  !anyNA(raw[, ..count_columns]), !anyNA(raw$cause_id), all(raw$total >= 0)
)
# A count below zero is not a count: it is left empty, and the sums by age
# group go without it. The count of every age is never below zero.
below_zero <- 0L
for (column in age_names) {
  below_zero <- below_zero + raw[get(column) < 0, .N]
  raw[get(column) < 0, (column) := NA_integer_]
}

# ---- 2. The establishments of the study municipalities -----------------------

catalogue <- fread(input_path("deis_establishments"), sep = ";", encoding = "UTF-8", colClasses = "character")
catalogue_columns <- c("EstablecimientoCodigoAntiguo", "ComunaCodigo", "EstablecimientoGlosa",
                       "TipoEstablecimientoGlosa", "TipoPertenenciaEstabGlosa")
stopifnot(all(catalogue_columns %in% names(catalogue)))
catalogue <- catalogue[EstablecimientoCodigoAntiguo != "", ..catalogue_columns]
setnames(catalogue, c("establishment", "com", "name", "kind_in_catalogue", "belongs_to"))
stopifnot(!anyDuplicated(catalogue$establishment))

# The name each establishment has in its last record
in_extract <- raw[, .(rows = .N, name_in_records = enc2utf8(NEstablecimiento[which.max(date)])),
                  by = establishment]
establishments <- merge(in_extract, catalogue, by = "establishment", all.x = TRUE)
placed_by_hand <- rbindlist(lapply(rules$establishments_not_in_catalogue, as.data.table))
stopifnot(identical(sort(names(placed_by_hand)), c("code", "municipality")),
          !anyDuplicated(placed_by_hand$code), all(placed_by_hand$municipality %in% municipalities$com))
not_listed <- establishments[is.na(com), establishment]
if (!setequal(not_listed, placed_by_hand$code)) {
  stop("The establishments that the catalogue does not list are not those of ",
       "emergency: establishments_not_in_catalogue in config/config.yml. Not listed: ",
       paste(not_listed, collapse = ", "), call. = FALSE)
}
establishments[, in_catalogue := !is.na(com)]
establishments[placed_by_hand, on = .(establishment = code), com := as.character(i.municipality)]
establishments[in_catalogue == FALSE, name := name_in_records]
establishments[, com := as.integer(com)]
study_establishments <- merge(establishments[com %in% municipalities$com], municipalities, by = "com")
stopifnot(nrow(study_establishments) > 0, !anyNA(study_establishments$name))

records <- raw[establishment %in% study_establishments$establishment]
rm(raw)
study_rows <- nrow(records)

# A row written twice for the same establishment, day and cause counts once.
# The copies must carry the same counts.
setkey(records, establishment, date, cause_id)
written_twice <- unique(records[duplicated(records, by = key(records)), .(establishment, date, cause_id)])
copies <- records[written_twice, on = key(records)][
  , .(rows = .N, distinct = uniqueN(.SD)), by = .(establishment, date, cause_id), .SDcols = count_columns]
stopifnot(all(copies$rows > 1), all(copies$distinct == 1))
records <- unique(records, by = key(records))
repeated_rows <- study_rows - nrow(records)

# ---- 3. The causes -----------------------------------------------------------

# Names as the source writes them: some start with a hyphen and a space that
# is not always an ordinary space
plain_name <- function(x) trimws(gsub("^[^[:alnum:]]+", "", enc2utf8(x)))
in_source <- records[, .(rows = .N, visits = sum(total), first_day = min(date), last_day = max(date)),
                     keyby = .(cause_id, name_in_records = plain_name(GlosaCausa))]
stopifnot(!anyDuplicated(in_source$cause_id))          # one name per cause in every year
in_source <- merge(in_source, causes[, .(cause_id = id, cause = key, name, name_in_source)],
                   by = "cause_id", all.x = TRUE)
read_causes <- in_source[!is.na(cause)]
if (!setequal(read_causes$cause, causes$key) ||
    !all(read_causes$name_in_records == plain_name(read_causes$name_in_source))) {
  stop("The causes of the emergency files are not those of ", rules$causes_file,
       ": a cause is missing or carries another name.", call. = FALSE)
}
in_source[, read := !is.na(cause)]
fwrite(in_source[, .(cause_id, name_in_records, cause, name, read, rows, visits, first_day, last_day)],
       file.path(dir_tables, "emergency_causes_in_source.csv"))

records <- merge(records, causes[, .(cause_id = id, cause = key)], by = "cause_id")
records[, c("GlosaCausa", "NEstablecimiento", "cause_id") := NULL]
cause_rows <- nrow(records)

# The cardiopulmonary visits: respiratory and circulatory together, where an
# establishment and day has both
parts <- records[cause %in% cardiopulmonary_parts]
together <- parts[, c(list(parts = .N, kind = kind[1]), lapply(.SD, sum)),
                  by = .(establishment, date), .SDcols = count_columns]
stopifnot(all(together$parts == length(cardiopulmonary_parts)))
together[, `:=`(parts = NULL, cause = "cardiopulmonary")]
records <- rbind(records, together, use.names = TRUE)
setkey(records, establishment, date, cause)

# ---- 4. Checks of the records ------------------------------------------------

# A report of an establishment on a day is the row of all its visits, with at
# least one visit. An establishment has its rows written, all zero, for the
# days on which it does not report (the emergency units of primary care in
# the first months of 2009, before they start to report): a count of all the
# visits that is zero is a day without a report, and its rows are left out.
all_visits <- records[cause == "total", .(establishment, date, kind, total)]
stopifnot(!anyDuplicated(all_visits[, .(establishment, date)]))
with_rows <- unique(records[, .(establishment, date)])
without_total <- nrow(with_rows) - nrow(all_visits)
reports <- all_visits[total > 0]
without_report <- all_visits[total == 0, .(establishment, date)]
# No visit of any cause is lost with the rows of those days
visits_without_report <- records[without_report, on = .(establishment, date), sum(total)]
stopifnot(visits_without_report == 0)
records <- records[!without_report, on = .(establishment, date)]
report_rows <- records[cause != "cardiopulmonary", .N]

# (a row with an age group left empty counts among those that do not add up)
age_sum_differs <- records[, sum(is.na(rowSums(.SD)) | total != rowSums(.SD)), .SDcols = age_names]
# The causes that are described have every count in the rows they have. An
# establishment-day with a report can lack the row of a cause: that count is
# not known, and it adds nothing to the sums.
stopifnot(!anyNA(records[cause %in% main_causes, ..count_columns]))
lacking_main_cause <- records[cause %in% main_causes, .(causes = .N), by = .(establishment, date)][
  causes < length(main_causes), .N]

# Totals against the sum of their parts, in every establishment and day that
# has the total: the parts are the causes that config/emergency_causes.csv
# places under each total
wide <- dcast(records[cause != "cardiopulmonary"], establishment + date ~ cause, value.var = "total")
parts_of <- function(total_key) causes[part_of == total_key, key]
sum_of_parts <- function(total_key) {
  parts <- intersect(parts_of(total_key), names(wide))
  stopifnot(length(parts) > 0)
  rowSums(wide[, ..parts], na.rm = TRUE)               # a part that is not reported that year adds nothing
}
totals_checked <- unique(causes[part_of != "", part_of])
consistency <- rbindlist(lapply(totals_checked, function(total_key) {
  compared <- data.table(year = year(wide$date), total = wide[[total_key]], parts = sum_of_parts(total_key))
  compared[!is.na(total), .(total_of = total_key, parts = paste(parts_of(total_key), collapse = ", "),
                            establishment_days = .N, equal = sum(total == parts),
                            equal_pct = 100 * mean(total == parts),
                            total_visits = sum(total), parts_visits = sum(parts)), keyby = year]
}))
consistency <- consistency[order(match(total_of, totals_checked), year)]
fwrite(consistency, file.path(dir_tables, "emergency_consistency.csv"))
rm(wide)

days_without_report <- calendar[!reports, on = "date", .N]
checks <- data.table(
  check = c(
    "Every row carries the epidemiological week of its date, with the dates of each file read as the configuration says (files read month/day when the day is 12 or less)",
    "Every date is a warm-season day of the study years",
    "Every warm-season day of the study years has the report of at least one establishment (days without)",
    "Every count of all the ages is a whole number, zero or more",
    "Counts of an age group below zero, left empty",
    "Every establishment of the extract is in the catalogue or placed by hand in the configuration (placed by hand)",
    "Every cause read carries the name that the configuration gives for it, in every year",
    "Rows repeated for the same establishment, day and cause carry the same counts (rows repeated)",
    "Establishment-days with rows but without the row of all the visits",
    "Establishment-days whose count of all the visits is zero, taken as days without a report",
    "Visits of any cause on the establishment-days taken as days without a report",
    "Establishment-days with a report that lack the row of one of the main causes: that count stays empty",
    "Rows in which the count is not the sum of its age groups"
  ),
  passed = c(TRUE, TRUE, days_without_report == 0, TRUE, NA, TRUE, TRUE, TRUE, without_total == 0, NA, TRUE, NA,
             NA),
  cases = c(date_reading[reading != "day/month", .N], 0L, days_without_report, 0L, below_zero,
            nrow(placed_by_hand), 0L, repeated_rows, without_total, nrow(without_report),
            visits_without_report, lacking_main_cause, age_sum_differs)
)
fwrite(checks, file.path(dir_tables, "emergency_checks.csv"))

# ---- 5. Which establishments report, and when --------------------------------

# Warm-season days of each calendar year, and of the period in which an
# establishment reports
days_of_year <- calendar[, .(days = .N), keyby = .(year = year(date))]
by_establishment <- reports[, .(first_day = min(date), last_day = max(date), days_reported = .N,
                                visits = sum(total),
                                kind = kind[which.max(date)], kinds = paste(unique(kind), collapse = ", ")),
                            keyby = establishment]
# An establishment of the study municipalities with rows and no report at all would be lost here
stopifnot(setequal(by_establishment$establishment, study_establishments$establishment))
by_establishment[, days_between := vapply(seq_len(.N), function(i) {
  calendar[date >= first_day[i] & date <= last_day[i], .N]
}, integer(1))]
by_establishment[, reported_pct := 100 * days_reported / days_between]

# The establishments that report all through the period
reported_by_year <- merge(reports[, .(days_reported = .N), by = .(establishment, year = year(date))],
                          days_of_year, by = "year")
reported_by_year[, share := days_reported / days]
panel <- reported_by_year[year %in% panel_years & share >= rules$panel_min_share,
                          .(years = .N), by = establishment][years == length(panel_years), establishment]
stopifnot(length(panel) > 0)
by_establishment[, panel := establishment %in% panel]

establishment_table <- merge(
  study_establishments[, .(establishment, name, name_in_records, in_catalogue, kind_in_catalogue, belongs_to,
                           com, municipality)],
  by_establishment, by = "establishment"
)
stopifnot(nrow(establishment_table) == nrow(study_establishments))
setorder(establishment_table, com, establishment)
fwrite(establishment_table, file.path(dir_tables, "emergency_establishments.csv"))

reports[, panel := establishment %in% panel]
network <- rbind(
  reports[, .(establishments = uniqueN(establishment), establishment_days = .N, visits = sum(total)),
          by = .(year = year(date), kind)],
  reports[, .(kind = "All", establishments = uniqueN(establishment), establishment_days = .N,
              visits = sum(total)), by = .(year = year(date))],
  reports[panel == TRUE, .(kind = "Establishments that report all through the period",
                           establishments = uniqueN(establishment), establishment_days = .N,
                           visits = sum(total)), by = .(year = year(date))],
  use.names = TRUE
)
network <- merge(network, days_of_year, by = "year")
network[, reported_pct := 100 * establishment_days / (establishments * days)]
# Establishment-days written with a count of zero, in the rows of all the establishments
zero_by_year <- without_report[, .(written_as_zero = .N), by = .(year = year(date))]
network <- merge(network, zero_by_year, by = "year", all.x = TRUE)
network[is.na(written_as_zero), written_as_zero := 0L]
network[kind != "All", written_as_zero := NA_integer_]
stopifnot(network[kind == "All", sum(written_as_zero)] == nrow(without_report))
setorder(network, kind, year)
fwrite(network, file.path(dir_tables, "emergency_network_by_year.csv"))

flow <- data.table(
  step = c(
    "Rows of the extract: establishments of the health services of the Metropolitan Region, warm-season months of the study years",
    "Establishments of the extract",
    "Establishments in the study municipalities",
    "Rows of those establishments",
    "Rows after counting once those written twice",
    "Rows of the causes that are read",
    "Rows of the establishment-days with a report",
    "Establishment-days with a report",
    "Emergency visits",
    "Warm-season days of the study years",
    "Days on which at least one establishment reports",
    "Establishments that report all through the period",
    "Emergency visits in those establishments"
  ),
  value = c(extract_rows, nrow(establishments), nrow(study_establishments), study_rows,
            study_rows - repeated_rows, cause_rows, report_rows, nrow(reports), sum(reports$total), nrow(calendar),
            uniqueN(reports$date), length(panel), reports[panel == TRUE, sum(total)])
)
fwrite(flow, file.path(dir_tables, "emergency_flow.csv"))

# ---- 6. The emergency dataset -------------------------------------------------

records <- merge(records, study_establishments[, .(establishment, com)], by = "establishment")
records[, panel := establishment %in% panel]
records <- records[order(establishment, date, match(cause, cause_keys)),
                   c("establishment", "com", "kind", "panel", "date", "cause", count_columns), with = FALSE]
fwrite(records, file.path(dir_derived, "emergency_visits.csv"))

codebook <- data.table(
  variable = names(records),
  description = c(
    "Code of the establishment in the source (health service and number)",
    "Code of the municipality in which the establishment is (INE)",
    "Kind of establishment, as the record names it: Hospital, SAPU, SAR, SUR or CEAR",
    "TRUE when the establishment reports all through the period",
    "Day of the visits",
    "Cause of the visits (key of config/emergency_causes.csv, or cardiopulmonary)",
    "Visits of every age",
    paste("Visits of the age group", age_labels)
  ),
  values = vapply(names(records), function(name) describe_values(records[[name]]), ""),
  missing = vapply(names(records), function(name) sum(is.na(records[[name]])), integer(1))
)
fwrite(codebook, file.path(dir_tables, "emergency_codebook.csv"))

# ---- 7. By cause, age group, kind of establishment and municipality ----------

by_cause_year <- records[, lapply(.SD, sum, na.rm = TRUE), by = .(cause, year = year(date)),
                         .SDcols = count_columns]
by_cause_year <- by_cause_year[order(match(cause, cause_keys), year)]
setnames(by_cause_year, "total", "visits")
fwrite(by_cause_year, file.path(dir_tables, "emergency_by_cause_year.csv"))

by_age <- melt(records[, lapply(.SD, sum, na.rm = TRUE), by = cause, .SDcols = age_names], id.vars = "cause",
               variable.name = "age_group", value.name = "visits", variable.factor = FALSE)
by_age[, age_group := age_labels[match(age_group, age_names)]]
by_age[, share_pct := 100 * visits / sum(visits), by = cause]
by_age <- by_age[order(match(cause, cause_keys), match(age_group, age_labels))]
fwrite(by_age, file.path(dir_tables, "emergency_by_age.csv"))

by_kind <- records[, .(visits = sum(total)), by = .(cause, kind)]
by_kind[, share_pct := 100 * visits / sum(visits), by = cause]
by_kind <- by_kind[order(match(cause, cause_keys), -visits)]
fwrite(by_kind, file.path(dir_tables, "emergency_by_kind.csv"))

by_municipality <- records[cause %in% main_causes,
                           .(establishments = uniqueN(establishment), visits = sum(total)),
                           by = .(com, year = year(date), cause)]
by_municipality <- merge(municipalities, by_municipality, by = "com")
by_municipality <- by_municipality[order(com, year, match(cause, main_causes))]
stopifnot(by_municipality[cause == "total", sum(visits)] == sum(reports$total))
fwrite(by_municipality, file.path(dir_tables, "emergency_by_municipality_year.csv"))

# ---- 8. In time ---------------------------------------------------------------

# Visits per day of the main causes, in all the establishments and in those
# that report all through the period
# A day on which no establishment reports has no count: it is not a day
# without visits. Those days stay in the series with their counts empty.
series_of <- function(rows, set) {
  counts <- dcast(rows[cause %in% main_causes], date ~ cause, value.var = "total", fun.aggregate = sum)
  reporting <- rows[cause == "total", .(establishments = .N), by = date]
  series <- merge(merge(calendar, reporting, by = "date", all.x = TRUE), counts, by = "date", all.x = TRUE)
  series[is.na(establishments), establishments := 0L]
  stopifnot(!anyNA(series[establishments > 0]))
  cbind(set = set, series)
}
daily <- rbind(series_of(records, "all"), series_of(records[panel == TRUE], "panel"))
daily[, `:=`(year = year(date), month = month(date), weekday = day_names[wday(date)], season = season_of(date))]
setcolorder(daily, c("set", "date", "year", "month", "weekday", "season", "establishments", main_causes))
stopifnot(daily[set == "all", sum(total, na.rm = TRUE)] == sum(reports$total))
fwrite(daily, file.path(dir_tables, "emergency_series_daily.csv"))
stopifnot(daily[set == "all" & establishments > 0, .N] == uniqueN(reports$date))

# From here on, the days with at least one report
daily_long <- melt(daily[establishments > 0], id.vars = c("set", "date", "year", "month", "weekday"),
                   measure.vars = main_causes, variable.name = "cause", value.name = "visits",
                   variable.factor = FALSE)
daily_summary <- daily_long[, .(
  visits = sum(visits), days = .N, mean = mean(visits), sd = sd(visits), min = min(visits),
  p25 = quantile(visits, 0.25, names = FALSE), median = median(visits),
  p75 = quantile(visits, 0.75, names = FALSE), max = max(visits), days_without_visits = sum(visits == 0)
), by = .(set, cause)]
daily_summary <- daily_summary[order(set, match(cause, main_causes))]
fwrite(daily_summary, file.path(dir_tables, "emergency_daily_summary.csv"))

monthly <- daily_long[, .(days = .N, visits = sum(visits), per_day = mean(visits)),
                      by = .(set, cause, year, month)]
monthly <- monthly[order(set, match(cause, main_causes), year, month)]
fwrite(monthly, file.path(dir_tables, "emergency_series_monthly.csv"))

by_weekday <- daily_long[, .(days = .N, visits = sum(visits), per_day = mean(visits)),
                         by = .(set, cause, weekday)]
by_weekday <- by_weekday[order(set, match(cause, main_causes), match(weekday, c(day_names[-1], day_names[1])))]
fwrite(by_weekday, file.path(dir_tables, "emergency_by_weekday.csv"))

# Profile within the warm season: the visits per day of each month against
# those of the whole warm season (100: as many visits per day as in the whole
# season), in the establishments that report all through the period and in
# the years in which they do, so that the months compare the same
# establishments. No interval is given: the visits of a day are far from
# independent counts.
month_profile <- monthly[set == "panel" & year %in% panel_years,
                         .(days = sum(days), visits = sum(visits)), by = .(cause, month)]
month_profile[, `:=`(per_day = visits / days,
                     index = 100 * (visits / sum(visits)) / (days / sum(days))), by = cause]
month_profile <- month_profile[order(match(cause, main_causes), match(month, warm_months))]
stopifnot(isTRUE(all.equal(month_profile[, sum(days * index) / sum(days), by = cause]$V1,
                           rep(100, length(main_causes)))))
fwrite(month_profile, file.path(dir_tables, "emergency_month_profile.csv"))

message(sprintf(
  "%s emergency visits in %d establishments of %d municipalities; %d establishments report all through the period",
  format(sum(reports$total), big.mark = ","), nrow(study_establishments),
  uniqueN(study_establishments$com), length(panel)
))
