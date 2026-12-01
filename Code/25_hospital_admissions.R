# 25_hospital_admissions.R
# Annex of deliverable 2. Admissions of the residents of the study
# municipalities to the public hospitals that code their discharges with
# diagnosis-related groups (GRD, FONASA), in the warm-season months of the
# years with records: checks of the records, the clean dataset and its
# description by type of admission, cause, age, sex, hospital, municipality of
# residence and in time.
#
# Inputs
#   inputs$grd_discharges        discharge records: the extract that Code/08
#                                cuts from the public yearly files
#   inputs$deis_establishments   DEIS catalogue of health establishments, for
#                                the name and the place of each hospital
#   inputs$deis_deaths           DEIS death records, only for the name of each
#                                three-character category of the ICD-10
#   inputs$population            INE projections by municipality, year and age
#   config/icd10_chapters.csv    chapters of the ICD-10
# Outputs, in Data/Derived
#   hospital_admissions.csv            one row per discharge record
# Outputs, in Output/Tables
#   admissions_flow.csv                from the records of the extract to the
#                                      admissions that are described
#   admissions_checks.csv              checks of the records
#   admissions_by_type.csv             records by type of admission and year
#   admissions_by_origin.csv           urgent admissions by where the patient
#                                      came from, and those taken as transfers
#   admissions_by_cause_year.csv       admissions by cause group and year
#   admissions_by_chapter.csv          admissions by chapter of the ICD-10
#   admissions_top_categories.csv      most frequent categories of each cause group
#   admissions_by_age_sex.csv          admissions by cause group, age group and sex
#   admissions_by_hospital.csv         admissions by hospital and year
#   admissions_by_municipality.csv     admissions and rates per 100,000
#                                      inhabitants by municipality of residence
#   admissions_series_daily.csv        admissions per day by cause group
#   admissions_daily_summary.csv       distribution of the admissions per day
#   admissions_series_monthly.csv      admissions per day by month and year
#   admissions_by_weekday.csv          admissions per day by day of the week
#   admissions_codebook.csv            variables of the admissions dataset
#
# The admissions that are described, and that Code/26 links to the exposure,
# are the urgent admissions that do not come from another hospital
# (hospital_admissions: urgent_type and transfer_origin_prefix in
# config/config.yml), by the day of admission and the municipality of
# residence. Each discharge record counts as one admission: the identifier of
# the patient is not always personal (several newborns or unidentified
# patients share one), so records are not merged by patient. The cause groups
# are those of the analysis plan for mortality, read on the principal
# diagnosis. The source covers the public hospitals that report to the GRD
# system, and only from 2019 on. Hospital admissions are not an outcome of the
# analysis plan.

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))
source(here::here("Code", "02_plot_style.R"))       # names of the cause groups and of the chapters

rules <- get_param("hospital_admissions")
study_years <- unlist(rules$years)
warm_months <- unlist(get_param("study", "warm_season_months"))
cause_groups <- get_param("mortality", "cause_groups")
age_breaks <- unlist(get_param("mortality", "age_breaks"))
age_labels <- unlist(get_param("mortality", "age_labels"))
age_breaks_emergency <- unlist(rules$age_breaks_emergency)
age_labels_emergency <- unlist(get_param("emergency", "age_labels"))
rate_per <- get_param("mortality_description", "rate_per")
rate_breaks <- unlist(get_param("population", "rate_age_breaks"))
rate_labels <- unlist(get_param("population", "rate_age_labels"))
open_age <- get_param("population", "open_age")
columns <- unlist(rules$columns)
stopifnot(
  length(study_years) == 2, study_years[1] <= study_years[2],
  all(study_years %in% seq(get_param("study", "years")[[1]], get_param("study", "years")[[2]])),
  length(age_labels) == length(age_breaks), length(age_labels_emergency) == length(age_breaks_emergency),
  age_breaks[1] == 0, age_breaks_emergency[1] == 0, rate_breaks[1] == 0, length(rate_breaks) == 2,
  all(names(cause_groups) %in% names(cause_labels)), !"all_admissions" %in% names(cause_groups),
  rules$top_categories >= 1, rules$hospitals_listed >= 1
)

municipalities <- study_municipalities()
setnames(municipalities, c("code", "name"), c("com", "municipality"))
setorder(municipalities, com)

# What is described: every admission, then the cause groups of the plan
causes <- c("all_admissions", names(cause_groups))
all_admissions_label <- "All causes"
cause_names <- c(all_admissions = all_admissions_label, cause_labels[names(cause_groups)])
codes_of <- function(group) {
  if (group == "all_admissions") "every diagnosis" else icd10_ranges_text(cause_groups[[group]])
}

calendar <- data.table(date = seq(as.Date(sprintf("%d-01-01", study_years[1])),
                                  as.Date(sprintf("%d-12-31", study_years[2])), by = "day"))
calendar <- calendar[is_warm_season(date, warm_months)]
day_names <- c("Sunday", "Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday")

# ---- 1. The records ----------------------------------------------------------

raw <- fread(input_path("grd_discharges"), sep = "|", encoding = "UTF-8", colClasses = "character",
             quote = "")
if (!identical(names(raw), columns)) {
  stop("The columns of the discharges extract are not those of hospital_admissions: columns in ",
       "config/config.yml.", call. = FALSE)
}
extract_records <- nrow(raw)
iso_date <- function(x) {
  stopifnot(all(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", x)))
  date <- as.Date(x, format = "%Y-%m-%d")
  stopifnot(!anyNA(date))
  date
}
raw[, `:=`(date = iso_date(FECHA_INGRESO), discharge_date = iso_date(FECHAALTA),
           born = iso_date(FECHA_NACIMIENTO))]

# Municipality of residence: the records write its name in capital letters,
# with or without accents
names_as_written <- plain_upper(raw$COMUNA)
position <- match(names_as_written, plain_upper(municipalities$municipality))
stopifnot(!anyDuplicated(plain_upper(municipalities$municipality)))
if (anyNA(position)) {
  stop("Municipalities of the discharges extract that are not study municipalities: ",
       paste(unique(raw$COMUNA[is.na(position)]), collapse = ", "), call. = FALSE)
}
raw[, com := municipalities$com[position]]
stopifnot(all(is_warm_season(raw$date, warm_months)),
          all(year(raw$date) >= study_years[1] & year(raw$date) <= study_years[2]))
# The province written in the record against that of the municipality: a
# study municipality is in the province of its code (Santiago 131, Cordillera 132)
province_of_code <- c("131" = "SANTIAGO", "132" = "CORDILLERA")
stopifnot(all(substr(raw$com, 1, 3) %in% names(province_of_code)))
other_province <- raw[plain_upper(PROVINCIA) != province_of_code[substr(com, 1, 3)], .N]

# Type of admission, and the admissions that come from another hospital
type_labels <- c("Urgent", "Scheduled", "Obstetric")
names(type_labels) <- c(rules$urgent_type, "PROGRAMADA", "OBSTETRICA")
raw[, type := fifelse(TIPO_INGRESO %in% names(type_labels), unname(type_labels[TIPO_INGRESO]),
                      "Other or not identified")]
raw[, urgent := TIPO_INGRESO == rules$urgent_type]
raw[, transfer := startsWith(TIPO_PROCEDENCIA, rules$transfer_origin_prefix)]
raw[, outcome := urgent & !transfer]
stopifnot(sum(raw$urgent) > 0, sum(raw$transfer) > 0)

# Sex, and age in completed years on the day of admission
raw[, sex := fcase(SEXO == "HOMBRE", "male", SEXO == "MUJER", "female", default = "undetermined")]
raw[, age_years := year(date) - year(born) -
      as.integer(month(date) * 100L + mday(date) < month(born) * 100L + mday(born))]
born_after_admission <- raw[born > date, .N]
stopifnot(born_after_admission == 0)
raw[, age_group := as.character(cut(age_years, c(age_breaks, Inf), labels = age_labels, right = FALSE))]
raw[, age_group_emergency := as.character(cut(age_years, c(age_breaks_emergency, Inf),
                                               labels = age_labels_emergency, right = FALSE))]

# Stay, and death in hospital
raw[, stay_days := as.integer(discharge_date - date)]
discharged_before <- raw[stay_days < 0, .N]
raw[stay_days < 0, stay_days := NA_integer_]         # a discharge before the admission is not a stay
raw[, died := TIPOALTA == "FALLECIDO"]
stopifnot(sum(raw$died) > 0)

# Principal diagnosis: the three-character category, the cause groups of the
# plan and the chapter of the ICD-10. A record without a code is in no group.
raw[, icd10 := fifelse(grepl("^[A-Z][0-9]{2}(\\.[0-9A-Z]{1,2})?$", DIAGNOSTICO1), DIAGNOSTICO1, NA_character_)]
raw[, icd3 := substr(icd10, 1, 3)]
without_code <- raw[is.na(icd10), .N]
coded <- !is.na(raw$icd3)
for (group in names(cause_groups)) {
  hit <- rep(FALSE, nrow(raw))
  hit[coded] <- icd10_in_ranges(raw$icd3[coded], unlist(cause_groups[[group]]))
  set(raw, j = group, value = hit)
}
raw[, all_admissions := TRUE]
chapters <- fread(here::here(get_param("mortality_description", "icd10_chapters_file")), encoding = "UTF-8")
stopifnot(all(chapters$codes %in% names(chapter_labels)))
in_chapter <- vapply(chapters$codes, function(range) icd10_in_ranges(raw$icd3[coded], range), logical(sum(coded)))
stopifnot(all(rowSums(in_chapter) <= 1))
chapter <- rep(NA_character_, nrow(raw))
chapter[coded] <- ifelse(rowSums(in_chapter) == 1, chapters$codes[max.col(in_chapter, ties.method = "first")],
                         NA_character_)
raw[, chapter := chapter]
outside_chapters <- raw[!is.na(icd3) & is.na(chapter), .N]
rm(in_chapter, chapter, coded)

# Records that say the same in every column of the extract, and days on which
# an identified patient has more than one urgent admission
identical_records <- sum(duplicated(raw[, ..columns]))
identical_in_outcome <- sum(duplicated(raw[outcome == TRUE, ..columns]))
personal <- raw[outcome == TRUE & grepl("^[0-9]+$", CIP_ENCRIPTADO), .N, by = .(CIP_ENCRIPTADO, date)]
without_identifier <- raw[outcome == TRUE & !grepl("^[0-9]+$", CIP_ENCRIPTADO), .N]

# ---- 2. Flow and checks ------------------------------------------------------

outcome_rows <- raw[outcome == TRUE]
flow <- data.table(
  step = c(
    "Discharge records of the extract: residents of the study municipalities admitted in the warm-season months of the years with records",
    "Hospitals",
    "Urgent admissions",
    "Urgent admissions that come from another hospital, left out",
    "Urgent admissions that do not come from another hospital: the admissions that are described",
    "With a principal diagnosis",
    "Warm-season days of the years with records",
    "Days with at least one of those admissions"
  ),
  value = c(extract_records, uniqueN(raw$COD_HOSPITAL), sum(raw$urgent), raw[urgent & transfer, .N],
            nrow(outcome_rows), outcome_rows[!is.na(icd10), .N], nrow(calendar), uniqueN(outcome_rows$date))
)
fwrite(flow, file.path(dir_tables, "admissions_flow.csv"))

checks <- data.table(
  check = c(
    "Every record has the columns of the configuration, and its dates are days of the calendar",
    "Every record is of a resident of a study municipality",
    "Every admission is in the warm-season months of the years with records",
    "Records whose province is not that of their municipality, kept",
    "Records with the date of birth after the admission",
    "Records discharged before the admission: their stay is left empty",
    "Records without a code of the ICD-10 as principal diagnosis: in no cause group",
    "Records with a code that is in no chapter of the ICD-10",
    "Records of undetermined sex",
    "Records with an age of 110 years or more, kept",
    "Records that say the same as another in every column of the extract, kept",
    "The same among the admissions that are described",
    "Admissions that are described without a personal identifier of the patient",
    "Days on which an identified patient has more than one of the admissions that are described",
    "Every warm-season day of the years with records has admissions (days without)"
  ),
  passed = c(TRUE, TRUE, TRUE, NA, born_after_admission == 0, NA, NA, outside_chapters == 0, NA, NA, NA, NA,
             NA, NA, uniqueN(outcome_rows$date) == nrow(calendar)),
  cases = c(0L, 0L, 0L, other_province, born_after_admission, discharged_before, without_code,
            outside_chapters, raw[sex == "undetermined", .N], raw[age_years >= 110, .N], identical_records,
            identical_in_outcome, without_identifier, personal[N > 1, .N],
            nrow(calendar) - uniqueN(outcome_rows$date))
)
fwrite(checks, file.path(dir_tables, "admissions_checks.csv"))
if (!all(checks$passed, na.rm = TRUE)) {
  stop("The discharge records fail:\n  ", paste(checks[passed == FALSE, check], collapse = "\n  "),
       call. = FALSE)
}

# ---- 3. The admissions dataset -----------------------------------------------

catalogue <- fread(input_path("deis_establishments"), sep = ";", encoding = "UTF-8", colClasses = "character")
catalogue_columns <- c("EstablecimientoCodigo", "EstablecimientoGlosa", "ComunaCodigo", "ComunaGlosa", "RegionGlosa")
stopifnot(all(catalogue_columns %in% names(catalogue)))
hospitals <- catalogue[EstablecimientoCodigo %in% raw$COD_HOSPITAL, ..catalogue_columns]
setnames(hospitals, c("hospital", "hospital_name", "hospital_com", "hospital_municipality", "hospital_region"))
stopifnot(!anyDuplicated(hospitals$hospital), setequal(hospitals$hospital, raw$COD_HOSPITAL))
hospitals[, in_study_municipality := as.integer(hospital_com) %in% municipalities$com]

setnames(raw, c("COD_HOSPITAL", "TIPO_INGRESO", "TIPO_PROCEDENCIA", "TIPOALTA"),
         c("hospital", "type_in_records", "origin", "discharge_type"))
admissions <- merge(raw, municipalities, by = "com")
setorder(admissions, date, com, hospital, icd10, age_years, sex, discharge_date, type_in_records, origin,
         discharge_type, na.last = TRUE)
admissions[, `:=`(id = .I, year = year(date))]
keep <- c("id", "date", "year", "com", "municipality", "hospital", "sex", "age_years", "age_group",
          "age_group_emergency", "type", "urgent", "transfer", "outcome", "origin", "discharge_date",
          "stay_days", "died", "icd10", "icd3", "chapter", names(cause_groups))
admissions <- admissions[, c(keep, "all_admissions", "type_in_records"), with = FALSE]
fwrite(admissions[, ..keep], file.path(dir_derived, "hospital_admissions.csv"))

codebook_texts <- c(
  id = "Number of the record in this dataset",
  date = "Day of admission",
  year = "Year of admission",
  com = "Municipality of residence, code (INE)",
  municipality = "Municipality of residence",
  hospital = "Code of the hospital (DEIS)",
  sex = "Sex: female, male or undetermined",
  age_years = "Age in completed years on the day of admission",
  age_group = "Age group of the analysis plan",
  age_group_emergency = "Age group as the emergency visits count them",
  type = "Type of admission: Urgent, Scheduled, Obstetric, or Other or not identified",
  urgent = "TRUE for an urgent admission",
  transfer = "TRUE when the patient comes from another hospital",
  outcome = "TRUE for an urgent admission that does not come from another hospital: the admissions that are described and linked to the exposure",
  origin = "Where the patient came from, as the record names it",
  discharge_date = "Day of discharge",
  stay_days = "Days from the admission to the discharge; empty when the discharge is dated before the admission",
  died = "TRUE when the patient died in the hospital",
  icd10 = "Principal diagnosis, code of the ICD-10; empty when the record has none",
  icd3 = "Three-character category of the principal diagnosis",
  chapter = "Chapter of the ICD-10 of the principal diagnosis, by its range of codes"
)
describe_admission <- function(name) {
  if (name %in% names(codebook_texts)) return(codebook_texts[[name]])
  if (name %in% names(cause_groups)) {
    return(sprintf("TRUE when the principal diagnosis is in the group %s (%s)", cause_names[[name]], codes_of(name)))
  }
  stop("No codebook entry for column: ", name, call. = FALSE)
}
codebook <- data.table(
  variable = keep, description = vapply(keep, describe_admission, ""),
  values = vapply(keep, function(name) describe_values(admissions[[name]]), ""),
  missing = vapply(keep, function(name) sum(is.na(admissions[[name]])), integer(1))
)
fwrite(codebook, file.path(dir_tables, "admissions_codebook.csv"))

# ---- 4. Type of admission and origin -----------------------------------------

by_type <- admissions[, .(records = .N, from_another_hospital = sum(transfer), died = sum(died),
                          same_day_discharge = sum(stay_days == 0, na.rm = TRUE)),
                      by = .(year, type, type_in_records)]
by_type[, share_pct := 100 * records / sum(records), by = year]
by_type <- by_type[order(year, -records)]
fwrite(by_type, file.path(dir_tables, "admissions_by_type.csv"))

by_origin <- admissions[urgent == TRUE, .(admissions = .N), by = .(origin, transfer, year)]
by_origin <- dcast(by_origin, origin + transfer ~ year, value.var = "admissions", fill = 0L)
setnames(by_origin, as.character(seq(study_years[1], study_years[2])),
         paste0("admissions_", seq(study_years[1], study_years[2])))
by_origin[, admissions := rowSums(.SD), .SDcols = patterns("^admissions_")]
by_origin[, share_pct := 100 * admissions / sum(admissions)]
by_origin <- by_origin[order(-admissions)]
stopifnot(sum(by_origin$admissions) == sum(admissions$urgent))
fwrite(by_origin, file.path(dir_tables, "admissions_by_origin.csv"))

# ---- 5. Causes ---------------------------------------------------------------

# From here on, the admissions that are described: urgent, not from another hospital
described <- admissions[outcome == TRUE]
stopifnot(nrow(described) == nrow(outcome_rows))
rm(raw, outcome_rows)

long <- rbindlist(lapply(causes, function(cause) {
  described[get(cause) == TRUE, .(cause = cause, id, date, year, com, sex, age_years, age_group,
                                  age_group_emergency, stay_days, died, icd3)]
}))
summarise_cause <- function(rows) {
  rows[, .(admissions = .N, female_pct = 100 * mean(sex == "female"),
           age_65_plus_pct = 100 * mean(age_years >= 65), under_15_pct = 100 * mean(age_years < 15),
           median_age = as.numeric(median(age_years)), median_stay_days = as.numeric(median(stay_days, na.rm = TRUE)),
           died = sum(died), died_pct = 100 * mean(died))]
}
by_cause_year <- rbind(
  long[, summarise_cause(.SD), by = .(cause, year = as.character(year))],
  long[, summarise_cause(.SD), by = cause][, year := "All"],
  use.names = TRUE
)
by_cause_year[, `:=`(cause_name = unname(cause_names[cause]), codes = unname(vapply(cause, codes_of, "")))]
by_cause_year <- by_cause_year[order(match(cause, causes), year)]
setcolorder(by_cause_year, c("cause", "cause_name", "codes", "year"))
stopifnot(by_cause_year[cause == "all_admissions" & year == "All", admissions] == nrow(described))
fwrite(by_cause_year, file.path(dir_tables, "admissions_by_cause_year.csv"))

by_chapter <- merge(
  admissions[, .(records = .N, urgent = sum(urgent), admissions = sum(outcome)), by = .(codes = chapter)],
  chapters, by = "codes", all.x = TRUE
)
by_chapter[, label := fifelse(is.na(codes), "Without a code of the ICD-10", unname(chapter_labels[codes]))]
by_chapter[, share_pct := 100 * admissions / sum(admissions)]
by_chapter <- by_chapter[order(match(codes, chapters$codes)), .(chapter, codes, label, title, records, urgent,
                                                                 admissions, share_pct)]
stopifnot(sum(by_chapter$admissions) == nrow(described), sum(by_chapter$records) == nrow(admissions))
fwrite(by_chapter, file.path(dir_tables, "admissions_by_chapter.csv"))

# The most frequent three-character categories of each cause group, with the
# name that the death records of DEIS give to the category (in Spanish, as in
# that file; empty for a category that no death of that file has)
deaths_header <- enc2utf8(names(fread(input_path("deis_deaths"), sep = ";", encoding = "Latin-1", nrows = 0)))
name_columns <- c("CODIGO_CATEGORIA_DIAG1", "GLOSA_CATEGORIA_DIAG1")
stopifnot(all(name_columns %in% deaths_header))
category_names <- unique(fread(input_path("deis_deaths"), sep = ";", encoding = "Latin-1",
                               select = match(name_columns, deaths_header)))
setnames(category_names, c("category", "name"))
category_names[, `:=`(category = toupper(category), name = enc2utf8(name))]
category_names <- unique(category_names)
stopifnot(!anyDuplicated(category_names$category))
top_categories <- rbindlist(lapply(causes, function(group) {
  counts <- long[cause == group & !is.na(icd3), .(admissions = .N), by = .(category = icd3)]
  counts <- counts[order(-admissions, category)]
  counts[, `:=`(rank = seq_len(.N), categories = .N, share_pct = 100 * admissions / sum(admissions))]
  cbind(cause = group, counts[rank <= rules$top_categories])
}))
top_categories <- merge(top_categories, category_names, by = "category", all.x = TRUE, sort = FALSE)
top_categories[is.na(name), name := ""]
top_categories <- top_categories[order(match(cause, causes), rank),
                                 .(cause, rank, category, name_in_the_death_records = name, admissions,
                                   share_pct, categories)]
fwrite(top_categories, file.path(dir_tables, "admissions_top_categories.csv"))

# ---- 6. Age and sex ----------------------------------------------------------

# (the age groups of the plan, and those of the emergency visits)
by_age_sex <- rbind(
  long[, .(grouping = "plan", admissions = .N), by = .(cause, age_group, sex)],
  long[, .(grouping = "emergency", admissions = .N), by = .(cause, age_group = age_group_emergency, sex)]
)
setcolorder(by_age_sex, c("cause", "grouping"))
by_age_sex[, share_pct := 100 * admissions / sum(admissions), by = .(cause, grouping)]
by_age_sex <- by_age_sex[order(match(cause, causes), -(grouping == "plan"),
                               match(age_group, c(age_labels, age_labels_emergency)), sex)]
stopifnot(by_age_sex[cause == "all_admissions" & grouping == "plan", sum(admissions)] == nrow(described))
fwrite(by_age_sex, file.path(dir_tables, "admissions_by_age_sex.csv"))

# ---- 7. Hospitals ------------------------------------------------------------

by_hospital <- admissions[, .(records = .N, urgent = sum(urgent), admissions = sum(outcome)),
                          by = .(hospital, year)]
by_hospital <- dcast(by_hospital, hospital ~ year, value.var = c("records", "admissions"), fill = 0L)
by_hospital[, `:=`(records = rowSums(.SD)), .SDcols = patterns("^records_")]
by_hospital[, `:=`(admissions = rowSums(.SD)), .SDcols = patterns("^admissions_")]
by_hospital <- merge(hospitals, by_hospital, by = "hospital")
by_hospital[, share_pct := 100 * admissions / sum(admissions)]
by_hospital <- by_hospital[order(-admissions, hospital)]
stopifnot(sum(by_hospital$admissions) == nrow(described), nrow(by_hospital) == nrow(hospitals))
fwrite(by_hospital, file.path(dir_tables, "admissions_by_hospital.csv"))

# ---- 8. Municipality of residence, with rates --------------------------------

# Admissions in the warm-season months of a calendar year per rate_per
# inhabitants of that year; the years with records are added. No interval is
# given: an admission is not an independent event (a person can have several),
# and the differences between municipalities are, first of all, differences in
# who uses the public hospitals.
population <- read_population(input_path("population"), municipalities$com, study_years, open_age)
population[, rate_age := fifelse(age >= rate_breaks[2], rate_labels[2], rate_labels[1])]
long[, rate_age := fifelse(age_years >= rate_breaks[2], rate_labels[2], rate_labels[1])]
people <- rbind(population[, .(population = sum(population)), by = .(com, age = rate_age)],
                population[, .(age = "All ages", population = sum(population)), by = com])
counts <- rbind(long[, .(admissions = .N), by = .(cause, com, age = rate_age)],
                long[, .(age = "All ages", admissions = .N), by = .(cause, com)])
by_municipality <- merge(CJ(cause = causes, com = municipalities$com, age = c("All ages", rate_labels)),
                         counts, by = c("cause", "com", "age"), all.x = TRUE)
by_municipality[is.na(admissions), admissions := 0L]
by_municipality <- merge(by_municipality, people, by = c("com", "age"))
by_municipality <- merge(by_municipality, municipalities, by = "com")
by_municipality[, rate := rate_per * admissions / population]
by_municipality <- by_municipality[order(match(cause, causes), match(age, c("All ages", rate_labels)), com),
                                   .(cause, age, com, municipality, admissions, population, rate)]
stopifnot(by_municipality[cause == "all_admissions" & age == "All ages", sum(admissions)] == nrow(described),
          by_municipality[cause == "all_admissions" & age == "All ages", sum(population)] == sum(population$population))
fwrite(by_municipality, file.path(dir_tables, "admissions_by_municipality.csv"))

# ---- 9. In time ---------------------------------------------------------------

counts <- dcast(long, date ~ cause, value.var = "id", fun.aggregate = length)
every <- admissions[, .(records = .N, urgent = sum(urgent)), by = date]
daily <- merge(merge(calendar, every, by = "date", all.x = TRUE), counts, by = "date", all.x = TRUE)
for (column in c("records", "urgent", causes)) set(daily, which(is.na(daily[[column]])), column, 0L)
daily[, `:=`(year = year(date), month = month(date), weekday = day_names[wday(date)])]
setcolorder(daily, c("date", "year", "month", "weekday", "records", "urgent", causes))
stopifnot(sum(daily$all_admissions) == nrow(described), sum(daily$records) == nrow(admissions))
fwrite(daily, file.path(dir_tables, "admissions_series_daily.csv"))

daily_long <- melt(daily, id.vars = c("date", "year", "month", "weekday"), measure.vars = causes,
                   variable.name = "cause", value.name = "admissions", variable.factor = FALSE)
daily_summary <- daily_long[, .(
  admissions = sum(admissions), days = .N, mean = mean(admissions), sd = sd(admissions), min = min(admissions),
  p25 = quantile(admissions, 0.25, names = FALSE), median = median(admissions),
  p75 = quantile(admissions, 0.75, names = FALSE), max = max(admissions),
  days_without_admissions = sum(admissions == 0)
), by = cause]
daily_summary <- daily_summary[order(match(cause, causes))]
fwrite(daily_summary, file.path(dir_tables, "admissions_daily_summary.csv"))

monthly <- daily_long[, .(days = .N, admissions = sum(admissions), per_day = mean(admissions)),
                      by = .(cause, year, month)]
monthly <- monthly[order(match(cause, causes), year, month)]
fwrite(monthly, file.path(dir_tables, "admissions_series_monthly.csv"))

by_weekday <- daily_long[, .(days = .N, admissions = sum(admissions), per_day = mean(admissions)),
                         by = .(cause, weekday)]
by_weekday <- by_weekday[order(match(cause, causes), match(weekday, c(day_names[-1], day_names[1])))]
fwrite(by_weekday, file.path(dir_tables, "admissions_by_weekday.csv"))

message(sprintf(
  "%s discharge records in %d hospitals; %s urgent admissions that do not come from another hospital, %s with a cardiopulmonary diagnosis",
  format(extract_records, big.mark = ","), nrow(hospitals), format(nrow(described), big.mark = ","),
  format(sum(described$cardiopulmonary), big.mark = ",")
))
