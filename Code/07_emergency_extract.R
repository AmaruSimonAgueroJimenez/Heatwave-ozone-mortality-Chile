# 07_emergency_extract.R
# Cuts the emergency extract used by the annex of deliverable 2 from the
# public yearly files of DEIS ("Atenciones de urgencia").
#
# Not a step of the pipeline: run_all.R does not call it, because the extract
# is one of the raw inputs and the public files (6.3 GB, the whole country)
# are not needed to run the analysis. The script records how the extract was
# obtained. It writes the files of the extract that are absent, and otherwise
# checks that the extract in place is what the public files give.
#
# For each public file of the years emergency: file_years, the extract has a
# file with the header of the public file followed by its rows of the
# establishments of the health services of the Metropolitan Region (emergency:
# health_service_codes: the first two digits of the code of the establishment)
# whose date is a warm-season day of the study years, in their original order
# and with their original bytes (Latin-1, semicolons).
#
# The dates. Some public files write the month before the day when the day is
# 12 or less (emergency: day_month_exchanged_files); a row is kept by the date
# it has once read as the configuration says for its file. Every row of the
# public files carries its epidemiological week: the script checks on every
# row of each file, the whole country and the whole year, that the reading of
# the configuration gives the row the week it carries, and stops otherwise.
#
# Input
#   inputs$deis_emergency_official_dir   AtencionesUrgencia<year>.csv, open
#                                        data of DEIS, Ministry of Health of Chile
# Output
#   inputs$deis_emergency_dir            one file per public file; each is
#                                        written only when it does not exist

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

rules <- get_param("emergency")
study_years <- unlist(rules$years)
warm_months <- unlist(get_param("study", "warm_season_months"))
file_years <- seq(rules$file_years[[1]], rules$file_years[[2]])
month_first_files <- unlist(rules$day_month_exchanged_files)
stopifnot(all(month_first_files %in% file_years))
official_dir <- input_path("deis_emergency_official_dir")   # every file checked against the manifest
target_dir <- input_location("deis_emergency_dir")
expected <- read_input_manifest()[input == "deis_emergency_dir"]
stopifnot(setequal(expected$file, emergency_files()))

# The code of the establishment is the first column, the date the eleventh and
# the week the twelfth. The rows are matched as bytes, so that the Latin-1
# text is never re-encoded.
service_pattern <- sprintf("^(%s)-", paste(unlist(rules$health_service_codes), collapse = "|"))
date_and_week <- "^(?:[^;]*;){10}([^;]*);([^;]*);.*$"

# Cuts one public file into a temporary file and returns its path
cut_file <- function(official, month_first) {
  first_bytes <- readBin(official, "raw", n = 1e5)
  end_of_line <- if (any(first_bytes == as.raw(13))) "\r\n" else "\n"   # the extract keeps the end of line
  rebuilt <- tempfile(fileext = ".csv")
  source_file <- file(official, "rb")
  rebuilt_file <- file(rebuilt, "wb")
  on.exit({
    close(source_file)
    close(rebuilt_file)
  })
  header <- readLines(source_file, n = 1, warn = FALSE)
  header_columns <- strsplit(header, ";", fixed = TRUE, useBytes = TRUE)[[1]]
  stopifnot(length(header_columns) >= 12, header_columns[1] == "IdEstablecimiento",
            header_columns[11] == "fecha", header_columns[12] == "semana")
  writeLines(header, rebuilt_file, sep = end_of_line, useBytes = TRUE)
  rows_read <- 0
  rows_kept <- 0
  repeat {
    lines <- readLines(source_file, n = 200000L, warn = FALSE)
    if (length(lines) == 0) break
    # Each different pair of date and week is read once
    pair <- sub(date_and_week, "\\1;\\2", lines, perl = TRUE, useBytes = TRUE)
    pairs <- unique(pair)
    if (!all(grepl("^[0-9]{2}/[0-9]{2}/[0-9]{4};[0-9]+$", pairs, useBytes = TRUE))) {
      stop("Rows of ", basename(official), " without a date and a week in the columns expected.", call. = FALSE)
    }
    dates <- read_written_dates(substr(pairs, 1, 10), month_first)
    if (!all(epi_week(dates) == as.integer(substring(pairs, 12)))) {
      stop("The dates of ", basename(official), " do not give every row its epidemiological week when read ",
           if (month_first) "month/day" else "day/month",
           ": see emergency: day_month_exchanged_files in config/config.yml.", call. = FALSE)
    }
    in_study <- is_warm_season(dates, warm_months) & data.table::year(dates) >= study_years[1] &
      data.table::year(dates) <= study_years[2]
    keep <- grepl(service_pattern, lines, perl = TRUE, useBytes = TRUE) & in_study[match(pair, pairs)]
    writeLines(lines[keep], rebuilt_file, sep = end_of_line, useBytes = TRUE)
    rows_read <- rows_read + length(lines)
    rows_kept <- rows_kept + sum(keep)
  }
  message(basename(official), ": ", rows_read, " rows, ", rows_kept, " in the extract; dates read ",
          if (month_first) "month/day when the day is 12 or less" else "day/month")
  rebuilt
}

dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
for (file_year in file_years) {
  name <- sprintf(rules$file_pattern, file_year)
  rebuilt <- cut_file(file.path(official_dir, sprintf(rules$official_file_pattern, file_year)),
                      file_year %in% month_first_files)
  listed <- expected[file == name]
  stopifnot(nrow(listed) == 1)
  if (file.size(rebuilt) != listed$bytes || unname(tools::md5sum(rebuilt)) != listed$md5) {
    stop("The file cut from the public file is not the one of Data/input_manifest.csv: ", name, call. = FALSE)
  }
  target <- file.path(target_dir, name)
  if (!file.exists(target)) {
    stopifnot(file.copy(rebuilt, target))
    message("Written: ", target)
  }
  unlink(rebuilt)
}
verify_input("deis_emergency_dir", target_dir)
message("The extract in place is the one cut from the public files.")
