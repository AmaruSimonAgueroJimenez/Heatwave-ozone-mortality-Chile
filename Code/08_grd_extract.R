# 08_grd_extract.R
# Cuts the hospital discharges extract used by the annex of deliverable 2 from
# the public yearly files of discharges coded with diagnosis-related groups
# (GRD, FONASA).
#
# Not a step of the pipeline: run_all.R does not call it, because the extract
# is one of the raw inputs and the public files (1.9 GB, the whole country)
# are not needed to run the analysis. The script records how the extract was
# obtained. It writes the extract when it is absent, and otherwise checks that
# the extract in place is what the public files give.
#
# The public files are one per year of discharge. The extract is one file: a
# header with the columns of hospital_admissions: columns, followed by the
# rows of the public files of hospital_admissions: discharge_years, in the
# order of the files, whose municipality of residence is a study municipality
# and whose day of admission is in a warm-season month of
# hospital_admissions: years, with those columns only, their original bytes
# (UTF-8) and the separator and the end of line of the public files.
#
# Input
#   inputs$grd_official_dir   GRD_PUBLICO_<year>.csv, open data of FONASA
# Output
#   inputs$grd_discharges     written only when it does not exist

source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

rules <- get_param("hospital_admissions")
study_years <- unlist(rules$years)
warm_months <- unlist(get_param("study", "warm_season_months"))
columns <- unlist(rules$columns)
official_dir <- input_path("grd_official_dir")      # every file checked against the manifest
target <- input_location("grd_discharges")
expected <- read_input_manifest()[input == "grd_discharges"]
stopifnot(nrow(expected) == 1, all(c("COMUNA", "FECHA_INGRESO") %in% columns))
municipality_names <- plain_upper(study_municipalities()$name)

# Day of admission in a warm-season month of the years with records
years_text <- paste(seq(study_years[1], study_years[2]), collapse = "|")
months_text <- paste(sprintf("%02d", sort(warm_months)), collapse = "|")
admission_pattern <- sprintf("^(%s)-(%s)-[0-9]{2}$", years_text, months_text)
# A row can only be kept if one of its fields is such a date: the rows without
# one are set aside before the fields are separated
candidate_pattern <- sprintf("\\|(%s)-(%s)-[0-9]{2}\\|", years_text, months_text)
separator <- "|"
# The fields of each line. A separator is added at the end so that an empty
# last field is kept.
fields_of <- function(lines) strsplit(paste0(lines, separator), separator, fixed = TRUE, useBytes = TRUE)

rebuilt <- tempfile(fileext = ".csv")
rebuilt_file <- file(rebuilt, "wb")
end_of_line <- NULL
for (official in file.path(official_dir, grd_official_files())) {
  first_bytes <- readBin(official, "raw", n = 1e5)
  file_end_of_line <- if (any(first_bytes == as.raw(13))) "\r\n" else "\n"
  source_file <- file(official, "rb")
  header_columns <- fields_of(readLines(source_file, n = 1, warn = FALSE))[[1]]
  positions <- match(columns, header_columns)
  if (anyNA(positions)) {
    stop("Columns missing from ", basename(official), ": ", paste(columns[is.na(positions)], collapse = ", "),
         call. = FALSE)
  }
  if (is.null(end_of_line)) {                        # the first file: the header of the extract
    end_of_line <- file_end_of_line
    writeLines(paste(columns, collapse = separator), rebuilt_file, sep = end_of_line, useBytes = TRUE)
  }
  stopifnot(identical(file_end_of_line, end_of_line))
  rows_read <- 0
  rows_kept <- 0
  repeat {
    lines <- readLines(source_file, n = 100000L, warn = FALSE)
    if (length(lines) == 0) break
    rows_read <- rows_read + length(lines)
    lines <- lines[grepl(candidate_pattern, lines, perl = TRUE, useBytes = TRUE)]
    if (length(lines) == 0) next
    fields <- fields_of(lines)
    if (!all(lengths(fields) == length(header_columns))) {
      stop("Rows of ", basename(official), " without the number of fields of the header.", call. = FALSE)
    }
    fields <- matrix(unlist(fields, use.names = FALSE), ncol = length(header_columns), byrow = TRUE)[
      , positions, drop = FALSE]
    municipality <- fields[, match("COMUNA", columns)]
    Encoding(municipality) <- "UTF-8"                # the public files are in UTF-8
    stopifnot(all(validUTF8(municipality)))
    keep <- plain_upper(municipality) %in% municipality_names &
      grepl(admission_pattern, fields[, match("FECHA_INGRESO", columns)], perl = TRUE, useBytes = TRUE)
    kept <- fields[keep, , drop = FALSE]
    if (nrow(kept) > 0) {
      writeLines(do.call(paste, c(lapply(seq_len(ncol(kept)), function(j) kept[, j]), sep = separator)),
                 rebuilt_file, sep = end_of_line, useBytes = TRUE)
    }
    rows_kept <- rows_kept + nrow(kept)
  }
  close(source_file)
  message(basename(official), ": ", rows_read, " rows, ", rows_kept, " in the extract")
}
close(rebuilt_file)

if (file.size(rebuilt) != expected$bytes || unname(tools::md5sum(rebuilt)) != expected$md5) {
  stop("The extract cut from the public files is not the one of Data/input_manifest.csv.", call. = FALSE)
}
if (file.exists(target)) {
  verify_input("grd_discharges", target)
  message("The extract in place is the one cut from the public files.")
} else {
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(rebuilt, target))
  message("Extract written: ", target)
}
