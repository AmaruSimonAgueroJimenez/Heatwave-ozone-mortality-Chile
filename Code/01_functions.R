# 01_functions.R
# Functions shared by the analysis scripts. Loaded after 00_setup.R.
# Every function takes its parameters as arguments; none reads the
# configuration on its own and none has a default for a study parameter.

# ---- Calendar ---------------------------------------------------------------

# TRUE for dates inside the warm season, given its calendar months (1-12).
is_warm_season <- function(date, months) {
  stopifnot(inherits(date, "Date"), is.numeric(months), all(months %in% 1:12))
  data.table::month(date) %in% months
}

# The warm season in words, from its months in the order of the season:
# c(11, 12, 1, 2, 3) gives "November to March". The months must follow one
# another.
warm_season_span <- function(months) {
  months <- as.integer(unlist(months))
  stopifnot(length(months) >= 2, all(months %in% 1:12), all(diff(months) %% 12 == 1))
  sprintf("%s to %s", month.name[months[1]], month.name[months[length(months)]])
}

# ---- Temperature (CR2MET) ---------------------------------------------------

# Read one CR2MET municipal series (wide file: four header rows with the
# municipality code, latitude, longitude and area, then one row per day) and
# return it in long form for the requested municipality codes.
read_cr2met <- function(path, value_name, codes) {
  raw <- data.table::fread(path, header = FALSE)
  header <- raw[1:4]
  body <- raw[-(1:4)]
  stopifnot(all(as.matrix(header[, 1:3]) == -9999))
  file_codes <- as.integer(unlist(header[1, -(1:3)]))
  absent <- setdiff(codes, file_codes)
  if (length(absent) > 0) {
    stop("Municipalities missing from ", basename(path), ": ",
         paste(absent, collapse = ", "), call. = FALSE)
  }
  dates <- as.Date(sprintf("%04d-%02d-%02d", body[[1]], body[[2]], body[[3]]))
  if (anyNA(dates) || anyDuplicated(dates) > 0 || is.unsorted(dates)) {
    stop("Invalid, repeated or unsorted dates in ", basename(path), call. = FALSE)
  }
  keep <- match(codes, file_codes) + 3L
  values <- as.matrix(body[, keep, with = FALSE])
  if (anyNA(values) || any(values < -90)) {
    stop("Missing-value codes found in ", basename(path), call. = FALSE)
  }
  out <- data.table::data.table(
    com = rep(codes, each = length(dates)),
    date = rep(dates, times = length(codes)),
    value = as.vector(values)
  )
  data.table::setnames(out, "value", value_name)
  out[]
}

# Read one CR2MET series computed at one point of each municipality (wide
# file: year, month and day, then one column per municipality, named as in
# config/municipalities.csv, one row per day) and return it in long form.
#   municipalities: the table of study_municipalities() (code, name)
read_cr2met_points <- function(path, value_name, municipalities) {
  wide <- data.table::fread(path, encoding = "UTF-8")
  if (!identical(names(wide)[1:3], c("year", "month", "day"))) {
    stop("The first columns of ", basename(path), " are not year, month and day.", call. = FALSE)
  }
  absent <- setdiff(municipalities$name, names(wide))
  if (length(absent) > 0) {
    stop("Municipalities missing from ", basename(path), ": ",
         paste(absent, collapse = ", "), call. = FALSE)
  }
  dates <- as.Date(sprintf("%04d-%02d-%02d", wide$year, wide$month, wide$day))
  if (anyNA(dates) || anyDuplicated(dates) > 0 || is.unsorted(dates)) {
    stop("Invalid, repeated or unsorted dates in ", basename(path), call. = FALSE)
  }
  values <- as.matrix(wide[, municipalities$name, with = FALSE])
  if (!is.numeric(values) || anyNA(values) || any(values < -90)) {
    stop("Missing-value codes found in ", basename(path), call. = FALSE)
  }
  out <- data.table::data.table(
    com = rep(municipalities$code, each = length(dates)),
    date = rep(dates, times = nrow(municipalities)),
    value = as.vector(values)
  )
  data.table::setnames(out, "value", value_name)
  out[]
}

# The temperature series of temperature: series of config/config.yml, the main
# one first.
temperature_series_names <- function() {
  rules <- get_param("temperature")
  stopifnot(length(rules$series) >= 1, !anyDuplicated(names(rules$series)),
            length(rules$series_main) == 1, rules$series_main %in% names(rules$series),
            rules$series_of_reference_study %in% names(rules$series))
  c(rules$series_main, setdiff(names(rules$series), rules$series_main))
}

# Daily maximum and minimum temperature of the study municipalities from one
# of those series, on a complete calendar (fill_calendar()).
#   series: a name of temperature: series; municipalities: of study_municipalities()
read_temperature_series <- function(series, municipalities) {
  rules <- get_param("temperature", "series")[[series]]
  if (is.null(rules)) {
    stop("No temperature series named '", series, "' in config/config.yml.", call. = FALSE)
  }
  read_one <- function(variable) {
    path <- input_path(rules[[variable]])
    switch(rules$layout,
           columns_by_code = read_cr2met(path, variable, municipalities$code),
           columns_by_name = read_cr2met_points(path, variable, municipalities),
           stop("Unknown layout of the temperature series '", series, "': ", rules$layout,
                call. = FALSE))
  }
  temp <- merge(read_one("tmax"), read_one("tmin"), by = c("com", "date"))
  stopifnot(nrow(temp) == nrow(municipalities) * data.table::uniqueN(temp$date))
  fill_calendar(temp, c("tmax", "tmin"), handling = get_param("temperature", "leap_day_handling"))
}

# Put a municipal daily series on a complete calendar. The only gaps accepted
# are isolated 29 February days (absent from the CR2MET series of the whole
# territory); any other gap stops the script. `handling` is "interpolate"
# (mean of the two neighbouring days) or "missing". The column `temp_filled`
# marks the days that were absent.
fill_calendar <- function(dt, value_cols, handling) {
  stopifnot(handling %in% c("interpolate", "missing"))
  full <- data.table::CJ(com = unique(dt$com),
                         date = seq(min(dt$date), max(dt$date), by = "day"))
  out <- dt[full, on = .(com, date)]
  data.table::setorder(out, com, date)
  out[, temp_filled := is.na(get(value_cols[1]))]
  gaps <- out[temp_filled == TRUE]
  if (nrow(gaps) > 0) {
    if (!all(format(gaps$date, "%m-%d") == "02-29")) {
      stop("Gaps other than 29 February in the temperature series.", call. = FALSE)
    }
    if (handling == "interpolate") {
      for (v in value_cols) {
        out[, (v) := {
          x <- get(v)
          i <- which(is.na(x))
          x[i] <- (x[i - 1L] + x[i + 1L]) / 2
          x
        }, by = com]
      }
    }
  }
  out[]
}

# ---- Heatwave definitions ---------------------------------------------------

# Day-level heatwave flag: 1 when the day is at least the n-th consecutive day
# with an exceedance, 0 otherwise (the first n - 1 days of a hot spell are not
# flagged). `exceed` is a 0/1 vector for ONE municipality on a complete
# calendar, in date order. The first n - 1 days of the series, and any window
# holding a missing value, return NA.
consecutive_flag <- function(exceed, n) {
  stopifnot(all(exceed %in% c(0L, 1L, NA)), n >= 1)
  as.integer(data.table::frollsum(exceed, n, align = "right") == n)
}

# Excess heat factor for ONE municipality on a complete calendar, following
# the formulas of the reference code (HeatWave_PretermBirth_Chile):
#   TAD      = (tmax of the day + tmin of the next day) / 2
#   EHI_sig  = mean TAD of the last n days - reference percentile of TAD
#   EHI_accl = mean TAD of the last n days - mean TAD of the last accl_days
#   EHF      = EHI_sig * max(1, EHI_accl)
# `is_reference` marks the days used for the reference percentile.
excess_heat_factor <- function(tmax, tmin, is_reference, n_days, accl_days, prob) {
  stopifnot(length(tmax) == length(tmin), length(tmax) == length(is_reference),
            prob > 0, prob < 1)
  tad <- (tmax + data.table::shift(tmin, type = "lead")) / 2
  tad_ref <- stats::quantile(tad[is_reference], prob, na.rm = TRUE, names = FALSE)
  mean_n <- data.table::frollmean(tad, n_days, align = "right")
  ehi_sig <- mean_n - tad_ref
  ehi_accl <- mean_n - data.table::frollmean(tad, accl_days, align = "right")
  list(tad = tad, ehf = ehi_sig * pmax(1, ehi_accl))
}

# Percentiles of the daily maximum temperature of each municipality over the
# days given, with the default quantile of R (type 7), as the reference code.
#   days: a table with `com` and `tmax`; percentiles: for example c(90, 95, 99)
tmax_percentiles <- function(days, percentiles) {
  out <- days[, as.list(stats::quantile(tmax, percentiles / 100, type = 7, names = FALSE)), by = com]
  data.table::setnames(out, c("com", paste0("p", percentiles)))
  out
}

# Thresholds and heatwave indicators of one temperature series: the same
# calculation for every series of temperature: series of config/config.yml.
#   temp: daily tmax and tmin of each municipality on a complete calendar,
#     with `temp_filled` (read_temperature_series())
#   rules: the block `temperature` of config/config.yml
#   warm_months: the months of the warm season
# A day is hot when its maximum temperature is strictly above the threshold:
# a percentile of the municipality over the reference years (original records
# only: the filled days are left out) or the fixed threshold. A heatwave day
# is at least the n-th consecutive hot day (consecutive_flag()); the excess
# heat factor gives one more indicator per duration (excess_heat_factor()):
# a factor above zero, where a factor within rules$ehf_zero_tolerance of zero
# is zero. With a series given in hundredths of a degree the factor is exactly
# zero on some days, and the rounding error of the sums must not decide their
# indicator.
# Returns `days` (one row per municipality and day, with the hot days, the
# heatwave indicators and the excess heat factor), `thresholds` (the
# percentiles of each municipality under the two season rules) and
# `thresholds_in_use` (those of rules$percentile_season).
temperature_indicators <- function(temp, rules, warm_months) {
  ref_years <- unlist(rules$percentile_reference_years)
  percentiles <- unlist(rules$percentile_thresholds)
  absolute_c <- rules$absolute_threshold_celsius
  durations <- unlist(rules$min_consecutive_days)
  stopifnot(all(c("com", "date", "tmax", "tmin", "temp_filled") %in% names(temp)),
            length(ref_years) == 2, rules$percentile_season %in% c("all_year", "warm_season"))
  temp <- data.table::copy(temp)
  data.table::setorder(temp, com, date)
  temp[, year := data.table::year(date)]
  temp[, warm_season := is_warm_season(date, warm_months)]

  # Days used for the percentiles: reference years, original records only.
  # Both season rules are tabulated; the indicators use the one of the rules.
  temp[, in_reference := year >= ref_years[1] & year <= ref_years[2] & !temp_filled]
  percentile_table <- function(rule) {
    days <- if (rule == "warm_season") temp[in_reference & warm_season] else temp[in_reference == TRUE]
    out <- tmax_percentiles(days, percentiles)
    out[, season_rule := rule]
    out
  }
  thresholds_all <- rbind(percentile_table("all_year"), percentile_table("warm_season"))
  thresholds <- thresholds_all[season_rule == rules$percentile_season,
                               c("com", paste0("p", percentiles)), with = FALSE]
  temp <- merge(temp, thresholds, by = "com")
  data.table::setorder(temp, com, date)

  # Single hot days: maximum temperature strictly above the threshold
  for (p in percentiles) {
    temp[, (paste0("hot_p", p)) := as.integer(tmax > get(paste0("p", p)))]
  }
  temp[, (paste0("hot_", absolute_c, "c")) := as.integer(tmax > absolute_c)]
  hot_columns <- c(paste0("hot_p", percentiles), paste0("hot_", absolute_c, "c"))
  for (hot in hot_columns) {
    for (n in durations) {
      indicator <- paste0(sub("^hot_", "hw_", hot), "_", n, "d")
      temp[, (indicator) := consecutive_flag(get(hot), n), by = com]
    }
  }
  # Excess heat factor, one indicator per duration (EHF > 0)
  if (isTRUE(rules$include_ehf)) {
    zero <- rules$ehf_zero_tolerance
    stopifnot(is.numeric(zero), length(zero) == 1, zero > 0)
    for (n in durations) {
      temp[, c("tad", paste0("ehf_", n, "d")) := excess_heat_factor(
        tmax, tmin, in_reference, n_days = n, accl_days = rules$ehf_acclimatisation_days,
        prob = rules$ehf_reference_percentile / 100
      ), by = com]
      size <- abs(temp[[paste0("ehf_", n, "d")]])
      if (any(size > zero & size < 1000 * zero, na.rm = TRUE)) {
        stop("Values of the excess heat factor lie between ehf_zero_tolerance and a thousand times it: ",
             "that distance does not tell a factor of zero from the smallest factors of the series.",
             call. = FALSE)
      }
      temp[, (paste0("hw_ehf_", n, "d")) := as.integer(get(paste0("ehf_", n, "d")) > zero)]
    }
  }
  # With leap_day_handling = "missing" the indicators are empty wherever their
  # window includes 29 February; nothing is filled in here.
  list(days = temp[], thresholds = thresholds_all[], thresholds_in_use = thresholds[])
}

# Cohen's kappa of two flags of the same days (0/1, no missing values): the
# agreement beyond the one expected from how often each flag is 1.
cohen_kappa <- function(a, b) {
  stopifnot(length(a) == length(b), length(a) > 0, all(a %in% 0:1), all(b %in% 0:1))
  observed <- mean(a == b)
  expected <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b))
  if (expected == 1) return(NA_real_)                  # both flags are constant
  (observed - expected) / (1 - expected)
}

# ---- Interpolated air pollution (SINCA) -------------------------------------

# Read the municipal daily series delivered by the data author for the
# requested variables and dates. Returns one row per municipality-day with,
# for each variable, the IDW value, the kriging value and variance, and the
# number of stations.
read_sinca_interpolated <- function(path, municipalities, variables, date_from, date_to) {
  suffixes <- c("_idw", "_ok", "_ok_var", "_n_estaciones")
  cols <- c("comuna", "date", as.vector(t(outer(variables, suffixes, paste0))))
  dt <- data.table::fread(path, select = cols, encoding = "UTF-8")
  dt[, date := as.Date(date)]
  dt <- dt[date >= date_from & date <= date_to]
  unknown <- setdiff(unique(dt$comuna), municipalities$name)
  if (length(unknown) > 0) {
    stop("Municipality names not in config/municipalities.csv: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  dt <- merge(dt, municipalities, by.x = "comuna", by.y = "name")
  data.table::setnames(dt, c("code", "comuna"), c("com", "municipality"))
  data.table::setnames(dt, names(dt), sub("_n_estaciones$", "_n_stations", names(dt)))
  data.table::setcolorder(dt, c("com", "municipality", "date"))
  data.table::setorder(dt, com, date)
  dt[]
}

# Compound exposure category from a heatwave flag and a high-ozone flag:
# E00 neither, E10 heatwave only, E01 high ozone only, E11 both.
compound_category <- function(heatwave, ozone_high) {
  stopifnot(all(heatwave %in% c(0L, 1L, NA)), all(ozone_high %in% c(0L, 1L, NA)))
  factor(ifelse(is.na(heatwave) | is.na(ozone_high), NA,
                paste0("E", heatwave, ozone_high)),
         levels = c("E00", "E10", "E01", "E11"))
}

# ---- Station series from the hourly SINCA records ---------------------------

# Read one hourly SINCA export (date YYMMDD; hour HHMM; validated;
# preliminary; not validated; decimal comma). `status` is the status of the
# record. `value` is kept only for the statuses listed in `accepted_status`
# (any of "validated", "preliminary", "not_validated"); when a record has
# values under several statuses the validated one comes first.
read_sinca_hourly <- function(file, accepted_status) {
  statuses <- c("validated", "preliminary", "not_validated")
  stopifnot(length(accepted_status) >= 1, all(accepted_status %in% statuses))
  h <- data.table::fread(file, sep = ";", header = FALSE, skip = 1,
                         colClasses = "character", fill = TRUE)
  stopifnot(ncol(h) >= 5)
  to_number <- function(x) as.numeric(sub(",", ".", x, fixed = TRUE))
  values <- lapply(3:5, function(j) to_number(h[[j]]))
  names(values) <- statuses
  status <- data.table::fifelse(!is.na(values$validated), "validated",
            data.table::fifelse(!is.na(values$preliminary), "preliminary",
            data.table::fifelse(!is.na(values$not_validated), "not_validated", NA_character_)))
  for (s in setdiff(statuses, accepted_status)) values[[s]][] <- NA_real_
  out <- data.table::data.table(
    date = as.Date(h[[1]], format = "%y%m%d"),
    hour = as.integer(substr(h[[2]], 1, 2)),
    value = data.table::fcoalesce(values$validated, values$preliminary, values$not_validated),
    status = status
  )
  if (anyNA(out$date) || anyNA(out$hour) || anyDuplicated(out[, .(date, hour)]) > 0) {
    stop("Invalid or repeated timestamps in ", basename(file), call. = FALSE)
  }
  out[]
}

# Daily summaries from an hourly series of ONE station:
#   mean24: mean of the day, when it has at least `min_hours` valid hours
#   mda8:   maximum of the 8-hour running means ending on the hours of the
#           day; a running mean needs `mda8_min_hours` valid hours and the day
#           needs `mda8_min_windows` valid running means
daily_from_hourly <- function(h, min_hours, mda8_min_hours, mda8_min_windows) {
  full <- data.table::CJ(date = seq(min(h$date), max(h$date), by = "day"), hour = 0:23)
  h <- h[full, on = .(date, hour)]
  data.table::setorder(h, date, hour)
  valid <- !is.na(h$value)
  # algo = "exact" adds the eight hours of each window on their own. The
  # default carries one running sum along the whole series, and its rounding
  # error depends on the processor: 8-hour means of whole numbers, which are
  # multiples of 1/8, then stop being equal to each other on some machines.
  n8 <- data.table::frollsum(valid, 8, align = "right", algo = "exact")
  s8 <- data.table::frollsum(data.table::fifelse(valid, h$value, 0), 8, align = "right",
                             algo = "exact")
  h[, mean8 := data.table::fifelse(n8 >= mda8_min_hours, s8 / n8, NA_real_)]
  h[, .(
    n_hours = sum(!is.na(value)),
    mean24 = if (sum(!is.na(value)) >= min_hours) mean(value, na.rm = TRUE) else NA_real_,
    mda8 = if (sum(!is.na(mean8)) >= mda8_min_windows) max(mean8, na.rm = TRUE) else NA_real_
  ), by = date]
}

# ---- Spatial interpolation (the data author's model) ------------------------

# Interpolate one day of station values to target points with inverse distance
# weighting and ordinary kriging, using the same calls as
# pollution-interpolation-kriging-idw/Code/1_interpolation.R.
#   stations, targets: sf points in a projected CRS (metres)
#   value: name of the column of `stations` to interpolate (no missing values)
#   params: list with idw_power, idw_nmax, idw_maxdist_m
# Returns one row per target with idw, ok and ok_var (kriging variance). With
# very few stations the variogram cannot always be fitted: the kriging columns
# are then missing and ok_error holds the message, so that the day is counted
# and never mistaken for a result.
interpolate_day <- function(stations, targets, value, params) {
  stopifnot(!anyNA(stations[[value]]), sf::st_crs(stations) == sf::st_crs(targets))
  model_formula <- stats::as.formula(paste(value, "~ 1"))
  idw_model <- gstat::gstat(
    formula = model_formula, locations = stations,
    nmax = as.numeric(params$idw_nmax), maxdist = as.numeric(params$idw_maxdist_m),
    set = list(idp = as.numeric(params$idw_power))
  )
  idw_pred <- predict(idw_model, targets, debug.level = 0)
  kriging <- tryCatch({
    variogram_fit <- automap::autofitVariogram(
      model_formula, methods::as(stations, "Spatial"), verbose = FALSE
    )
    ok_pred <- gstat::krige(
      model_formula, locations = stations, newdata = targets,
      model = variogram_fit$var_model, debug.level = 0
    )
    list(pred = ok_pred$var1.pred, var = ok_pred$var1.var, error = NA_character_)
  }, error = function(e) {
    list(pred = rep(NA_real_, nrow(targets)), var = rep(NA_real_, nrow(targets)),
         error = conditionMessage(e))
  })
  data.table::data.table(
    idw = idw_pred$var1.pred, ok = kriging$pred, ok_var = kriging$var, ok_error = kriging$error
  )
}

# Standard deviation of a kriging prediction from its variance (ppb squared).
# A variance cannot be negative, but when the kriging system of a day is close
# to singular a variance of zero comes out as a tiny number of either sign,
# depending on the machine. Values between minus `rounding` and zero count as
# zero; a value further below zero stops the script.
kriging_sd <- function(variance, rounding) {
  stopifnot(length(rounding) == 1, !is.na(rounding), rounding >= 0)
  lowest <- suppressWarnings(min(variance, na.rm = TRUE))    # Inf when all are missing
  if (lowest < -rounding) {
    stop("Kriging variance below zero by more than the rounding allowed (", rounding,
         "): ", format(lowest), call. = FALSE)
  }
  sqrt(pmax(variance, 0))
}

# Agreement between observed and predicted values. `r2` is the coefficient of
# determination against the 1:1 line (it can be negative), not the squared
# correlation.
validation_metrics <- function(observed, predicted) {
  use <- !is.na(observed) & !is.na(predicted)
  o <- observed[use]
  p <- predicted[use]
  error <- p - o
  data.table::data.table(
    n = length(o),
    mean_observed = mean(o),
    bias = mean(error),
    mae = mean(abs(error)),
    rmse = sqrt(mean(error^2)),
    nrmse_pct = 100 * sqrt(mean(error^2)) / mean(o),
    pearson_r = stats::cor(o, p),
    r2 = 1 - sum(error^2) / sum((o - mean(o))^2)
  )
}

# Agreement between two 0/1 classifications (reference first).
classification_agreement <- function(reference, test) {
  use <- !is.na(reference) & !is.na(test)
  r <- reference[use]
  t <- test[use]
  n <- length(r)
  observed <- mean(r == t)
  expected <- mean(r) * mean(t) + (1 - mean(r)) * (1 - mean(t))
  data.table::data.table(
    n = n,
    sensitivity = sum(r == 1 & t == 1) / sum(r == 1),
    specificity = sum(r == 0 & t == 0) / sum(r == 0),
    agreement = observed,
    kappa = (observed - expected) / (1 - expected)
  )
}

# ---- Maps -------------------------------------------------------------------

# Polygons of the maps, in a coordinate system in metres: the study
# municipalities, the other municipalities of the region, the outline of the
# region and the frame of the maps, which is the study municipalities and a
# margin. Every polygon comes from one file (config/metropolitan_region.geojson,
# see Code/06_region_polygons.R): with one source for all the municipalities,
# the borders of neighbours coincide.
#   file: polygons of the region, with the code of each municipality in `com`
#   n_region: number of municipalities the file must hold
#   study_codes: codes of the study municipalities
#   margin_km: margin of the frame around the study municipalities
#   crs: EPSG code of the coordinate system of the result, in metres
#   urban_file: the urban sector of each study municipality, with its code in
#     `com` (config/urban_sectors.geojson, see Code/09_urban_sectors.R)
# With `urban_file` the result also has `urban`, the urban sectors in the
# order of `study`, and `urban_frame`, the frame of the maps limited to them.
read_map_shapes <- function(file, n_region, study_codes, margin_km, crs, urban_file = NULL) {
  region <- sf::st_transform(sf::st_read(file, quiet = TRUE), crs)
  stopifnot(
    "com" %in% names(region), nrow(region) == n_region, !anyDuplicated(region$com),
    !anyDuplicated(study_codes), all(study_codes %in% region$com),
    all(sf::st_is_valid(region)), margin_km >= 0
  )
  region <- region[order(region$com), "com"]
  study <- region[region$com %in% study_codes, ]
  margin_m <- margin_km * 1000
  frame_of <- function(polygons) {
    box <- sf::st_bbox(polygons)
    c(xmin = box[["xmin"]] - margin_m, ymin = box[["ymin"]] - margin_m,
      xmax = box[["xmax"]] + margin_m, ymax = box[["ymax"]] + margin_m)
  }
  shapes <- list(
    study = study,
    others = region[!region$com %in% study_codes, ],
    outline = sf::st_union(sf::st_geometry(region)),
    frame = frame_of(study),
    crs = crs
  )
  if (!is.null(urban_file)) {
    urban <- sf::st_transform(sf::st_read(urban_file, quiet = TRUE), crs)
    stopifnot("com" %in% names(urban), !anyDuplicated(urban$com), setequal(urban$com, study$com),
              all(sf::st_is_valid(urban)))
    urban <- urban[order(urban$com), "com"]
    # An urban sector is a part of its municipality: nothing of it lies outside
    # (the polygon is widened by one metre for the rounding of the coordinates)
    outside_m2 <- vapply(seq_len(nrow(urban)), function(i) {
      sum(as.numeric(sf::st_area(sf::st_difference(sf::st_geometry(urban)[i],
                                                   sf::st_buffer(sf::st_geometry(study)[i], 1)))))
    }, numeric(1))
    stopifnot(identical(urban$com, study$com), all(outside_m2 == 0))
    shapes$urban <- urban
    # The frame of the urban sectors is widened, or made taller, to the
    # proportions of the frame of the whole municipalities: a map has the same
    # size on the two areas
    frame <- frame_of(urban)
    width <- frame[["xmax"]] - frame[["xmin"]]
    height <- frame[["ymax"]] - frame[["ymin"]]
    proportion <- (shapes$frame[["xmax"]] - shapes$frame[["xmin"]]) /
      (shapes$frame[["ymax"]] - shapes$frame[["ymin"]])
    more_width <- max(0, height * proportion - width)
    more_height <- max(0, width / proportion - height)
    shapes$urban_frame <- frame + c(-more_width, -more_height, more_width, more_height) / 2
  }
  shapes
}

# What a map draws when it is limited to one of the areas of maps$areas of
# config/config.yml: the polygons it paints, one per study municipality, its
# frame, the names of the columns of read_map_municipalities() with the place
# of the labels and, for the urban sectors, the whole municipalities, which
# are drawn as outlines under them.
#   shapes: what read_map_shapes() returns; area: "whole" or "urban"
map_area <- function(shapes, area) {
  stopifnot(length(area) == 1, area %in% c("whole", "urban"))
  if (area == "whole") {
    return(list(painted = shapes$study, frame = shapes$frame, context = NULL,
                label_columns = c("label_x", "label_y")))
  }
  if (is.null(shapes$urban)) stop("The shapes were read without the urban sectors.", call. = FALSE)
  list(painted = shapes$urban, frame = shapes$urban_frame, context = shapes$study,
       label_columns = c("urban_label_x", "urban_label_y"))
}

# The urban sector of one municipality: the part of its polygon inside the
# urban limit.
#   polygon: the polygon of the municipality in the maps
#   own_urban: the urban polygon of the same municipality in the source
#   urban_limit: the union of the urban polygons of the source
#   (the three are geometries of sf in one coordinate system, in metres)
#   own_distance_m, min_piece_km2, whole_share: maps$urban of config/config.yml
# The two sources draw the borders of the municipalities a little differently,
# which would leave slivers along them. So urban area counts only within
# `own_distance_m` of `own_urban` (the urban area of a neighbour does not
# spill over the border), a piece smaller than `min_piece_km2` is dropped
# when it is urban and filled when it is not, and a municipality with at
# least `whole_share` of its area inside the limit is urban in whole.
# Returns the urban sector, one geometry.
cut_urban_sector <- function(polygon, own_urban, urban_limit, own_distance_m, min_piece_km2,
                             whole_share) {
  stopifnot(length(polygon) == 1, length(own_urban) == 1, length(urban_limit) == 1,
            sf::st_crs(polygon) == sf::st_crs(own_urban), sf::st_crs(polygon) == sf::st_crs(urban_limit),
            !sf::st_is_longlat(polygon), own_distance_m >= 0, min_piece_km2 >= 0,
            whole_share > 0, whole_share <= 1)
  # Lines and points left by an intersection are not area: only polygons count
  polygons_only <- function(geometry) {
    geometry <- geometry[!sf::st_is_empty(geometry)]
    if (any(sf::st_geometry_type(geometry) == "GEOMETRYCOLLECTION")) {
      geometry <- sf::st_collection_extract(geometry, "POLYGON")
    }
    geometry <- geometry[sf::st_geometry_type(geometry) %in% c("POLYGON", "MULTIPOLYGON")]
    if (length(geometry) == 0) return(geometry)
    sf::st_union(geometry)
  }
  pieces <- function(geometry) {
    if (length(geometry) == 0) return(geometry)
    sf::st_cast(sf::st_cast(geometry, "MULTIPOLYGON"), "POLYGON")
  }
  km2 <- function(geometry) as.numeric(sf::st_area(geometry)) / 1e6

  inside <- sf::st_intersection(sf::st_intersection(polygon, urban_limit),
                                sf::st_buffer(own_urban, own_distance_m))
  urban <- pieces(polygons_only(inside))
  urban <- polygons_only(urban[km2(urban) >= min_piece_km2])
  if (length(urban) == 0) stop("No urban area inside the polygon.", call. = FALSE)
  rest <- pieces(polygons_only(sf::st_difference(polygon, urban)))
  small <- rest[km2(rest) < min_piece_km2]
  if (length(small) > 0) urban <- polygons_only(c(urban, small))
  if (km2(urban) / km2(polygon) >= whole_share) urban <- polygon
  stopifnot(length(urban) == 1, sf::st_is_valid(urban))
  urban
}

# The study municipalities as the maps need them, and the polygons of the maps.
#   rules: the block `maps` of config/config.yml
#   crs: EPSG code of a coordinate system in metres
# Returns `municipalities` (com, municipality, abbreviation, the shift of the
# label in kilometres, label_x and label_y, where the label is written, in
# metres, and urban_label_x and urban_label_y, where it is written on the
# urban sector of the municipality), sorted by code, and `shapes`, what
# read_map_shapes() returns, with the urban sectors.
read_map_municipalities <- function(rules, crs) {
  municipalities <- merge(study_municipalities(),
                          data.table::fread(here::here(rules$abbreviations_file), encoding = "UTF-8"),
                          by = "code")
  stopifnot(
    identical(names(municipalities),
              c("code", "name", "abbreviation", "label_east_km", "label_north_km")),
    nrow(municipalities) == get_param("study", "n_municipalities"),
    !anyNA(municipalities), !anyDuplicated(municipalities$abbreviation)
  )
  data.table::setnames(municipalities, c("code", "name"), c("com", "municipality"))
  data.table::setorder(municipalities, com)
  shapes <- read_map_shapes(here::here(rules$region_polygons_file), rules$region_municipalities,
                            municipalities$com, rules$margin_km, crs,
                            urban_file = here::here(rules$urban_polygons_file))
  stopifnot(identical(shapes$study$com, municipalities$com),
            identical(shapes$urban$com, municipalities$com))
  # The label goes at the centre of the polygon when the centre lies inside it,
  # otherwise at the centre of the largest circle that fits in the polygon (an
  # urban sector can be made of two arms around a hill); then it is moved by
  # the shift, if any, that the file of abbreviations gives to the municipality
  label_points <- function(polygons) {
    centres <- sf::st_coordinates(sf::st_centroid(polygons))
    inside <- vapply(seq_along(polygons), function(i) {
      centre <- sf::st_sfc(sf::st_point(centres[i, ]), crs = sf::st_crs(polygons))
      lengths(sf::st_within(centre, polygons[i])) > 0
    }, logical(1))
    for (i in which(!inside)) {
      # st_inscribed_circle() with nQuadSegs = 0 gives a line from the centre of
      # the circle to a point of its edge; the centre is found within 10 metres
      radius <- sf::st_inscribed_circle(polygons[i], dTolerance = 10, nQuadSegs = 0)
      stopifnot(length(radius) == 1, sf::st_geometry_type(radius) == "LINESTRING")
      centres[i, ] <- sf::st_coordinates(radius)[1, c("X", "Y")]
    }
    centres
  }
  label_xy <- label_points(sf::st_geometry(shapes$study))
  municipalities[, label_x := label_xy[, 1] + label_east_km * 1000]
  municipalities[, label_y := label_xy[, 2] + label_north_km * 1000]
  urban_xy <- label_points(sf::st_geometry(shapes$urban))
  municipalities[, urban_label_x := urban_xy[, 1] + label_east_km * 1000]
  municipalities[, urban_label_y := urban_xy[, 2] + label_north_km * 1000]
  list(municipalities = municipalities[], shapes = shapes)
}

# Polygons with their coordinates rounded to a number of decimals, as they are
# written to a file: a vertex that the rounding leaves on top of the one before
# it is dropped, and so is a ring left with fewer than three different vertices.
#   geometry: polygons or multipolygons of sf; decimals: of their coordinates
round_polygon_coordinates <- function(geometry, decimals) {
  stopifnot(inherits(geometry, "sfc"), all(sf::st_geometry_type(geometry) %in% c("POLYGON", "MULTIPOLYGON")),
            decimals >= 0)
  round_ring <- function(ring) {
    ring <- round(ring[, 1:2, drop = FALSE], decimals)
    ring <- ring[c(TRUE, rowSums(abs(diff(ring))) > 0), , drop = FALSE]
    if (any(ring[1, ] != ring[nrow(ring), ])) ring <- rbind(ring, ring[1, ])
    if (nrow(ring) < 4) NULL else ring
  }
  round_polygon <- function(rings) {
    rounded <- lapply(rings, round_ring)
    if (is.null(rounded[[1]])) stop("A polygon vanishes when its coordinates are rounded.", call. = FALSE)
    rounded[!vapply(rounded, is.null, logical(1))]
  }
  sf::st_sfc(lapply(geometry, function(feature) {
    if (inherits(feature, "POLYGON")) {
      sf::st_polygon(round_polygon(unclass(feature)))
    } else {
      sf::st_multipolygon(lapply(unclass(feature), round_polygon))
    }
  }), crs = sf::st_crs(geometry))
}

# Polygons with rounded coordinates that are valid. Rounding can close a neck
# narrower than the last decimal or fold a thin spike over itself; such a
# polygon is repaired on the plane of its rounded coordinates, the specks the
# repair leaves are dropped and the result is rounded again.
#   geometry: polygons or multipolygons of sf, in degrees
#   decimals: of the coordinates; speck_m2: parts under this area are dropped
#   crs_m: EPSG code of a coordinate system in metres, to measure the parts
valid_rounded_polygons <- function(geometry, decimals, speck_m2, crs_m) {
  crs <- sf::st_crs(geometry)
  stopifnot(sf::st_is_longlat(geometry), speck_m2 >= 0)
  is_valid <- function(one) {
    isTRUE(sf::st_is_valid(sf::st_set_crs(one, NA))) && isTRUE(sf::st_is_valid(one))
  }
  rounded <- round_polygon_coordinates(geometry, decimals)
  for (i in seq_along(rounded)) {
    attempts <- 0
    while (!is_valid(rounded[i])) {
      attempts <- attempts + 1
      if (attempts > 5) stop("A polygon stays invalid after its coordinates are rounded.", call. = FALSE)
      repaired <- sf::st_make_valid(sf::st_set_crs(rounded[i], NA))
      if (any(sf::st_geometry_type(repaired) == "GEOMETRYCOLLECTION")) {
        repaired <- sf::st_collection_extract(repaired, "POLYGON")
      }
      parts <- sf::st_set_crs(sf::st_cast(sf::st_cast(repaired, "MULTIPOLYGON"), "POLYGON"), crs)
      parts <- parts[as.numeric(sf::st_area(sf::st_transform(parts, crs_m))) >= speck_m2]
      stopifnot(length(parts) > 0)
      merged <- sf::st_set_crs(sf::st_union(sf::st_set_crs(parts, NA)), crs)
      rounded[i] <- round_polygon_coordinates(merged, decimals)
    }
  }
  rounded
}

# The maps that a script describes, one value per study municipality each.
# `add()` takes one map: its name, the group of maps it belongs to (`family`),
# the choices of the reader that show it (`keys`: one option of each row of
# buttons, joined by "|"; several keys when several choices show the same
# map), what the map says of itself and its values. `collected()` returns the
# three tables: catalogue, values and selection.
#   codes: the codes of the study municipalities
#   hue of a map: "orange" or "blue" for a quantity; "signed" for one that can
#     be negative, painted orange above zero and blue below it
new_map_collection <- function(codes) {
  catalogue <- list()
  values <- list()
  selection <- list()
  add <- function(map, family, keys, title, subtitle, unit, digits, hue, by_municipality,
                  missing_label = "") {
    stopifnot(
      !map %in% names(catalogue), identical(names(by_municipality), c("com", "value")),
      setequal(by_municipality$com, codes), !anyDuplicated(by_municipality$com),
      length(subtitle) %in% 1:2, hue %in% c("orange", "blue", "signed"),
      nzchar(missing_label) || !anyNA(by_municipality$value)
    )
    catalogue[[map]] <<- data.table::data.table(
      map = map, family = family, title = title, subtitle_1 = subtitle[1],
      subtitle_2 = if (length(subtitle) == 2) subtitle[2] else "",
      unit = unit, digits = digits, hue = hue, missing_label = missing_label
    )
    values[[map]] <<- data.table::data.table(map = map, by_municipality[order(com)])
    selection[[map]] <<- data.table::data.table(family = family, choice = keys, map = map)
  }
  collected <- function() {
    list(catalogue = data.table::rbindlist(catalogue), values = data.table::rbindlist(values),
         selection = data.table::rbindlist(selection))
  }
  list(add = add, collected = collected)
}

# ---- Causes of death (ICD-10) -----------------------------------------------

# Numeric key of a three-character ICD-10 category ("I21" -> 821).
icd10_key <- function(code3) {
  stopifnot(all(grepl("^[A-Z][0-9]{2}$", code3)))
  (match(substr(code3, 1, 1), LETTERS) - 1L) * 100L + as.integer(substr(code3, 2, 3))
}

# TRUE when the category falls in any of the ranges, written "I20-I25".
icd10_in_ranges <- function(code3, ranges) {
  key <- icd10_key(code3)
  hit <- rep(FALSE, length(code3))
  for (range in ranges) {
    bounds <- strsplit(range, "-", fixed = TRUE)[[1]]
    stopifnot(length(bounds) == 2)
    hit <- hit | (key >= icd10_key(bounds[1]) & key <= icd10_key(bounds[2]))
  }
  hit
}

# The ranges of a cause group as they are written in a text: "I00-I99, J00-J99",
# and "I63" for the range "I63-I63".
icd10_ranges_text <- function(ranges) {
  paste(sub("^(.{3})-\\1$", "\\1", unlist(ranges)), collapse = ", ")
}

# Codes of four characters as the ICD-10 writes them, in a sentence:
# c("U071", "U072") gives "U07.1 and U07.2"
icd10_codes_text <- function(codes) {
  stopifnot(length(codes) >= 1, all(grepl("^[A-Z][0-9]{3}$", codes)))
  written <- sub("^(.{3})(.)$", "\\1.\\2", codes)
  if (length(written) == 1) return(written)
  paste(paste(written[-length(written)], collapse = ", "), "and", written[length(written)])
}

# What the group of all the causes of deliverable 2 holds, in words: every
# code but those of COVID-19
all_causes_codes <- function(covid_codes) paste("every code except", icd10_codes_text(covid_codes))

# ---- Names written in different ways ------------------------------------------

# A name in capital letters and without accents, so that the name of a
# municipality is the same however a source writes it: "Ñuñoa" and "ÑUÑOA"
# give "NUNOA", "Maipú" and "MAIPU" give "MAIPU". The accented letters are
# replaced one by one, so the result does not depend on the language settings
# of the computer.
plain_upper <- function(x) {
  toupper(chartr("\u00e1\u00e9\u00ed\u00f3\u00fa\u00fc\u00f1\u00c1\u00c9\u00cd\u00d3\u00da\u00dc\u00d1",
                 "aeiouunAEIOUUN", enc2utf8(x)))
}

# ---- Dates of the emergency files ---------------------------------------------

# Epidemiological week of each date, as the health surveillance numbers it:
# the weeks run from Sunday to Saturday, and the first week of a year is the
# first one with four or more of its days in that year (so the last days of
# December can belong to week 1 of the next year, and the first days of
# January to the last week of the year before).
epi_week <- function(date) {
  stopifnot(inherits(date, "Date"), !anyNA(date))
  sunday <- date - as.POSIXlt(date)$wday             # the Sunday that opens the week
  wednesday <- sunday + 3                            # its fourth day says which year the week belongs to
  as.integer(as.POSIXlt(wednesday)$yday %/% 7L + 1L)
}

# Dates that a file writes as "dd/mm/yyyy". Some files write the month before
# the day when the day is 12 or less, and the day before the month otherwise,
# as when dates kept as text are read by a program set for month/day/year: the
# days up to 12 are taken for months and the others are left as they were.
#   written: the dates as text; exchanged: TRUE for a file of that kind
read_written_dates <- function(written, exchanged) {
  stopifnot(is.character(written), is.logical(exchanged), length(exchanged) == 1, !is.na(exchanged),
            all(grepl("^[0-9]{2}/[0-9]{2}/[0-9]{4}$", written)))
  first <- as.integer(substr(written, 1, 2))
  second <- as.integer(substr(written, 4, 5))
  month_first <- exchanged & first <= 12L
  date <- as.Date(sprintf("%s-%02d-%02d", substr(written, 7, 10),
                          ifelse(month_first, first, second), ifelse(month_first, second, first)),
                  format = "%Y-%m-%d")
  if (anyNA(date)) stop("Dates that are not days of the calendar: ",
                        paste(utils::head(written[is.na(date)], 5), collapse = ", "), call. = FALSE)
  date
}

# ---- Daily counts and rates of deaths ----------------------------------------

# Days with far fewer events than the days around them, as when part of the
# records of a day is missing from a file.
#   n: the counts of consecutive days, one per day
#   window: odd number of days of the window centred on each day
#   level: probability of flagging at least one day by chance when the counts
#          follow a Poisson distribution
# The count expected on a day is the median of the other days of its window
# (the window is shorter at both ends of the series). Returns one row per day:
# `expected`, `ratio` (n / expected), `p_low` (probability of n or fewer events
# for a Poisson variable with mean `expected`) and `deficit`, TRUE when p_low
# is below level / number of days (Bonferroni).
flag_deficit_days <- function(n, window, level) {
  stopifnot(is.numeric(n), !anyNA(n), all(n >= 0), window %% 2 == 1, window >= 3,
            length(n) > window, level > 0, level < 1)
  half <- (window - 1) / 2
  expected <- vapply(seq_along(n), function(i) {
    around <- setdiff(max(1, i - half):min(length(n), i + half), i)
    stats::median(n[around])
  }, numeric(1))
  stopifnot(all(expected > 0))
  p_low <- stats::ppois(n, expected)
  data.table::data.table(expected = expected, ratio = n / expected, p_low = p_low,
                         deficit = p_low < level / length(n))
}

# Rate of a count that follows a Poisson distribution, per person, with its
# exact interval (Garwood, 1936): c(rate, lower, upper).
poisson_rate <- function(deaths, population, conf_level) {
  stopifnot(length(deaths) == 1, length(population) == 1, !is.na(deaths), deaths >= 0,
            !is.na(population), population > 0, conf_level > 0, conf_level < 1)
  alpha <- 1 - conf_level
  c(rate = deaths / population,
    lower = if (deaths == 0) 0 else stats::qchisq(alpha / 2, 2 * deaths) / (2 * population),
    upper = stats::qchisq(1 - alpha / 2, 2 * (deaths + 1)) / (2 * population))
}

# Directly standardised rate, per person, with the interval of Fay and Feuer
# (1997), which is the exact Poisson interval when there is one age band:
# c(rate, lower, upper).
#   deaths, population: of the group, by age band
#   standard: the standard population, by the same age bands
# The rate is the sum over the bands of weight x deaths / population, where
# the weights are the shares of the standard population.
standardised_rate <- function(deaths, population, standard, conf_level) {
  stopifnot(length(deaths) == length(population), length(deaths) == length(standard),
            length(deaths) > 0, !anyNA(deaths), !anyNA(population), !anyNA(standard),
            all(deaths >= 0), all(population > 0), all(standard > 0),
            conf_level > 0, conf_level < 1)
  alpha <- 1 - conf_level
  weight <- standard / sum(standard) / population        # of one death of each band
  rate <- sum(weight * deaths)
  variance <- sum(weight^2 * deaths)
  largest <- max(weight)
  lower <- if (rate == 0) 0 else {
    variance / (2 * rate) * stats::qchisq(alpha / 2, 2 * rate^2 / variance)
  }
  upper <- (variance + largest^2) / (2 * (rate + largest)) *
    stats::qchisq(1 - alpha / 2, 2 * (rate + largest)^2 / (variance + largest^2))
  c(rate = rate, lower = lower, upper = upper)
}

# Share of a count in a total, with its exact interval (Clopper and Pearson,
# 1934): c(share, lower, upper).
exact_share <- function(part, total, conf_level) {
  stopifnot(length(part) == 1, length(total) == 1, !is.na(part), !is.na(total), total > 0,
            part >= 0, part <= total, conf_level > 0, conf_level < 1)
  alpha <- 1 - conf_level
  c(share = part / total,
    lower = if (part == 0) 0 else stats::qbeta(alpha / 2, part, total - part + 1),
    upper = if (part == total) 1 else stats::qbeta(1 - alpha / 2, part + 1, total - part))
}

# ---- Case-crossover design --------------------------------------------------

# Time-stratified referent selection. For each death (id, com, date) the
# referent days are all days of the same calendar year, month and day of the
# week (three or four control days besides the day of death). Returns one row
# per death and referent day: id, com, case_date, date, case (1 = day of death).
build_case_crossover <- function(deaths) {
  stopifnot(all(c("id", "com", "date") %in% names(deaths)),
            anyDuplicated(deaths$id) == 0, !anyNA(deaths$date))
  d <- deaths[, .(id, com, case_date = date)]
  d[, `:=`(yr = data.table::year(case_date), mo = data.table::month(case_date),
           wd = data.table::wday(case_date))]
  calendar <- data.table::data.table(
    date = seq(min(d$case_date) - 31, max(d$case_date) + 31, by = "day")
  )
  calendar[, `:=`(yr = data.table::year(date), mo = data.table::month(date),
                  wd = data.table::wday(date))]
  cc <- calendar[d, on = .(yr, mo, wd), allow.cartesian = TRUE]
  cc[, case := as.integer(date == case_date)]
  per_id <- cc[, .(n = .N, cases = sum(case)), by = id]
  stopifnot(all(per_id$cases == 1), all(per_id$n %in% 4:5))
  data.table::setorder(cc, id, date)
  cc[, .(id, com, case_date, date, case)]
}

# Exposure of `lag` days before each date, for the listed variables.
# Returns com, date and one column per variable named <variable>_lag<k>.
lagged_exposure <- function(exposure, variables, lags) {
  stopifnot(anyDuplicated(exposure[, .(com, date)]) == 0)
  out <- exposure[, .(com, date)]
  for (k in lags) {
    shifted <- exposure[, c("com", "date", variables), with = FALSE]
    shifted[, date := date + k]
    data.table::setnames(shifted, variables, paste0(variables, "_lag", k))
    out <- merge(out, shifted, by = c("com", "date"), all.x = TRUE)
  }
  out[]
}

# Whether a value differs between the days of each set. A death tells
# something about an exposure only when the exposure is not the same on all
# its referent days: the conditional likelihood of a set of days with one
# value does not depend on the coefficient.
#   value: one value per day; set: the set of referent days each day belongs to
# Returns one row per set, sorted: `set`, `days`, and `varies` (TRUE or FALSE;
# NA when a day of the set has no value).
varies_within <- function(value, set) {
  stopifnot(length(value) == length(set), length(set) > 0, !anyNA(set))
  d <- data.table::data.table(value = value, set = set)
  d[, .(days = .N, varies = if (anyNA(value)) NA else data.table::uniqueN(value) > 1), keyby = set]
}

# ---- Conditional logistic regression ----------------------------------------

# Collapse an individual case-crossover dataset to one row per municipality,
# day of death and referent day, with the number of deaths as weight. Deaths
# of the same municipality and day share their referent days and exposures, so
# the weighted fit equals the fit on the individual records.
collapse_case_crossover <- function(cc) {
  out <- cc[, .(n_deaths = .N), by = .(com, case_date, date, case)]
  out[, stratum := .GRP, by = .(com, case_date)]
  out[]
}

# Conditional logistic regression for the collapsed dataset. `terms` are the
# right-hand-side terms; rows with a missing value in any of them drop the
# whole stratum, so that every stratum keeps its day of death.
fit_conditional_logit <- function(data, terms) {
  vars <- all.vars(stats::as.formula(paste("~", paste(terms, collapse = " + "))))
  complete <- stats::complete.cases(data[, vars, with = FALSE])
  keep <- data[, .(ok = all(complete[.I])), by = stratum][ok == TRUE, stratum]
  d <- data[stratum %in% keep]
  d[, time_one := 1]
  # Surv() and strata() are found through the attached survival package
  stopifnot("package:survival" %in% search())
  model_formula <- stats::as.formula(paste(
    "Surv(time_one, case) ~", paste(terms, collapse = " + "), "+ strata(stratum)"
  ))
  fit <- survival::coxph(model_formula, data = d, weights = n_deaths, ties = "breslow")
  fit$n_deaths <- d[case == 1, sum(n_deaths)]
  fit
}

# Odds ratios with Wald confidence intervals from a fitted model.
odds_ratios <- function(fit, conf_level) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  beta <- stats::coef(fit)
  se <- sqrt(diag(stats::vcov(fit)))
  data.table::data.table(
    term = names(beta), log_or = beta, se = se,
    or = exp(beta), or_low = exp(beta - z * se), or_high = exp(beta + z * se),
    p_value = 2 * stats::pnorm(-abs(beta / se))
  )
}

# Additive interaction between two binary exposures from the log odds ratios
# of the three exposed categories (E10, E01, E11, in that order) and their
# covariance matrix. Standard errors by the delta method; the interval of the
# synergy index is built on the log scale and is only defined when both the
# joint excess and the sum of the single excesses are positive.
#   REOI = OR11 - OR10 - OR01 + 1
#   AP   = REOI / OR11
#   S    = (OR11 - 1) / ((OR10 - 1) + (OR01 - 1))
additive_interaction <- function(log_or, covariance, conf_level) {
  stopifnot(length(log_or) == 3, all(dim(covariance) == 3))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  or10 <- exp(log_or[[1]])
  or01 <- exp(log_or[[2]])
  or11 <- exp(log_or[[3]])
  se_of <- function(gradient) sqrt(drop(t(gradient) %*% covariance %*% gradient))

  reoi <- or11 - or10 - or01 + 1
  se_reoi <- se_of(c(-or10, -or01, or11))
  ap <- reoi / or11
  se_ap <- se_of(c(-or10 / or11, -or01 / or11, (or10 + or01 - 1) / or11))
  single_excess <- or10 + or01 - 2
  joint_excess <- or11 - 1
  synergy <- joint_excess / single_excess
  if (joint_excess > 0 && single_excess > 0) {
    se_log_s <- se_of(c(-or10 / single_excess, -or01 / single_excess, or11 / joint_excess))
    s_low <- exp(log(synergy) - z * se_log_s)
    s_high <- exp(log(synergy) + z * se_log_s)
  } else {
    s_low <- NA_real_
    s_high <- NA_real_
  }
  data.table::data.table(
    measure = c("REOI", "AP", "S"),
    estimate = c(reoi, ap, synergy),
    low = c(reoi - z * se_reoi, ap - z * se_ap, s_low),
    high = c(reoi + z * se_reoi, ap + z * se_ap, s_high),
    null_value = c(0, 0, 1)
  )
}

# Cochran's Q test of the homogeneity of independent estimates, such as the
# log odds ratios of groups of deaths that do not overlap. Each estimate is
# set against their mean weighted by the inverse of the variance:
#   pooled = sum(b_i / se_i^2) / sum(1 / se_i^2)
#   Q      = sum((b_i - pooled)^2 / se_i^2)
# When the groups share one value, Q follows a chi-squared distribution with
# (groups - 1) degrees of freedom. With two groups Q is the square of the z
# statistic of their difference. Returns one row: groups, pooled, q, df and
# p_value; with fewer than two estimates the test is not defined and the row
# has missing values.
heterogeneity_q <- function(estimate, se) {
  stopifnot(length(estimate) == length(se), !anyNA(estimate), !anyNA(se), all(se > 0))
  groups <- length(estimate)
  if (groups < 2) {
    return(data.table::data.table(groups = groups, pooled = NA_real_, q = NA_real_,
                                  df = NA_integer_, p_value = NA_real_))
  }
  weight <- 1 / se^2
  pooled <- sum(weight * estimate) / sum(weight)
  q <- sum(weight * (estimate - pooled)^2)
  data.table::data.table(groups = groups, pooled = pooled, q = q, df = groups - 1L,
                         p_value = stats::pchisq(q, groups - 1, lower.tail = FALSE))
}

# ---- Model datasets ---------------------------------------------------------

# Rows of the case-crossover dataset for an outcome and a subgroup. `subgroup`
# is "all", one of the age labels, "male" or "female".
select_case_rows <- function(cc, outcome, subgroup, age_labels) {
  stopifnot(outcome %in% names(cc), subgroup %in% c("all", age_labels, "male", "female"))
  rows <- cc[[outcome]] == TRUE
  if (subgroup %in% age_labels) rows <- rows & cc$age_group == subgroup
  if (subgroup %in% c("male", "female")) rows <- rows & cc$sex == subgroup
  rows & !is.na(rows)
}

# Collapsed dataset of an outcome and a subgroup, with the position of each
# referent day in the table of lagged exposures (column exposure_row).
prepare_model_data <- function(cc, lagged, outcome, subgroup, age_labels) {
  collapsed <- collapse_case_crossover(cc[select_case_rows(cc, outcome, subgroup, age_labels)])
  collapsed[, exposure_row := lagged[collapsed, on = .(com, date), which = TRUE]]
  stopifnot(!anyNA(collapsed$exposure_row))
  collapsed
}

# Attach one heatwave definition and one ozone flag at a lag, and the three
# exposed categories of the compound exposure. Only the strata where both are
# known on every referent day are kept.
#   hw, oz   heatwave and high-ozone indicators
#   e10      heatwave only        e01   high ozone only        e11   both
attach_compound_exposure <- function(collapsed, lagged, heatwave, ozone_flag, lag) {
  d <- data.table::copy(collapsed)
  d[, hw := lagged[[paste0(heatwave, "_lag", lag)]][exposure_row]]
  d[, oz := lagged[[paste0(ozone_flag, "_lag", lag)]][exposure_row]]
  complete <- d[, .(ok = !anyNA(hw) && !anyNA(oz)), by = stratum][ok == TRUE, stratum]
  d <- d[stratum %in% complete]
  d[, `:=`(e10 = as.integer(hw == 1 & oz == 0), e01 = as.integer(hw == 0 & oz == 1),
           e11 = as.integer(hw == 1 & oz == 1))]
  d
}

# Deaths by exposure category on the day of death (lagged as attached)
category_deaths <- function(d) {
  d[case == 1, .(deaths = sum(n_deaths), deaths_e00 = sum(n_deaths[hw == 0 & oz == 0]),
                 deaths_e10 = sum(n_deaths[e10 == 1]), deaths_e01 = sum(n_deaths[e01 == 1]),
                 deaths_e11 = sum(n_deaths[e11 == 1]))]
}

# Compound model (reference E00): odds ratios of E10, E01 and E11, additive
# interaction and multiplicative interaction OR11 / (OR10 x OR01). `adjust`
# adds further terms to the model; the three category terms stay first.
compound_results <- function(d, conf_level, adjust = character(0)) {
  categories <- c("e10", "e01", "e11")
  fit <- fit_conditional_logit(d, c(categories, adjust))
  or <- odds_ratios(fit, conf_level)
  beta <- stats::coef(fit)[categories]
  covariance <- stats::vcov(fit)[categories, categories]
  interaction <- additive_interaction(beta, covariance, conf_level)
  # Multiplicative interaction on the log scale
  g <- c(-1, -1, 1)
  log_ratio <- sum(g * beta)
  se_ratio <- sqrt(drop(t(g) %*% covariance %*% g))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  interaction <- rbind(interaction, data.table::data.table(
    measure = "multiplicative ratio", estimate = exp(log_ratio),
    low = exp(log_ratio - z * se_ratio), high = exp(log_ratio + z * se_ratio), null_value = 1
  ))
  list(or = or, interaction = interaction, fit = fit)
}

# Whether the compound model of a dataset can be fitted and read. `counts` is
# the row of category_deaths().
#   estimable       every exposed category has deaths on the day of death: a
#                   category without deaths has no odds ratio
#   enough_deaths   every exposed category has at least `min_deaths` deaths:
#                   the reports draw a fit only then (scenarios:
#                   min_deaths_per_category of config/config.yml)
compound_flags <- function(counts, min_deaths) {
  stopifnot(nrow(counts) == 1, all(c("deaths_e10", "deaths_e01", "deaths_e11") %in% names(counts)),
            min_deaths >= 1)
  cells <- unlist(counts[, c("deaths_e10", "deaths_e01", "deaths_e11"), with = FALSE])
  data.table::data.table(estimable = all(cells > 0), enough_deaths = all(cells >= min_deaths))
}

# The compound model where it can be fitted: compound_results() for a cause
# or a group of deaths that may be too small for it. A category without
# deaths has no odds ratio, and with very few deaths the fit can fail or
# return estimates that are not finite: the answer then says that the model is
# not estimable, and why, instead of stopping the script. Returns a list:
#   counts         category_deaths() of the dataset
#   flags          compound_flags(); estimable is FALSE when the model failed
#   result         compound_results(), only when the model is estimable
#   fit_warnings   the warnings of the fit, or why it is not estimable
try_compound <- function(d, conf_level, min_deaths, adjust = character(0)) {
  categories <- c("e10", "e01", "e11")
  counts <- category_deaths(d)
  flags <- compound_flags(counts, min_deaths)
  not_estimable <- function(why) {
    flags$estimable <- FALSE
    list(counts = counts, flags = flags, fit_warnings = why)
  }
  if (!flags$estimable) return(not_estimable("not estimable: a category without deaths"))
  logged <- tryCatch(with_warnings(compound_results(d, conf_level, adjust = adjust)),
                     error = function(e) conditionMessage(e))
  if (is.character(logged)) return(not_estimable(paste("not estimable:", logged)))
  result <- logged$value
  category_rows <- result$or[match(categories, result$or$term)]
  reoi <- result$interaction[result$interaction$measure == "REOI"]
  finite <- all(is.finite(c(category_rows$log_or, category_rows$se, reoi$estimate, reoi$low, reoi$high)))
  if (!finite) return(not_estimable("not estimable: estimates that are not finite"))
  list(counts = counts, flags = flags, result = result,
       fit_warnings = paste(unique(logged$warnings), collapse = " | "))
}

# Columns of the estimates in a row of compound_wide(), in their order
compound_wide_columns <- function() {
  c(as.vector(t(outer(c("or", "or_low", "or_high"), c("e01", "e10", "e11"), paste, sep = "_"))),
    as.vector(t(outer(c("estimate", "low", "high"), c("ap", "multiplicative_ratio", "reoi", "s"),
                      paste, sep = "_"))))
}

# One row with the results of the compound model of a dataset: the deaths of
# each category, whether the model is estimable and has enough deaths, the
# odds ratios and the interaction measures with their intervals, and the
# warnings of the fit. A model that is not estimable keeps its row, with the
# same columns and no estimates. `fitted`: the answer of try_compound() for
# the dataset, when the caller already has it.
compound_wide <- function(d, conf_level, min_deaths, fitted = try_compound(d, conf_level, min_deaths)) {
  head <- cbind(fitted$counts, fitted$flags)
  columns <- compound_wide_columns()
  if (!fitted$flags$estimable) {
    empty <- data.table::as.data.table(stats::setNames(rep(list(NA_real_), length(columns)), columns))
    return(cbind(head, empty, fit_warnings = fitted$fit_warnings))
  }
  or <- data.table::dcast(fitted$result$or[, c("term", "or", "or_low", "or_high"), with = FALSE],
                          . ~ term, value.var = c("or", "or_low", "or_high"))
  measures <- data.table::copy(fitted$result$interaction)
  measures[, measure := gsub(" ", "_", tolower(measure))]
  measures <- data.table::dcast(measures, . ~ measure, value.var = c("estimate", "low", "high"))
  or <- or[, setdiff(names(or), "."), with = FALSE]
  measures <- measures[, setdiff(names(measures), "."), with = FALSE]
  stopifnot(identical(c(names(or), names(measures)), columns))
  cbind(head, or, measures, fit_warnings = fitted$fit_warnings)
}

# ---- Continuous exposures and linear combinations ---------------------------

# Percentile (0 to 100) of each value within the reference distribution of
# its municipality: 100 x the share of reference values at or below it.
# `reference` has the columns com and value.
local_percentile <- function(value, com, reference) {
  stopifnot(length(value) == length(com), all(c("com", "value") %in% names(reference)),
            !anyNA(reference$value), all(unique(com) %in% reference$com))
  out <- rep(NA_real_, length(value))
  for (code in unique(com)) {
    rows <- which(com == code)
    out[rows] <- 100 * stats::ecdf(reference$value[reference$com == code])(value[rows])
  }
  out
}

# Natural cubic spline basis with explicit knots (no knot is chosen from the
# data), as a matrix with columns <prefix>1, <prefix>2, ...
spline_basis <- function(x, knots, boundary, prefix) {
  stopifnot(length(boundary) == 2, all(knots > boundary[1]), all(knots < boundary[2]))
  basis <- splines::ns(x, knots = knots, Boundary.knots = boundary)
  colnames(basis) <- paste0(prefix, seq_len(ncol(basis)))
  basis
}

# Odds ratios of linear combinations of coefficients. Each row of `weights`
# is one combination; its columns are named after the coefficients it uses.
combine_coefficients <- function(fit, weights, conf_level) {
  terms <- colnames(weights)
  stopifnot(!is.null(terms), all(terms %in% names(stats::coef(fit))))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  beta <- stats::coef(fit)[terms]
  covariance <- stats::vcov(fit)[terms, terms, drop = FALSE]
  estimate <- drop(weights %*% beta)
  se <- sqrt(rowSums((weights %*% covariance) * weights))
  data.table::data.table(
    log_or = estimate, se = se, or = exp(estimate),
    or_low = exp(estimate - z * se), or_high = exp(estimate + z * se)
  )
}

# ---- Models of daily counts and choice between models -----------------------

# Conditional Poisson regression of daily counts (Armstrong, Gasparrini and
# Tobias, 2014). Given the total of its stratum, the counts of the days of a
# stratum follow a multinomial distribution with probabilities proportional to
# exp(x'b), so the level of each stratum drops out of the likelihood:
#   log L(b) = sum over the days t of  y_t log( exp(x_t'b) / sum_s exp(x_s'b) ),
# with s over the days of the stratum of t. With one stratum per municipality,
# year, month and day of the week this is the conditional logistic regression
# of the time-stratified case-crossover design: it gives the coefficients and
# the standard errors of fit_conditional_logit().
#   y         events of each day (whole numbers)
#   X         matrix with one row per day and one named column per term; it may
#             have no column (the model without terms)
#   stratum   stratum of each day
# A stratum where a day has a missing value in X is left out whole, as in
# fit_conditional_logit(), and so is a stratum without events, which carries no
# information. Newton-Raphson from zero, with the step halved while the
# log-likelihood falls; an error if it does not converge.
# Returns a list:
#   coefficients   named
#   covariance     inverse of the information: not multiplied by the dispersion
#   loglik         log-likelihood at the estimate; loglik_null, at zero
#   dispersion     Pearson chi-squared over (days - strata - terms)
#   events, days, strata   of the strata that were used
#   iterations
fit_conditional_poisson <- function(y, X, stratum, tolerance = 1e-10, max_iterations = 50) {
  X <- as.matrix(X)
  stopifnot(length(y) == nrow(X), length(stratum) == nrow(X), !anyNA(y), all(y >= 0),
            all(y == round(y)), !anyNA(stratum), ncol(X) == 0 || !is.null(colnames(X)))
  incomplete <- unique(stratum[!stats::complete.cases(X)])
  events_of <- rowsum(y, stratum)
  without_events <- rownames(events_of)[events_of[, 1] == 0]
  use <- !(stratum %in% incomplete) & !(as.character(stratum) %in% without_events)
  stopifnot(any(use))
  y <- y[use]
  X <- X[use, , drop = FALSE]
  group <- match(stratum[use], unique(stratum[use]))
  events <- drop(rowsum(y, group))                      # of each stratum, in the order of `group`
  positive <- y > 0
  # Probability of each day within its stratum, and the log-likelihood (minus
  # infinity when a step went so far that a day with events has probability zero)
  at <- function(beta) {
    eta <- drop(X %*% beta)
    weight <- exp(eta - max(eta))
    probability <- weight / drop(rowsum(weight, group))[group]
    possible <- all(is.finite(probability)) && all(probability[positive] > 0)
    list(probability = probability,
         loglik = if (possible) sum(y[positive] * log(probability[positive])) else -Inf)
  }
  # Information: sum over the strata of n_s (sum_t p_t x_t x_t' - m_s m_s'), m_s = sum_t p_t x_t
  information_at <- function(probability) {
    stratum_mean <- rowsum(probability * X, group)
    crossprod(X * (events[group] * probability), X) - crossprod(stratum_mean * events, stratum_mean)
  }
  beta <- stats::setNames(numeric(ncol(X)), colnames(X))
  current <- at(beta)
  loglik_null <- current$loglik
  iterations <- 0L
  converged <- ncol(X) == 0
  while (!converged && iterations < max_iterations) {
    iterations <- iterations + 1L
    score <- drop(crossprod(X, y - events[group] * current$probability))
    step <- solve(information_at(current$probability), score)
    candidate <- at(beta + step)
    while (candidate$loglik < current$loglik - 1e-9 * abs(current$loglik) &&
           max(abs(step)) >= tolerance) {
      step <- step / 2
      candidate <- at(beta + step)
    }
    beta <- beta + step
    current <- candidate
    converged <- max(abs(step)) < tolerance
  }
  if (!converged || !is.finite(current$loglik)) {
    stop("fit_conditional_poisson: no convergence in ", max_iterations, " iterations.", call. = FALSE)
  }
  covariance <- if (ncol(X) == 0) matrix(0, 0, 0) else solve(information_at(current$probability))
  dimnames(covariance) <- list(colnames(X), colnames(X))
  expected <- events[group] * current$probability
  list(coefficients = beta, covariance = covariance, loglik = current$loglik,
       loglik_null = loglik_null,
       dispersion = sum((y - expected)^2 / expected) / (length(y) - length(events) - ncol(X)),
       events = sum(y), days = length(y), strata = length(events), iterations = iterations)
}

# Terms that model time in a daily series made of separate seasons (the warm
# seasons of the study): for each run of consecutive days, an indicator and a
# natural cubic spline of the day within the run, with `df_per_month` degrees
# of freedom for each calendar month the run touches and knots at equal
# distances. With one degree of freedom the spline is a straight line.
#   date   the days, in increasing order and without repeats
# Returns a matrix with one row per day; the columns of a run are zero outside
# it. Its attribute "seasons" lists the runs: first and last day, days, months
# and degrees of freedom; "season" gives the run of each day.
season_time_basis <- function(date, df_per_month) {
  stopifnot(inherits(date, "Date"), !anyNA(date), all(diff(date) >= 1),
            length(df_per_month) == 1, df_per_month > 0)
  run <- cumsum(c(TRUE, diff(date) > 1))
  seasons <- data.table::rbindlist(lapply(unique(run), function(r) {
    rows <- which(run == r)
    months <- data.table::uniqueN(format(date[rows], "%Y-%m"))
    data.table::data.table(season = r, first_day = date[rows[1]], last_day = date[rows[length(rows)]],
                           days = length(rows), months = months,
                           time_df = max(1L, as.integer(round(months * df_per_month))))
  }))
  stopifnot(all(seasons$days > seasons$time_df + 1))
  blocks <- lapply(seasons$season, function(r) {
    rows <- which(run == r)
    n <- length(rows)
    df <- seasons$time_df[seasons$season == r]
    day <- seq_len(n)
    spline <- if (df == 1) {
      matrix((day - mean(day)) / n, ncol = 1)
    } else {
      splines::ns(day, knots = 1 + (n - 1) * seq_len(df - 1) / df, Boundary.knots = c(1, n))
    }
    out <- matrix(0, length(date), 1 + df,
                  dimnames = list(NULL, c(sprintf("season%d", r), sprintf("season%d_t%d", r, seq_len(df)))))
    out[rows, ] <- cbind(1, spline)
    out
  })
  basis <- do.call(cbind, blocks)
  attr(basis, "seasons") <- seasons
  attr(basis, "season") <- run
  basis
}

# Quasi-Poisson regression of the daily deaths of one municipality on the
# exposed categories and on other terms: the first stage of the two-stage
# time-series model (Hu and others, 2025),
#   log E(Y_t) = sum over the categories c of b_c E_c,t + z_t'g ,   Var(Y_t) = phi E(Y_t)
#   y          deaths of each day
#   exposure   matrix of indicators (0 or 1) with one named column per category;
#              it may have no column (the model without exposure)
#   base       matrix of the other terms z, the intercept among them
#   start      starting values for the coefficients of `base`, or NULL
# A category without days has no coefficient. A category with days and no
# deaths has a coefficient of minus infinity: its days are fitted exactly and
# add nothing to the deviance, so the model is fitted on the other days and one
# parameter is counted for the category.
# Returns a list:
#   estimable      whether every category has deaths, and so a finite coefficient
#   coefficients, covariance   of the categories, the covariance multiplied by
#                  the dispersion; NULL when not estimable
#   base_coefficients          of `base` (NA for a term that is not identified)
#   deviance, parameters       parameters counts the categories at minus infinity
#   dispersion     Pearson chi-squared over the residual degrees of freedom
fit_first_stage <- function(y, exposure, base, start) {
  exposure <- as.matrix(exposure)
  base <- as.matrix(base)
  stopifnot(length(y) == nrow(base), nrow(exposure) == nrow(base), !anyNA(y), !anyNA(exposure),
            !anyNA(base), all(exposure %in% c(0, 1)), ncol(exposure) == 0 || !is.null(colnames(exposure)),
            is.null(start) || length(start) == ncol(base))
  days <- colSums(exposure)
  deaths <- colSums(exposure * y)
  finite <- days > 0 & deaths > 0
  at_minus_infinity <- days > 0 & deaths == 0
  rows <- rowSums(exposure[, at_minus_infinity, drop = FALSE]) == 0
  design <- cbind(exposure[rows, finite, drop = FALSE], base[rows, , drop = FALSE])
  if (!is.null(start)) start <- c(rep(0, sum(finite)), ifelse(is.na(start), 0, start))
  fit <- stats::glm.fit(design, y[rows], family = stats::poisson(), start = start,
                        control = stats::glm.control(epsilon = 1e-10, maxit = 100))
  if (!fit$converged) stop("fit_first_stage: the quasi-Poisson fit did not converge.", call. = FALSE)
  fitted <- fit$fitted.values
  dispersion <- sum((y[rows] - fitted)^2 / fitted) / fit$df.residual
  estimable <- ncol(exposure) > 0 && all(finite)
  out <- list(estimable = estimable, coefficients = NULL, covariance = NULL,
              base_coefficients = fit$coefficients[sum(finite) + seq_len(ncol(base))],
              deviance = fit$deviance, parameters = fit$rank + sum(at_minus_infinity),
              dispersion = dispersion)
  if (estimable) {
    terms <- seq_len(ncol(exposure))
    identified <- seq_len(fit$rank)
    stopifnot(identical(fit$qr$pivot[terms], terms))       # the categories are identified
    unscaled <- chol2inv(fit$qr$qr[identified, identified, drop = FALSE])
    out$coefficients <- fit$coefficients[terms]
    out$covariance <- dispersion * unscaled[terms, terms, drop = FALSE]
    dimnames(out$covariance) <- list(colnames(exposure), colnames(exposure))
  }
  out
}

# Second stage of the two-stage model: the coefficients of the municipalities
# pooled by a multivariate random-effects meta-analysis (Gasparrini, Armstrong
# and Kenward, 2012),
#   b_m ~ N(b, S_m + Psi),
# with b_m and S_m the coefficients and the covariance matrix of municipality
# m, and Psi the covariance of the true coefficients between municipalities,
# without structure, estimated by restricted maximum likelihood with
# metafor::rma.mv() (Viechtbauer, 2010).
#   coefficients   list with one named vector per municipality, the same terms in each
#   covariances    list with their covariance matrices
# Returns a list: coefficients and covariance of the pooled coefficients b, tau
# (standard deviation of each coefficient between municipalities), q_p (p-value
# of Cochran's test of heterogeneity) and units (the municipalities pooled).
pool_coefficients <- function(coefficients, covariances) {
  terms <- names(coefficients[[1]])
  units <- length(coefficients)
  stopifnot(
    units >= 2, length(covariances) == units, length(terms) >= 2,
    all(vapply(coefficients, function(b) identical(names(b), terms) && !anyNA(b), logical(1))),
    all(vapply(covariances, function(S) all(dim(S) == length(terms)) && !anyNA(S), logical(1)))
  )
  data <- data.frame(estimate = unlist(coefficients, use.names = FALSE),
                     term = factor(rep(terms, units), levels = terms),
                     unit = factor(rep(seq_len(units), each = length(terms))))
  sampling <- metafor::bldiag(lapply(covariances, unname))
  fit <- metafor::rma.mv(yi = estimate, V = sampling, mods = ~ 0 + term, random = ~ term | unit,
                         struct = "UN", data = data, method = "REML")
  pooled <- stats::setNames(as.numeric(stats::coef(fit)), terms)
  covariance <- unname(stats::vcov(fit))
  dimnames(covariance) <- list(terms, terms)
  list(coefficients = pooled, covariance = covariance,
       tau = stats::setNames(sqrt(as.numeric(fit$tau2)), terms), q_p = fit$QEp, units = units)
}

# Akaike weights of a set of models, from an information criterion on the
# scale of the deviance (AIC, QAIC): with D_i = criterion_i - min(criterion),
#   w_i = exp(-D_i / 2) / sum_j exp(-D_j / 2)
# (Wagenmakers and Farrell, 2004).
akaike_weights <- function(criterion) {
  stopifnot(length(criterion) > 0, !anyNA(criterion))
  relative <- exp(-(criterion - min(criterion)) / 2)
  relative / sum(relative)
}

# Hausman specification test between two estimators of the same coefficients:
# `robust` stays consistent under weaker assumptions, and `efficient` has the
# smaller variance when its further assumptions hold. Under those assumptions
#   H = d' (V_robust - V_efficient)^-1 d ,   d = b_robust - b_efficient ,
# follows a chi-squared distribution with length(d) degrees of freedom
# (Hausman, 1978). H is only defined when the difference of the covariance
# matrices is positive definite, that is, when `efficient` is the more precise
# of the two for every combination of the coefficients; otherwise `defined` is
# FALSE and the statistic and the p-value are NA.
hausman_test <- function(robust, efficient, covariance_robust, covariance_efficient) {
  stopifnot(length(robust) == length(efficient), length(robust) > 0,
            all(dim(covariance_robust) == length(robust)),
            all(dim(covariance_efficient) == length(robust)))
  difference <- robust - efficient
  covariance <- covariance_robust - covariance_efficient
  eigenvalues <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE, only.values = TRUE)$values
  defined <- min(eigenvalues) > sqrt(.Machine$double.eps) * max(abs(eigenvalues))
  statistic <- if (defined) drop(t(difference) %*% solve(covariance, difference)) else NA_real_
  list(defined = defined, statistic = statistic, df = length(difference),
       p_value = if (defined) stats::pchisq(statistic, length(difference), lower.tail = FALSE) else NA_real_)
}

# The three models of deliverable 3 (script 33) for any set of daily deaths:
# the functions below fit them to the deaths of a cause, of an age group or of
# part of the study days (script 43).

# The days of the models of daily counts: one row per municipality and day, by
# municipality and then by date, every municipality with the same days (the
# warm seasons of the study). Returns what the three designs need besides the
# deaths and the exposure of each day:
#   days              com, date, year, month, weekday, and the strata
#                     stratum_weekday (municipality, year, month and day of the
#                     week: the time-stratified case-crossover design) and
#                     stratum_month (municipality, year and month: the case
#                     time series design)
#   codes, dates      the municipalities and the days
#   rows_of           the rows of each municipality
#   weekday           indicators of the day of the week, the first as reference;
#                     weekday_one, those of one municipality
#   time_terms        season_time_basis() of the days, for the two-stage design
#   covariate_terms   the terms of the covariates, one row per row of `days`,
#                     or NULL when no model takes covariates
daily_models_setting <- function(days, covariate_terms, time_df_per_month) {
  days <- data.table::copy(days[, .(com, date)])
  codes <- sort(unique(days$com))
  dates <- days[com == codes[1], date]
  stopifnot(inherits(days$date, "Date"), !anyNA(days$com), !anyNA(days$date),
            !is.unsorted(dates, strictly = TRUE), nrow(days) == length(codes) * length(dates),
            all(days$com == rep(codes, each = length(dates))),
            all(days$date == rep(dates, times = length(codes))),
            is.null(covariate_terms) ||
              (is.matrix(covariate_terms) && nrow(covariate_terms) == nrow(days) && !anyNA(covariate_terms)))
  days[, `:=`(year = data.table::year(date), month = data.table::month(date),
              weekday = data.table::wday(date))]
  days[, stratum_weekday := .GRP, by = .(com, year, month, weekday)]
  days[, stratum_month := .GRP, by = .(com, year, month)]
  weekday_levels <- sort(unique(days$weekday))
  weekday <- stats::model.matrix(~ factor(days$weekday, levels = weekday_levels))[, -1, drop = FALSE]
  colnames(weekday) <- paste0("weekday", weekday_levels[-1])
  rows_of <- split(seq_len(nrow(days)), days$com)
  weekday_one <- weekday[rows_of[[1]], , drop = FALSE]       # the same in every municipality
  time_terms <- season_time_basis(dates, time_df_per_month)
  stopifnot(qr(cbind(time_terms, weekday_one))$rank == ncol(time_terms) + ncol(weekday_one))
  list(days = days, codes = codes, dates = dates, rows_of = rows_of, weekday = weekday,
       weekday_one = weekday_one, time_terms = time_terms, covariate_terms = covariate_terms)
}

# One of the two conditional models of deliverable 3 for the deaths `y` of each
# day of a setting (fit_conditional_poisson()).
#   design     "case_crossover": strata of municipality, year, month and day of
#              the week, the conditional logistic regression of the plan written
#              for daily counts; "case_time_series": strata of municipality,
#              year and month, with the day of the week among the terms
#   E          matrix of the exposure terms, one row per day, or NULL for the
#              model without them
#   adjusted   whether the covariate terms of the setting enter
#   rows       the days used (logical, one per day)
daily_conditional_fit <- function(setting, design, y, E, adjusted, rows) {
  n_days <- nrow(setting$days)
  stopifnot(design %in% c("case_crossover", "case_time_series"), length(y) == n_days,
            is.null(E) || nrow(E) == n_days, is.logical(rows), length(rows) == n_days, !anyNA(rows),
            !adjusted || !is.null(setting$covariate_terms))
  Z <- if (adjusted) setting$covariate_terms
  if (design == "case_crossover") {
    X <- cbind(E, Z)
    stratum <- setting$days$stratum_weekday
  } else {
    X <- cbind(E, setting$weekday, Z)
    stratum <- setting$days$stratum_month
  }
  if (is.null(X)) X <- matrix(0, n_days, 0)
  fit_conditional_poisson(y[rows], X[rows, , drop = FALSE], stratum[rows])
}

# First stage of the two-stage model of deliverable 3: fit_first_stage() for
# each municipality of a setting, with the time terms, the day of the week and,
# when `adjusted`, the covariate terms.
#   E       matrix of the exposure terms, or NULL for the model without them
#   keep    the dates used (logical, one per date), the same in every
#           municipality; the time terms of a season without a date kept are
#           left out
#   start   the fits of the model without exposure, whose coefficients start
#           the iterations, or NULL
# Returns one fit per municipality, in the order of setting$codes.
daily_first_stage <- function(setting, y, E, adjusted, keep, start = NULL) {
  stopifnot(length(y) == nrow(setting$days), is.logical(keep), length(keep) == length(setting$dates),
            !anyNA(keep), any(keep), !adjusted || !is.null(setting$covariate_terms),
            is.null(start) || length(start) == length(setting$codes))
  lapply(seq_along(setting$codes), function(j) {
    rows <- setting$rows_of[[j]]
    base <- cbind(setting$time_terms, setting$weekday_one,
                  if (adjusted) setting$covariate_terms[rows, , drop = FALSE])
    base <- base[keep, , drop = FALSE]
    base <- base[, colSums(base != 0) > 0, drop = FALSE]
    rows <- rows[keep]
    exposure <- if (is.null(E)) matrix(0L, length(rows), 0) else E[rows, , drop = FALSE]
    fit_first_stage(y[rows], exposure, base,
                    start = if (!is.null(start)) start[[j]]$base_coefficients)
  })
}

# Second stage: the coefficients `terms` of the municipalities where every term
# of the first stage is estimable, pooled by pool_coefficients(). The warnings
# of the meta-analysis are returned in `warnings`.
pool_municipalities <- function(fits, terms) {
  estimable <- Filter(function(fit) fit$estimable, fits)
  logged <- with_warnings(pool_coefficients(
    lapply(estimable, function(fit) fit$coefficients[terms]),
    lapply(estimable, function(fit) fit$covariance[terms, terms])
  ))
  c(logged$value, list(warnings = paste(unique(logged$warnings), collapse = " | ")))
}

# The columns that describe a fit of the three exposed categories: for e10, e01
# and e11 the log odds ratio, its standard error and the odds ratio with its
# interval, their covariances, and the measures of additive_interaction()
# (reoi, ap and s, each with _low and _high).
describe_categories <- function(beta, covariance, conf_level) {
  categories <- c("e10", "e01", "e11")
  stopifnot(all(categories %in% names(beta)), all(categories %in% rownames(covariance)),
            all(categories %in% colnames(covariance)))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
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

# One exposure in the models of deliverable 3, for the deaths `y` of each day
# of a setting.
#   E        matrix with the columns e10, e01 and e11 (0 or 1), one row per day
#   models   table with the columns design ("case_crossover", "two_stage" or
#            "case_time_series") and adjusted (whether the covariates enter):
#            the models to fit
#   keep     the dates used (logical, one per date of the setting), the same in
#            every municipality and in every model
#   null_two_stage   the first stage without exposure of these deaths and
#            dates, a list named "FALSE" and "TRUE" by `adjusted`: the fits of
#            daily_first_stage(), or the message of the error that stopped
#            them. A set that is missing is fitted here when it is needed.
#   strict   TRUE: a model that cannot be fitted stops with its error; FALSE:
#            its row says that it is not estimable, with the message in
#            fit_warnings (with a handful of deaths in a category the estimate
#            may not be finite)
# A conditional model has an estimate when every category has deaths on the
# dates kept; the two-stage model, which is fitted only then, when every
# municipality has deaths in the three categories, as its pooled estimate
# needs. Returns one row per model: the deaths of each category on the dates
# kept, municipalities_estimable, estimable, the dispersion and, with an
# estimate, the columns of describe_categories(); for the two-stage model also
# tau_e10, tau_e01, tau_e11 and heterogeneity_p of the pooling.
fit_daily_models <- function(setting, y, E, models, keep, conf_level, null_two_stage = list(),
                             strict = TRUE) {
  categories <- c("e10", "e01", "e11")
  n_municipalities <- length(setting$codes)
  stopifnot(identical(colnames(E), categories), length(y) == nrow(setting$days), nrow(E) == length(y),
            is.logical(keep), length(keep) == length(setting$dates), !anyNA(keep), any(keep),
            all(c("design", "adjusted") %in% names(models)), nrow(models) >= 1,
            all(models$design %in% c("case_crossover", "two_stage", "case_time_series")),
            is.logical(models$adjusted), !anyNA(models$adjusted),
            anyDuplicated(data.table::as.data.table(models)[, .(design, adjusted)]) == 0)
  # The value of a fit, or the message of its error when the fit is allowed to fail
  attempt <- function(expression) {
    if (strict) expression else tryCatch(expression, error = function(e) conditionMessage(e))
  }
  rows <- rep(keep, times = n_municipalities)
  if (anyNA(E[rows, ]) || anyNA(y[rows])) {
    stop("fit_daily_models: the deaths or the exposure of a day that is kept are not known.", call. = FALSE)
  }
  by_municipality <- rowsum(E[rows, , drop = FALSE] * y[rows], setting$days$com[rows])
  in_category <- colSums(by_municipality)
  label <- list(deaths = sum(y[rows]), deaths_e00 = sum(y[rows]) - sum(in_category),
                deaths_e10 = in_category[["e10"]], deaths_e01 = in_category[["e01"]],
                deaths_e11 = in_category[["e11"]],
                municipalities_estimable = sum(rowSums(by_municipality > 0) == length(categories)))
  in_all <- all(in_category > 0)
  in_every_municipality <- label$municipalities_estimable == n_municipalities
  # An estimate that is not finite is no estimate
  finite <- function(beta, covariance) all(is.finite(beta)) && all(is.finite(covariance))
  fitted <- lapply(seq_len(nrow(models)), function(k) {
    design <- models$design[k]
    adjusted <- models$adjusted[k]
    if (design != "two_stage") {
      row <- c(label, list(design = design, adjusted = adjusted, estimable = in_all))
      fit <- if (in_all) attempt(daily_conditional_fit(setting, design, y, E, adjusted, rows))
      if (is.list(fit)) {
        # Conditional logistic regression has no dispersion; the conditional
        # quasi-Poisson regression multiplies its covariance by it
        scale <- if (design == "case_crossover") 1 else fit$dispersion
        beta <- fit$coefficients[categories]
        covariance <- scale * fit$covariance[categories, categories]
        if (!finite(beta, covariance)) {
          fit <- "the estimate is not finite"
          if (strict) stop("fit_daily_models: ", fit, " (", design, ").", call. = FALSE)
        } else {
          row <- c(row, list(dispersion = fit$dispersion), describe_categories(beta, covariance, conf_level))
        }
      }
      if (is.character(fit)) {
        row$estimable <- FALSE
        row$fit_warnings <- fit
      }
      return(row)
    }
    row <- c(label, list(design = design, adjusted = adjusted, estimable = in_every_municipality))
    first <- if (in_every_municipality) {
      null <- null_two_stage[[as.character(adjusted)]]
      if (is.null(null)) null <- attempt(daily_first_stage(setting, y, NULL, adjusted, keep))
      if (is.character(null)) {
        paste("model without exposure:", null)
      } else {
        attempt(daily_first_stage(setting, y, E, adjusted, keep, start = null))
      }
    }
    pooled <- if (is.list(first)) attempt(pool_municipalities(first, categories))
    if (is.list(pooled) && !finite(pooled$coefficients, pooled$covariance)) {
      pooled <- "the pooled estimate is not finite"
      if (strict) stop("fit_daily_models: ", pooled, ".", call. = FALSE)
    }
    for (failed in Filter(is.character, list(first, pooled))) {
      row$estimable <- FALSE
      row$fit_warnings <- failed
    }
    if (is.list(first)) {
      dispersion <- vapply(first, `[[`, numeric(1), "dispersion")
      row <- c(row, list(dispersion = stats::median(dispersion), dispersion_min = min(dispersion),
                         dispersion_max = max(dispersion)))
      stopifnot(sum(vapply(first, `[[`, logical(1), "estimable")) == label$municipalities_estimable)
    }
    if (is.list(pooled)) {
      row <- c(row, describe_categories(pooled$coefficients, pooled$covariance, conf_level),
               list(tau_e10 = pooled$tau[["e10"]], tau_e01 = pooled$tau[["e01"]],
                    tau_e11 = pooled$tau[["e11"]], heterogeneity_p = pooled$q_p,
                    fit_warnings = pooled$warnings))
    }
    row
  })
  out <- data.table::rbindlist(fitted, fill = TRUE)
  # The same columns whatever the fits that have an estimate
  described <- c(paste0(rep(c("log_or_", "se_", "or_", "or_low_", "or_high_"), times = 3),
                        rep(categories, each = 5)),
                 "cov_e10_e01", "cov_e10_e11", "cov_e01_e11",
                 paste0(rep(c("reoi", "ap", "s"), each = 3), c("", "_low", "_high")))
  for (column in setdiff(c("dispersion", described), names(out))) out[, (column) := NA_real_]
  if (!"fit_warnings" %in% names(out)) out[, fit_warnings := NA_character_]
  out[]
}

# ---- Mortality burden -------------------------------------------------------

# Population projections of INE by municipality, year, sex and single year of
# age (long format, parquet). Returns com, year, sex, age and population for
# the listed municipalities and years. The last age, `open_age`, is an open
# group (that age or more).
read_population <- function(path, codes, years, open_age) {
  if (!requireNamespace("nanoparquet", quietly = TRUE)) {
    stop("Package 'nanoparquet' is needed to read the population file.", call. = FALSE)
  }
  raw <- data.table::as.data.table(nanoparquet::read_parquet(path))
  expected <- c("cut_region", "region", "cut_provincia", "provincia", "cut_comuna", "comuna",
                "edad", "año", "población", "género")
  stopifnot(identical(enc2utf8(names(raw)), enc2utf8(expected)))
  data.table::setnames(raw, c("cut_region", "region", "cut_provincia", "province", "com",
                              "municipality", "age", "year", "population", "sex"))
  sex_labels <- c(masculino = "male", femenino = "female")
  stopifnot(all(raw$sex %in% names(sex_labels)))
  out <- raw[com %in% codes & year >= years[1] & year <= years[2],
             .(com = as.integer(com), year = as.integer(year), sex = unname(sex_labels[sex]),
               age = as.integer(age), population)]
  stopifnot(
    setequal(unique(out$com), codes), all(years[1]:years[2] %in% out$year),
    max(out$age) == open_age, !anyNA(out$population), all(out$population >= 0),
    anyDuplicated(out[, .(com, year, sex, age)]) == 0
  )
  data.table::setorder(out, com, year, sex, age)
  out[]
}

# Deaths attributable to the exposed categories of the compound exposure.
#
# `cells` has one row per group, age group and category ("e10", "e01", "e11"):
#   expected   deaths expected on the exposed days at the baseline rate
#              (baseline deaths per day x number of exposed days)
#   observed   deaths observed on the exposed days
# `models` is a list named by age group; each element holds `beta`, the log
# odds ratios named e10, e01 and e11, and their `covariance`.
#
# For every group of `by`, each category and the three together ("any"):
#   excess        expected x (OR - 1), the formula of the analysis plan
#   attributable  observed x (OR - 1) / OR, the attributable fraction among
#                 the exposed applied to the deaths observed on exposed days
# Intervals by the delta method. Only the odds ratios carry uncertainty:
# baseline rates and death counts are taken as fixed. Models of different age
# groups are independent; the three odds ratios of one model are not.
attributable_deaths <- function(cells, models, by, conf_level) {
  categories <- c("e10", "e01", "e11")
  stopifnot(
    all(c("age_group", "category", "expected", "observed", by) %in% names(cells)),
    all(cells$category %in% categories), all(unique(cells$age_group) %in% names(models)),
    !anyNA(cells$expected), !anyNA(cells$observed)
  )
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  sums <- cells[, .(expected = sum(expected), observed = sum(observed)),
                by = c(by, "age_group", "category")]
  one_group <- function(g) {
    data.table::rbindlist(lapply(c(categories, "any"), function(target) {
      include <- as.numeric(categories %in% (if (target == "any") categories else target))
      total <- c(expected = 0, observed = 0, excess = 0, attributable = 0,
                 var_excess = 0, var_attributable = 0)
      for (age in unique(g$age_group)) {
        beta <- models[[age]]$beta[categories]
        covariance <- models[[age]]$covariance[categories, categories]
        stopifnot(!anyNA(beta), !anyNA(covariance))
        or <- exp(beta)
        rows <- g[age_group == age]
        expected <- stats::setNames(numeric(3), categories)
        observed <- expected
        expected[rows$category] <- rows$expected
        observed[rows$category] <- rows$observed
        gradient_excess <- include * expected * or          # d/d beta of expected x (OR - 1)
        gradient_attributable <- include * observed / or    # d/d beta of observed x (1 - 1/OR)
        total <- total + c(
          sum(include * expected), sum(include * observed),
          sum(include * expected * (or - 1)), sum(include * observed * (1 - 1 / or)),
          drop(t(gradient_excess) %*% covariance %*% gradient_excess),
          drop(t(gradient_attributable) %*% covariance %*% gradient_attributable)
        )
      }
      data.table::data.table(
        category = target, expected = total[["expected"]], observed = total[["observed"]],
        excess = total[["excess"]],
        excess_low = total[["excess"]] - z * sqrt(total[["var_excess"]]),
        excess_high = total[["excess"]] + z * sqrt(total[["var_excess"]]),
        attributable = total[["attributable"]],
        attributable_low = total[["attributable"]] - z * sqrt(total[["var_attributable"]]),
        attributable_high = total[["attributable"]] + z * sqrt(total[["var_attributable"]])
      )
    }))
  }
  if (length(by) == 0) return(one_group(sums))
  # One call per group, keeping every column so that `by` may include age_group
  groups <- unique(sums[, by, with = FALSE])
  data.table::rbindlist(lapply(seq_len(nrow(groups)), function(i) {
    cbind(groups[i], one_group(sums[groups[i], on = by]))
  }))
}

# Days of each municipality and year in each exposed category of the compound
# exposure, with the deaths of those days and the deaths expected on them at
# the rate of the days with neither exposure of the same municipality and year.
# `daily` has one row per municipality and day:
#   com, date   municipality and day
#   year        calendar year of the day
#   category    "e00" (neither), "e10", "e01", "e11", or NA when the exposure
#               of the day is not known
#   deaths      deaths of the day
# Returns one row per municipality, year and exposed category (every
# combination, with zero days where there are none):
#   days, observed          days in the category and their deaths
#   reference_days,
#   reference_deaths        days with neither exposure and their deaths
#   expected                reference_deaths / reference_days x days
#   deaths_no_category      deaths on the days without a category, all the
#                           municipalities and years together
# A municipality and year without a day with neither exposure has no baseline
# rate, and the function stops.
burden_cells <- function(daily) {
  categories <- c("e10", "e01", "e11")
  stopifnot(
    all(c("com", "date", "year", "category", "deaths") %in% names(daily)),
    all(daily$category %in% c("e00", categories, NA)), !anyNA(daily$deaths),
    all(daily$deaths >= 0), !anyNA(daily$com), !anyNA(daily$year),
    anyDuplicated(daily[, .(com, date)]) == 0
  )
  counts <- daily[!is.na(category), .(days = .N, observed = sum(deaths)),
                  by = .(com, year, category)]
  reference <- counts[category == "e00", .(com, year, reference_days = days,
                                           reference_deaths = observed)]
  out <- merge(data.table::CJ(com = sort(unique(daily$com)), year = sort(unique(daily$year)),
                              category = categories),
               counts, by = c("com", "year", "category"), all.x = TRUE)
  out[is.na(days), `:=`(days = 0L, observed = 0L)]
  out <- merge(out, reference, by = c("com", "year"), all.x = TRUE)
  if (anyNA(out$reference_days)) {
    stop("Municipalities and years without a day with neither exposure, so without a baseline ",
         "rate: ", nrow(unique(out[is.na(reference_days), .(com, year)])), call. = FALSE)
  }
  out[, expected := reference_deaths / reference_days * days]
  no_category <- daily[is.na(category), sum(deaths)]
  out[, deaths_no_category := no_category]
  data.table::setorder(out, com, year, category)
  out[]
}

# Burden of one model with one odds ratio per category, for cells that are not
# split by age: attributable_deaths() with the days of each category.
#   cells        the table of burden_cells()
#   beta         log odds ratios named e10, e01 and e11; NULL for a model that
#                is not estimable
#   covariance   their covariance matrix
# Returns one row per category and one for the three together ("any"), with
# the days in the category (exposure_days). With beta = NULL the days and the
# deaths expected and observed are kept and the estimates are missing.
model_burden <- function(cells, beta, covariance, conf_level) {
  categories <- c("e10", "e01", "e11")
  cells <- data.table::copy(cells)
  cells[, age_group := "all"]
  exposed <- rbind(cells[, .(exposure_days = sum(days)), by = category],
                   cells[, .(category = "any", exposure_days = sum(days))])
  if (is.null(beta)) {
    out <- rbind(cells[, .(expected = sum(expected), observed = sum(observed)), by = category],
                 cells[, .(category = "any", expected = sum(expected), observed = sum(observed))])
    out <- out[match(c(categories, "any"), category)]
    out[, c("excess", "excess_low", "excess_high", "attributable", "attributable_low",
            "attributable_high") := NA_real_]
  } else {
    model <- list(all = list(beta = beta[categories], covariance = covariance[categories, categories]))
    out <- attributable_deaths(cells, model, character(0), conf_level)
  }
  merge(out, exposed, by = "category", sort = FALSE)
}

# Deaths of the days with both exposures, split by what they are attributed to.
# The excess odds of those days are the sum of the two single excesses and of
# the interaction:
#   OR11 - 1 = (OR10 - 1) + (OR01 - 1) + REOI
# so the excess deaths of the days with both, expected x (OR11 - 1), are
#   heatwave      expected x (OR10 - 1)
#   ozone         expected x (OR01 - 1)
#   interaction   expected x REOI
# and the attributable deaths among those observed, observed x (OR11 - 1) / OR11,
#   heatwave      observed x (OR10 - 1) / OR11
#   ozone         observed x (OR01 - 1) / OR11
#   interaction   observed x AP
# `expected` and `observed`: deaths expected at the baseline rate and deaths
# observed on the days with both exposures. `beta`: log odds ratios named e10,
# e01 and e11; `covariance`: their covariance matrix. Intervals by the delta
# method; only the odds ratios carry uncertainty.
compound_day_parts <- function(expected, observed, beta, covariance, conf_level) {
  categories <- c("e10", "e01", "e11")
  stopifnot(length(expected) == 1, length(observed) == 1, !is.na(expected), !is.na(observed),
            all(categories %in% names(beta)), all(categories %in% rownames(covariance)))
  beta <- beta[categories]
  covariance <- covariance[categories, categories]
  stopifnot(!anyNA(beta), !anyNA(covariance))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  or10 <- exp(beta[["e10"]])
  or01 <- exp(beta[["e01"]])
  or11 <- exp(beta[["e11"]])
  se_of <- function(gradient) sqrt(drop(t(gradient) %*% covariance %*% gradient))
  reoi <- or11 - or10 - or01 + 1
  parts <- list(
    heatwave = list(excess = or10 - 1, excess_gradient = c(or10, 0, 0),
                    fraction = (or10 - 1) / or11,
                    fraction_gradient = c(or10 / or11, 0, -(or10 - 1) / or11)),
    ozone = list(excess = or01 - 1, excess_gradient = c(0, or01, 0),
                 fraction = (or01 - 1) / or11,
                 fraction_gradient = c(0, or01 / or11, -(or01 - 1) / or11)),
    interaction = list(excess = reoi, excess_gradient = c(-or10, -or01, or11),
                       fraction = reoi / or11,
                       fraction_gradient = c(-or10 / or11, -or01 / or11, (or10 + or01 - 1) / or11)),
    total = list(excess = or11 - 1, excess_gradient = c(0, 0, or11),
                 fraction = (or11 - 1) / or11, fraction_gradient = c(0, 0, 1 / or11))
  )
  data.table::rbindlist(lapply(names(parts), function(name) {
    part <- parts[[name]]
    excess <- expected * part$excess
    se_excess <- expected * se_of(part$excess_gradient)
    attributable <- observed * part$fraction
    se_attributable <- observed * se_of(part$fraction_gradient)
    data.table::data.table(
      part = name, excess = excess, excess_low = excess - z * se_excess,
      excess_high = excess + z * se_excess, attributable = attributable,
      attributable_low = attributable - z * se_attributable,
      attributable_high = attributable + z * se_attributable
    )
  }))
}

# ---- Codebooks ----------------------------------------------------------------

# Description of a variable of the deaths dataset (Code/20), which the
# case-crossover dataset carries too.
#   cause_groups: mortality$cause_groups of config/config.yml
#   cause_names: the name of each cause group, in words
#   age_labels: mortality$age_labels
describe_death_variable <- function(name, cause_groups, cause_names, age_labels) {
  stopifnot(length(name) == 1, all(names(cause_groups) %in% names(cause_names)))
  if (name %in% names(cause_groups)) {
    return(sprintf("TRUE when the underlying cause is in the group %s (ICD-10 %s)",
                   cause_names[[name]], icd10_ranges_text(cause_groups[[name]])))
  }
  texts <- c(
    id = "Number of the death in the deaths dataset; the stratum of the case-crossover dataset",
    date = "Date of death",
    year = "Calendar year of death",
    com = "Municipality of residence, code (INE)",
    municipality = "Municipality of residence, name",
    sex = "Sex: female, male, or undetermined",
    age_years = "Age in completed years; 0 for an age recorded in months, days or hours",
    age_group = paste0("Age group of the analysis plan: ", paste(age_labels, collapse = ", ")),
    place = "Place of death: home, hospital or clinic, or other",
    icd10 = "Underlying cause of death, ICD-10 code of four characters",
    icd3 = "Underlying cause of death, ICD-10 category of three characters"
  )
  if (!name %in% names(texts)) stop("No codebook entry for column: ", name, call. = FALSE)
  texts[[name]]
}

# The values of a variable, as a codebook lists them: the range of a number or
# of a date, the rows that are TRUE, or the different values of a text
describe_values <- function(x) {
  if (all(is.na(x))) return("no value")
  if (is.logical(x)) return(sprintf("TRUE in %s rows", format(sum(x, na.rm = TRUE), big.mark = ",")))
  if (inherits(x, "Date")) return(paste(as.character(range(x, na.rm = TRUE)), collapse = " to "))
  if (is.numeric(x)) {
    return(paste(format(range(x, na.rm = TRUE), trim = TRUE, digits = 6), collapse = " to "))
  }
  present <- sort(unique(x[!is.na(x)]))
  if (length(present) <= 6) paste(present, collapse = "; ") else {
    sprintf("%s different values", format(length(present), big.mark = ","))
  }
}

# ---- Reports ----------------------------------------------------------------

# Puts a file of HTML into a report as it is. For a chunk with
# `results: asis`: the maps that a script wrote (Output/Figures/maps_*.html)
# and the code that paints them (docs/_maps.html).
raw_html <- function(file) {
  stopifnot(file.exists(file))
  cat("\n```{=html}\n", paste(readLines(file, encoding = "UTF-8", warn = FALSE), collapse = "\n"),
      "\n```\n", sep = "")
}

# ---- Housekeeping -----------------------------------------------------------

# Evaluate an expression and return its value together with the warning
# messages it raised, so that warnings are recorded instead of lost.
with_warnings <- function(expr) {
  messages <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = messages)
}

# Save the R session details next to a result, for reproducibility.
write_session_info <- function(path) {
  writeLines(utils::capture.output(utils::sessionInfo()), path)
}

# ---- Software ---------------------------------------------------------------

# Path of the Quarto program: on the search path, named by the variables
# QUARTO_PATH or RSTUDIO_QUARTO (set by RStudio), or in one of the folders
# where Quarto, RStudio and Positron install it on macOS and Linux.
quarto_command <- function() {
  named <- c(Sys.getenv("QUARTO_PATH"), Sys.getenv("RSTUDIO_QUARTO"))
  named <- ifelse(dir.exists(named), file.path(named, "quarto"), named)
  candidates <- c(
    Sys.which("quarto"), named,
    "/usr/local/bin/quarto", "/opt/homebrew/bin/quarto", "/opt/quarto/bin/quarto",
    "/Applications/quarto/bin/quarto",
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto",
    "/Applications/Positron.app/Contents/Resources/app/quarto/bin/quarto"
  )
  found <- candidates[nzchar(candidates) & file.exists(candidates) & !dir.exists(candidates)]
  if (length(found) == 0) {
    stop("Quarto was not found. Install it from https://quarto.org, or give the path of ",
         "its program in the environment variable QUARTO_PATH.", call. = FALSE)
  }
  unname(found[1])
}

# TRUE when the graphics device `device` (a function whose first argument is
# the file) opens. The test is to open it: R can report that cairo is available
# and still fail to load it, and then cairo_pdf() only warns and draws nothing.
device_opens <- function(device) {
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file))
  before <- grDevices::dev.list()
  suppressWarnings(try(device(file), silent = TRUE))
  opened <- setdiff(grDevices::dev.list(), before)
  for (d in opened) grDevices::dev.off(d)
  length(opened) == 1
}

# The PDF device of the publication figures, as ggsave() takes it, with its
# name. cairo_pdf embeds the fonts; on macOS it needs the libraries of XQuartz,
# and where it does not open the standard pdf device of R is used instead.
pdf_figure_device <- function() {
  if (device_opens(grDevices::cairo_pdf)) {
    list(name = "cairo_pdf", device = grDevices::cairo_pdf)
  } else {
    list(name = "pdf", device = "pdf")
  }
}

# ---- Files of the folder inputs ---------------------------------------------

# Hourly ozone file of each station of config/stations.csv, relative to
# inputs$sinca_hourly_dir.
sinca_hourly_files <- function() {
  rules <- get_param("station_series")
  stations <- data.table::fread(here::here(rules$stations_file), encoding = "UTF-8")
  sprintf(rules$hourly_file_pattern, stations$sinca_id)
}

# Monthly CAMS files that hold every 3-hourly record of the local days of the
# study years, relative to inputs$cams_eac4_dir. Local time is UTC plus
# utc_offset_hours, so a local day ends inside the next UTC day and the last
# study day needs the first record of the month after it.
cams_month_files <- function() {
  rules <- get_param("reanalysis")
  days <- study_dates()
  first_utc <- as.POSIXct(format(min(days)), tz = "UTC") - rules$utc_offset_hours * 3600
  last_utc <- as.POSIXct(format(max(days) + 1), tz = "UTC") - rules$utc_offset_hours * 3600 - 1
  months <- seq(as.Date(format(first_utc, "%Y-%m-01", tz = "UTC")),
                as.Date(format(last_utc, "%Y-%m-01", tz = "UTC")), by = "month")
  sprintf(rules$file_pattern, format(months, "%Y%m"))
}

# Yearly files of the emergency visits, relative to inputs$deis_emergency_dir
# (the extract the analysis reads), and the public yearly files it was cut
# from, relative to inputs$deis_emergency_official_dir.
emergency_files <- function() {
  rules <- get_param("emergency")
  sprintf(rules$file_pattern, seq(rules$file_years[1], rules$file_years[2]))
}
emergency_official_files <- function() {
  rules <- get_param("emergency")
  sprintf(rules$official_file_pattern, seq(rules$file_years[1], rules$file_years[2]))
}
# Public yearly files of hospital discharges the extract of the admissions was
# cut from, relative to inputs$grd_official_dir.
grd_official_files <- function() {
  rules <- get_param("hospital_admissions")
  sprintf(rules$official_file_pattern, seq(rules$discharge_years[1], rules$discharge_years[2]))
}
# Files of the polygons the urban sectors of the maps were cut from, relative
# to inputs$urban_sectors_dir.
urban_source_files <- function() unlist(get_param("maps", "urban", "source_files"))

# ---- Scripts of the pipeline ---------------------------------------------------

# config/pipeline.yml: the scripts in the order of the pipeline, each with the
# scripts whose files it reads (needs) and the files it writes (writes).
read_pipeline <- function(file = here::here("config", "pipeline.yml")) {
  pipeline <- read_config(file)                  # of Code/00_setup.R
  scripts <- names(pipeline)
  files <- unlist(lapply(pipeline, `[[`, "writes"), use.names = FALSE)
  stopifnot(
    length(scripts) > 0, !anyDuplicated(scripts),
    all(vapply(pipeline, function(step) setequal(names(step), c("needs", "writes")), logical(1))),
    all(vapply(pipeline, function(step) length(step$writes) > 0, logical(1))),
    !anyDuplicated(files),                       # a file is written by one script
    !any(is_absolute_path(files))
  )
  for (i in seq_along(scripts)) {
    if (!all(unlist(pipeline[[i]]$needs) %in% scripts[seq_len(i - 1)])) {
      stop("config/pipeline.yml: ", scripts[i], " needs a script that is not before it.",
           call. = FALSE)
    }
  }
  pipeline
}

# Run one script of Code/ in a new R session, from the project folder, as
# Code/run_all.R does. Stops with the last lines the script printed if it fails.
run_script_alone <- function(script) {
  started <- Sys.time()
  cat("Running Code/", script, ": a file it writes is missing\n", sep = "", file = stderr())
  old_folder <- setwd(here::here())
  on.exit(setwd(old_folder))
  output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                     shQuote(file.path("Code", script)),
                                     stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  if (!is.null(status) && status != 0) {
    stop("Code/", script, " failed. Its last messages:\n",
         paste(utils::tail(output, 30), collapse = "\n"), call. = FALSE)
  }
  cat(sprintf("Code/%s finished in %.1f minutes\n", script,
              as.numeric(difftime(Sys.time(), started, units = "mins"))), file = stderr())
  invisible(output)
}

# The reports call this with the scripts they read from. A script with a
# missing file is run, after the scripts it needs that have a missing file
# too, in the order of the pipeline; a script whose files all exist is not run
# again. This only fills in what has not been run: after a change in the code,
# the inputs or config/config.yml, run Code/run_all.R, which runs everything.
# Returns the names of the scripts it ran.
#   run: the function that runs one script; root: the project folder (both are
#   arguments so that the checks of the methods can try the rule on a copy)
run_missing_scripts <- function(scripts, pipeline = read_pipeline(), run = run_script_alone,
                                root = here::here()) {
  unknown <- setdiff(scripts, names(pipeline))
  if (length(unknown) > 0) {
    stop("Not in config/pipeline.yml: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  missing_files <- function(script) {
    files <- unlist(pipeline[[script]]$writes)
    files[!file.exists(file.path(root, files))]
  }
  to_run <- character(0)
  add <- function(script) {
    if (script %in% to_run || length(missing_files(script)) == 0) return(invisible(NULL))
    for (needed in unlist(pipeline[[script]]$needs)) add(needed)
    to_run <<- c(to_run, script)
  }
  for (script in scripts) add(script)
  to_run <- intersect(names(pipeline), to_run)         # in the order of the pipeline
  for (script in to_run) {
    run(script)
    left <- missing_files(script)
    if (length(left) > 0) {
      stop("Code/", script, " ran but did not write:\n  ", paste(left, collapse = "\n  "),
           "\nconfig/pipeline.yml lists the files of each script.", call. = FALSE)
    }
  }
  invisible(to_run)
}

# ---- Parallel runs ----------------------------------------------------------

# Number of worker processes: the R option mc.cores when it is set (for
# example options(mc.cores = 2), or the environment variable MC_CORES before R
# starts), otherwise every core up to eight, so that a machine with many
# cores does not run short of memory. Windows cannot fork R processes, so
# there the jobs run one after the other.
n_workers <- function() {
  if (.Platform$OS.type == "windows") return(1L)
  loadNamespace("parallel")                    # reads MC_CORES into the option
  workers <- getOption("mc.cores", min(parallel::detectCores(), 8L))
  if (length(workers) != 1 || is.na(workers) || workers < 1) {
    stop("The number of cores could not be determined: set options(mc.cores = ...).",
         call. = FALSE)
  }
  as.integer(workers)
}

# lapply over `jobs` in parallel worker processes; `what` names the task in the
# messages. The results do not depend on the number of workers. Left alone,
# mclapply only warns when a worker process dies (for lack of memory, for
# example) and puts NULL in the place of its results, which would then be
# missing from the tables without notice. Here the jobs of a dead worker are
# run again, one by one, in the main process, and a job that fails stops the
# run with its own error message.
run_parallel <- function(jobs, fun, what) {
  # Errors are caught inside the worker so that the message names the job
  guarded <- function(job) {
    tryCatch(list(value = fun(job)), error = function(e) list(error = conditionMessage(e)))
  }
  answered <- function(x) is.list(x) && any(c("value", "error") %in% names(x))
  results <- suppressWarnings(parallel::mclapply(jobs, guarded, mc.cores = n_workers()))
  stopifnot(length(results) == length(jobs))
  lost <- which(!vapply(results, answered, logical(1)))
  if (length(lost) > 0) {
    message(what, ": ", length(lost), " of ", length(jobs), " jobs came back without a result ",
            "(their worker process died); running them again one by one.")
    results[lost] <- lapply(jobs[lost], guarded)
  }
  failed <- which(!vapply(results, function(x) "value" %in% names(x), logical(1)))
  if (length(failed) > 0) {
    first <- failed[1]
    job <- jobs[[first]]
    label <- if (is.atomic(job) && length(job) == 1) paste0(" (", format(job), ")") else ""
    stop(what, " failed on job ", first, " of ", length(jobs), label, ": ",
         results[[first]]$error, call. = FALSE)
  }
  lapply(results, `[[`, "value")
}

# ---- Reproduction check -----------------------------------------------------

# Compare the tables (.csv) of two folders, file by file. `status` is
#   identical         same bytes, or the same values in every cell (files
#                     written on Windows and on other systems end their lines
#                     differently)
#   within tolerance  same rows, columns and text; numbers differ by at most
#                     `tolerance`, relative to the larger of the two values
#                     (absolute for values below 1)
#   different         anything else
#   only in reference, only in new
# Numbers computed on another machine or with other package versions can
# differ in their last digits; `max_difference` is the largest difference found.
compare_tables <- function(reference_dir, new_dir, tolerance) {
  stopifnot(dir.exists(reference_dir), dir.exists(new_dir), tolerance >= 0)
  files <- sort(union(list.files(reference_dir, pattern = "\\.csv$"),
                      list.files(new_dir, pattern = "\\.csv$")))
  read <- function(path) data.table::fread(path, encoding = "UTF-8", integer64 = "character")
  # A column of numbers comes back as text when one of them is a whole number
  # too large for an integer (written without decimal point or exponent, as in
  # 6129602301290210000). Such a column is compared as numbers. A column of
  # whole numbers only (an identifier) stays as text and has to match exactly.
  numbers_read_as_text <- function(x, y) {
    if (!is.character(x) || !is.character(y)) return(FALSE)
    values <- c(x, y)
    values <- values[!is.na(values) & values != ""]
    length(values) > 0 && !anyNA(suppressWarnings(as.numeric(values))) &&
      !all(grepl("^[0-9]+$", values))
  }
  compare_one <- function(file) {
    reference <- file.path(reference_dir, file)
    new <- file.path(new_dir, file)
    if (!file.exists(new)) return(list(status = "only in reference", max_difference = NA_real_))
    if (!file.exists(reference)) return(list(status = "only in new", max_difference = NA_real_))
    if (tools::md5sum(reference) == tools::md5sum(new)) {
      return(list(status = "identical", max_difference = 0))
    }
    a <- read(reference)
    b <- read(new)
    if (!identical(names(a), names(b)) || nrow(a) != nrow(b)) {
      return(list(status = "different", max_difference = NA_real_))
    }
    worst <- 0
    for (column in names(a)) {
      x <- a[[column]]
      y <- b[[column]]
      if (numbers_read_as_text(x, y)) {
        x <- as.numeric(x)                                   # an empty cell becomes NA
        y <- as.numeric(y)
      }
      if (is.numeric(x) && is.numeric(y)) {
        if (!identical(is.na(x), is.na(y))) return(list(status = "different", max_difference = NA_real_))
        difference <- abs(x - y) / pmax(1, abs(x), abs(y))
        difference[!is.na(x) & x == y] <- 0                  # also equal infinite values
        difference[!is.na(x) & is.nan(difference)] <- Inf    # infinite values of opposite sign
        worst <- max(worst, difference, na.rm = TRUE)
      } else if (!identical(as.character(x), as.character(y))) {
        return(list(status = "different", max_difference = NA_real_))
      }
    }
    status <- if (worst == 0) "identical" else if (worst <= tolerance) "within tolerance" else "different"
    list(status = status, max_difference = worst)
  }
  data.table::rbindlist(lapply(files, function(file) c(list(file = file), compare_one(file))))
}
