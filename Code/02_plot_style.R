# 02_plot_style.R
# Figure style shared by the reports: one theme, one set of colours, the maps
# of the municipalities and the files of the figures.
#
# Colours are assigned by what they encode and stay with the same entity in
# every figure:
#   identity   fixed order (blue, orange, aqua, yellow), never recycled
#   magnitude  one hue from light to dark
#   polarity   blue and red around a neutral grey

library(ggplot2)

ink <- list(primary = "#0b0b0b", secondary = "#52514e", muted = "#898781",
            grid = "#e1e0d9", axis = "#c3c2b7", surface = "#fcfcfb", neutral = "#c3c2b7")

colour_method <- c("IDW" = "#2a78d6", "Ordinary kriging" = "#eb6834")
colour_series <- c("Delivered, 24-hour mean" = "#2a78d6",
                   "Rebuilt, 24-hour mean" = "#eb6834",
                   "Rebuilt, MDA8" = "#1baf7a")
colour_compound <- c("Neither" = "#c3c2b7", "High ozone only" = "#2a78d6",
                     "Heatwave only" = "#eb6834", "Heatwave and high ozone" = "#1baf7a")
colour_sex <- c("Women" = "#2a78d6", "Men" = "#eb6834")
colour_rate <- c("Crude" = "#2a78d6", "Standardised by age" = "#eb6834")
colour_cause_pair <- c("Cardiovascular" = "#2a78d6", "Respiratory" = "#eb6834")
colour_kind <- c("Hospital" = "#2a78d6", "SAPU" = "#eb6834", "SAR" = "#1baf7a")   # emergency establishments
# Heatwave odds ratio by level of ozone (scenarios of the compound exposure)
colour_ozone_level <- c("Ozone at or below the cut-off" = "#2a78d6",
                        "Ozone above the cut-off" = "#eb6834")
# Parts of the burden of the days with both exposures: each part keeps the
# colour of the exposure it belongs to, and the interaction that of the days with both
colour_part <- c("Heatwave" = "#eb6834", "High ozone" = "#2a78d6", "Interaction" = "#1baf7a")

ramp_blue <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
ramp_orange <- c("#fbe3d6", "#f7c4aa", "#f2a17b", "#eb6834", "#c4501f", "#983b13", "#6c2a0d")
diverging <- c(low = "#256abf", mid = "#f0efec", high = "#e34948")

theme_report <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(colour = ink$primary),
      plot.title = element_text(face = "bold", size = rel(1.05), hjust = 0,
                                margin = margin(b = 4)),
      plot.subtitle = element_text(colour = ink$secondary, hjust = 0, margin = margin(b = 8)),
      plot.caption = element_text(colour = ink$muted, hjust = 0, size = rel(0.8)),
      axis.text = element_text(colour = ink$secondary),
      axis.title = element_text(colour = ink$secondary, size = rel(0.9)),
      panel.grid.major = element_line(colour = ink$grid, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.text = element_text(colour = ink$primary, face = "bold", hjust = 0),
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_text(colour = ink$secondary, size = rel(0.9)),
      plot.background = element_rect(fill = ink$surface, colour = NA),
      panel.background = element_rect(fill = ink$surface, colour = NA)
    )
}

# Map theme: no axes, legend below
theme_map <- function(base_size = 11) {
  theme_report(base_size) +
    theme(axis.text = element_blank(), axis.title = element_blank(),
          panel.grid.major = element_blank(), legend.position = "bottom",
          legend.justification = "center", legend.key.width = grid::unit(1.6, "cm"),
          legend.key.height = grid::unit(0.25, "cm"))
}

scale_fill_magnitude <- function(..., hue = c("blue", "orange")) {
  colours <- if (match.arg(hue) == "blue") ramp_blue else ramp_orange
  scale_fill_gradientn(colours = colours, ..., na.value = "#f0efec")
}

# Colours of a map that do not stand for a value: the municipalities of the
# region outside the study, the lines between municipalities, a study
# municipality that has not been given a colour and, on a map limited to the
# urban sectors, the rest of each study municipality and its limit
map_colours <- list(backdrop = "#e4e3dd", border = "#ffffff", unpainted = "#d9d8d2",
                    context = "#f1f0ec", limit = "#898781")
# On a map whose values can be negative, the class of the value zero: a grey
# darker than the rest of a municipality around its urban sector
map_zero_colour <- "#d5d3cb"

# What a map limited to an area says about it, under the map or in the caption
# of its figure: two short lines for the urban sectors, nothing for the whole
# municipalities.
#   area: "whole" or "urban", an area of maps$areas of config/config.yml
map_area_note <- function(area) {
  stopifnot(length(area) == 1, area %in% c("whole", "urban"))
  if (area == "whole") return(character(0))
  c("Colour: the urban sector of each study municipality.",
    "Light grey, with its limit: the rest of its territory.")
}

# The same in one piece, to end the caption of a figure: nothing for the whole
# municipalities
map_area_caption <- function(area) paste(c("", map_area_note(area)), collapse = " ")

# What lies under the painted polygons of every map: the region in grey and
# the outlines of its other municipalities and, on a map limited to the urban
# sectors, the whole study municipalities with their limits.
#   shapes: what read_map_shapes() of Code/01_functions.R returns, read with
#     the urban sectors when the map is limited to them
#   area: the area painted, "whole" or "urban"
map_backdrop <- function(shapes, area) {
  context <- map_area(shapes, area)$context
  c(
    list(
      geom_sf(data = shapes$outline, fill = map_colours$backdrop, colour = NA),
      geom_sf(data = shapes$others, fill = NA, colour = map_colours$border, linewidth = 0.25)
    ),
    if (!is.null(context)) {
      list(geom_sf(data = context, fill = map_colours$context, colour = map_colours$limit,
                   linewidth = 0.2))
    }
  )
}
# The frame of every map: the painted polygons and their margin
map_frame <- function(shapes, area) {
  frame <- map_area(shapes, area)$frame
  coord_sf(crs = shapes$crs, xlim = frame[c("xmin", "xmax")], ylim = frame[c("ymin", "ymax")],
           expand = FALSE, datum = NA)
}

# A map of one value per study municipality, over the region in grey.
#   shapes: what read_map_shapes() of Code/01_functions.R returns, read with
#     the urban sectors when the map is limited to them
#   area: the area each municipality is painted on, "whole" or "urban"
#   values: a table with the code of the municipality (`com`) and the column drawn
#   hue: "blue" or "orange"; digits: decimals of the legend
map_of_values <- function(shapes, area, values, value_column, title, legend, hue = "blue", digits = 1) {
  painted <- map_area(shapes, area)$painted
  data <- merge(painted, values, by = "com")
  stopifnot(nrow(data) == nrow(painted))
  ggplot() +
    map_backdrop(shapes, area) +
    geom_sf(data = data, aes(fill = .data[[value_column]]), colour = map_colours$border,
            linewidth = 0.25) +
    scale_fill_magnitude(name = legend, hue = hue,
                         labels = function(x) formatC(x, format = "f", digits = digits)) +
    map_frame(shapes, area) +
    labs(title = title) +
    theme_map() +
    theme(panel.border = element_rect(fill = NA, colour = ink$axis, linewidth = 0.3))
}

# ---- Labels shared by the reports and the publication figures ----------------

cause_labels <- c(
  non_accidental = "Non-accidental", cardiopulmonary = "Cardiopulmonary",
  cardiovascular = "Cardiovascular", ischemic_heart = "Ischemic heart disease",
  acute_myocardial_infarction = "Acute myocardial infarction",
  hypertensive = "Hypertensive diseases", cerebrovascular = "Cerebrovascular",
  ischemic_stroke = "Ischemic stroke", hemorrhagic_stroke = "Hemorrhagic stroke",
  respiratory = "Respiratory", copd = "COPD"
)
# Every death of the records except those coded as COVID-19: the outcome of
# the study, which is non-accidental mortality (all causes except the external
# ones), and the external causes. This wider group is only described, in
# deliverable 2, and its name says what it leaves out
all_causes_label <- "All causes except COVID-19"

# Short names of the chapters of the ICD-10, by their range of codes, for the
# panels of the figures and the columns of the tables. The titles of the
# classification are in config/icd10_chapters.csv.
chapter_labels <- c(
  "A00-B99" = "Infectious and parasitic", "C00-D48" = "Neoplasms",
  "D50-D89" = "Blood and immune mechanism", "E00-E90" = "Endocrine, nutritional and metabolic",
  "F00-F99" = "Mental and behavioural", "G00-G99" = "Nervous system", "H00-H59" = "Eye and adnexa",
  "H60-H95" = "Ear and mastoid process", "I00-I99" = "Circulatory system",
  "J00-J99" = "Respiratory system", "K00-K93" = "Digestive system",
  "L00-L99" = "Skin and subcutaneous tissue", "M00-M99" = "Musculoskeletal system",
  "N00-N99" = "Genitourinary system", "O00-O99" = "Pregnancy and childbirth",
  "P00-P96" = "Perinatal conditions", "Q00-Q99" = "Congenital malformations",
  "R00-R99" = "Ill-defined causes", "S00-T98" = "Injuries and poisoning",
  "V01-Y98" = "External causes", "Z00-Z99" = "Contact with health services",
  "U00-U99" = "Special purposes (U codes)"
)

# Exposed categories of the compound exposure, in the order of the legends
category_labels <- c(e01 = "High ozone only", e10 = "Heatwave only",
                     e11 = "Heatwave and high ozone")
category_factor <- function(term) {
  stopifnot(all(term %in% names(category_labels)))
  factor(category_labels[term], levels = category_labels)
}

# "hw_p95_2d" -> "P95, 2 days"
heatwave_label <- function(definition) {
  parts <- data.table::tstrsplit(sub("^hw_", "", definition), "_", fixed = TRUE)
  threshold <- parts[[1]]
  threshold <- ifelse(grepl("^p[0-9]+$", threshold), toupper(threshold),
                      ifelse(threshold == "30c", "30 °C", toupper(threshold)))
  paste0(threshold, ", ", sub("d$", "", parts[[2]]), " days")
}

# Theme of the publication figures: the report theme on a white page
theme_publication <- function(base_size = 8) {
  theme_report(base_size) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          legend.key.size = grid::unit(3.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(4, 6, 4, 4))
}

# ---- Figure files -------------------------------------------------------------

# Write one figure as PDF (vector) and as PNG, the same drawing, in `folder`.
#   pdf_device: the device returned by pdf_figure_device() (Code/01_functions.R)
#   png_dpi: resolution of the PNG file
# Each file is drawn in a temporary folder and then copied: a device that fails
# to open only warns, and the drawing would go unnoticed to a file Rplots.pdf
# while the figure of an earlier run stayed in the folder.
write_figure <- function(plot, name, width_mm, height_mm, png_dpi, pdf_device, folder) {
  stopifnot(is.list(pdf_device), !is.null(pdf_device$device), dir.exists(folder),
            width_mm > 0, height_mm > 0, png_dpi > 0)
  devices <- list(pdf = pdf_device$device, png = ragg::agg_png)
  for (type in names(devices)) {
    drawn <- file.path(tempdir(), paste0(name, ".", type))
    unlink(drawn)
    if (type == "pdf") {
      ggsave(drawn, plot, width = width_mm, height = height_mm, units = "mm", device = devices[[type]])
    } else {
      ggsave(drawn, plot, width = width_mm, height = height_mm, units = "mm", dpi = png_dpi,
             device = devices[[type]])
    }
    if (!file.exists(drawn) || file.size(drawn) == 0) {
      stop("The ", type, " device did not write ", name, ".", type, call. = FALSE)
    }
    stopifnot(file.copy(drawn, file.path(folder, basename(drawn)), overwrite = TRUE))
    unlink(drawn)
  }
  message("Figure written: ", name)
}

# ---- Maps that the reader chooses (Code/19 and Code/22) -----------------------
#
# A script describes a group of maps of the study municipalities with
# new_map_collection() of Code/01_functions.R: what each map shows and its
# value in every municipality. The functions below give every map its classes
# and colours, draw the picture of a group once for each area a map can be
# limited to, as SVG, and write one file of HTML per group. A report includes
# that file and docs/_maps.html paints it: the reader chooses the map with
# buttons, the area it is drawn on (the urban sectors or the whole
# municipalities), with or without the abbreviation of each study
# municipality, and saves it as PNG or SVG.

# The options of a row of buttons, from a named vector of labels
map_options <- function(labels) {
  unname(Map(function(id, label) list(id = id, label = label), names(labels), labels))
}

# The colours of the classes of a map whose values can be negative (hue
# "signed"): orange above zero and blue below it, darker the further from
# zero, with the same depth of colour at the same distance in classes on both
# sides. A class holds values of one sign only; the class of the value zero is
# a light grey. With values of one sign the colours are those of a map of that
# hue.
#   kind, limits: of the classes, as classify_maps() computes them
signed_class_colours <- function(kind, limits) {
  stopifnot(length(kind) == 1, kind %in% c("values", "intervals"), length(limits) >= 1,
            !anyNA(limits), !is.unsorted(limits, strictly = TRUE))
  if (kind == "values") {
    lower <- limits
    upper <- limits
  } else {
    stopifnot(length(limits) >= 2)
    lower <- limits[-length(limits)]
    upper <- limits[-1]
  }
  # The round limits of the intervals include zero when the values lie on both sides of it
  stopifnot(all(lower >= 0 | upper <= 0))
  side <- ifelse(upper > 0, 1L, ifelse(lower < 0, -1L, 0L))
  n_above <- sum(side == 1L)
  n_below <- sum(side == -1L)
  depth <- max(n_above, n_below, 1L)
  shades <- function(ramp) if (depth == 1) ramp[4] else grDevices::colorRampPalette(ramp)(depth)
  colours <- rep(map_zero_colour, length(side))
  colours[side == 1L] <- shades(ramp_orange)[seq_len(n_above)]
  colours[side == -1L] <- rev(shades(ramp_blue)[seq_len(n_below)])
  colours
}

# The classes and the colours of every map.
#   collected: the tables of new_map_collection()$collected()
#   municipalities: of read_map_municipalities()
#   max_values, classes_target: maps$classes_of_single_values and
#     maps$classes_target of config/config.yml
#   family_order: the groups of maps, in the order of the catalogue
# A map shows each value with the decimals of its catalogue row and paints it
# by class. With up to `max_values` different values on the map, each value is
# a class; with more, the classes are intervals with round limits, closed on
# the left, the last one closed on both sides. The values and the limits are
# written with their decimals and read back, so that the report, which reads
# them as text, puts every municipality in the class computed here. A map of
# hue "signed" takes its colours from signed_class_colours().
# Returns `catalogue` (one row per map, with its classes and the choices that
# show it), `values` (one row per map and municipality: the value, the value
# as the map shows it, its class and its colour), `classes`, `selection` and
# `missing_colour`.
classify_maps <- function(collected, municipalities, max_values, classes_target, family_order) {
  catalogue <- data.table::copy(collected$catalogue)
  values <- data.table::copy(collected$values)
  selection <- collected$selection
  stopifnot(!anyDuplicated(selection[, .(family, choice)]),
            nrow(values) == nrow(catalogue) * nrow(municipalities),
            setequal(catalogue$family, family_order))
  as_shown <- function(x, digits) {
    shown <- rep(NA_real_, length(x))
    shown[!is.na(x)] <- as.numeric(formatC(x[!is.na(x)], format = "f", digits = digits))
    shown[!is.na(shown) & shown == 0] <- 0     # a small negative number is shown as 0, not as -0
    shown
  }
  ramps <- list(orange = ramp_orange, blue = ramp_blue)
  missing_colour <- "#ffffff"                  # a municipality without a value on a map

  classes <- list()
  values[, c("shown", "class") := list(NA_real_, NA_integer_)]
  for (i in seq_len(nrow(catalogue))) {
    entry <- catalogue[i]
    rows <- which(values$map == entry$map)
    map_shown <- as_shown(values$value[rows], entry$digits)
    present <- sort(unique(map_shown[!is.na(map_shown)]))
    stopifnot(length(present) > 0)
    if (length(present) <= max_values) {
      kind <- "values"
      limits <- present
      map_class <- match(map_shown, limits)
      labels <- formatC(limits, format = "f", digits = entry$digits)
    } else {
      kind <- "intervals"
      limits <- as_shown(pretty(range(present), n = classes_target), entry$digits + 1)
      stopifnot(!is.unsorted(limits, strictly = TRUE), min(present) >= limits[1],
                max(present) <= limits[length(limits)])
      map_class <- findInterval(map_shown, limits, rightmost.closed = TRUE)
      # The legend writes the limits, with one more decimal only when one needs it
      decimals <- if (all(limits == as_shown(limits, entry$digits))) entry$digits else entry$digits + 1
      labels <- formatC(limits, format = "f", digits = decimals)
    }
    n_classes <- if (kind == "values") length(limits) else length(limits) - 1
    stopifnot(all(map_class[!is.na(map_shown)] %in% seq_len(n_classes)),
              identical(is.na(map_class), is.na(map_shown)))
    if (entry$hue == "signed") {
      colours <- signed_class_colours(kind, limits)
    } else {
      ramp <- ramps[[entry$hue]]
      colours <- if (n_classes == 1) ramp[4] else grDevices::colorRampPalette(ramp)(n_classes)
    }
    classes[[entry$map]] <- list(kind = kind, limits = limits, labels = labels,
                                 colours = tolower(colours))
    data.table::set(values, rows, "shown", map_shown)
    data.table::set(values, rows, "class", map_class)
  }
  stopifnot(identical(is.na(values$shown), is.na(values$value)))
  catalogue[, kind := vapply(map, function(m) classes[[m]]$kind, "")]
  catalogue[, limits := vapply(map, function(m) paste(classes[[m]]$limits, collapse = ";"), "")]
  catalogue[, colours := vapply(map, function(m) paste(classes[[m]]$colours, collapse = ";"), "")]

  values <- merge(values, municipalities[, .(com, municipality, abbreviation)], by = "com")
  values[, colour := mapply(function(m, k) if (is.na(k)) missing_colour else classes[[m]]$colours[k],
                            map, class)]
  data.table::setorder(values, map, com)
  data.table::setcolorder(values, c("map", "com", "municipality", "abbreviation", "value", "shown",
                                    "class", "colour"))
  catalogue <- merge(catalogue, selection[, .(choices = paste(choice, collapse = ";")), by = map],
                     by = "map")
  catalogue <- catalogue[order(match(family, family_order), map)]
  list(catalogue = catalogue, values = values, classes = classes, selection = selection,
       missing_colour = missing_colour)
}

# The picture of a group of maps on one area: the study municipalities, or
# their urban sectors, over the other municipalities of the region, a small
# map of the whole region, a scale bar, and the places of the title, of the
# labels and of the legend, which the report fills in. On the urban sectors
# the whole study municipalities are drawn under them, with their limits, and
# two lines beside the legend say what is painted. Drawn in tenths of a
# millimetre. From top to bottom: title and up to two lines of subtitle, the
# map, the legend.
#   shapes, municipalities: of read_map_municipalities()
#   width_mm: width of the picture
#   label_size_pt: size of the labels of the municipalities at that width
#   area: the area each municipality is painted on, "whole" or "urban"
# Returns a function: picture(family) gives the lines of the SVG of a group.
map_canvas <- function(shapes, municipalities, width_mm, label_size_pt, area) {
  drawn <- map_area(shapes, area)
  study_shapes <- drawn$painted
  context_shapes <- drawn$context
  other_shapes <- shapes$others
  region_outline <- shapes$outline
  frame <- drawn$frame
  study_outline <- sf::st_union(sf::st_geometry(shapes$study))
  painted_outline <- sf::st_union(sf::st_geometry(study_shapes))
  label_x <- municipalities[[drawn$label_columns[1]]]
  label_y <- municipalities[[drawn$label_columns[2]]]
  note <- map_area_note(area)
  stopifnot(identical(study_shapes$com, municipalities$com),
            is.null(context_shapes) || identical(context_shapes$com, municipalities$com),
            length(label_x) == nrow(municipalities), !anyNA(label_x), !anyNA(label_y),
            length(note) <= 2)

  unit_mm <- 10
  width <- width_mm * unit_mm
  scale <- width / (frame[["xmax"]] - frame[["xmin"]])          # units per metre
  map_top <- 118
  map_height <- round((frame[["ymax"]] - frame[["ymin"]]) * scale)
  legend_top <- map_top + map_height
  height <- legend_top + 128
  to_x <- function(x) (x - frame[["xmin"]]) * scale
  to_y <- function(y) map_top + (frame[["ymax"]] - y) * scale
  number <- function(x) formatC(x, format = "f", digits = 1)
  escape <- function(text) {
    text <- gsub("&", "&amp;", text, fixed = TRUE)
    text <- gsub("<", "&lt;", text, fixed = TRUE)
    gsub(">", "&gt;", text, fixed = TRUE)
  }

  # The outline of one feature as the "d" of a path: one closed ring after another
  path_data <- function(geometry, x_of = to_x, y_of = to_y) {
    xy <- sf::st_coordinates(geometry)
    if (nrow(xy) == 0) return("")
    ring <- do.call(paste, as.data.frame(xy[, grep("^L", colnames(xy)), drop = FALSE]))
    rings <- split(seq_len(nrow(xy)), factor(ring, levels = unique(ring)))
    paste(vapply(rings, function(rows) {
      points <- paste(number(x_of(xy[rows, "X"])), number(y_of(xy[rows, "Y"])))
      paste0("M", paste(points, collapse = "L"), "Z")
    }, ""), collapse = "")
  }
  # Only what falls inside the frame is written
  frame_polygon <- sf::st_as_sfc(sf::st_bbox(frame, crs = sf::st_crs(shapes$crs)))
  inside_frame <- function(geometry) {
    cut <- sf::st_intersection(geometry, frame_polygon)
    cut <- cut[!sf::st_is_empty(cut)]
    if (any(sf::st_geometry_type(cut) == "GEOMETRYCOLLECTION")) {
      cut <- sf::st_collection_extract(cut, "POLYGON")
    }
    stopifnot(all(sf::st_geometry_type(cut) %in% c("POLYGON", "MULTIPOLYGON")))
    cut
  }
  backdrop_path <- path_data(inside_frame(region_outline))
  other_paths <- vapply(seq_len(nrow(other_shapes)), function(i) {
    path_data(inside_frame(sf::st_geometry(other_shapes)[i]))
  }, "")
  other_paths <- other_paths[nzchar(other_paths)]
  study_paths <- vapply(seq_len(nrow(study_shapes)), function(i) {
    path_data(sf::st_geometry(study_shapes)[i])
  }, "")
  stopifnot(all(nzchar(study_paths)), nzchar(backdrop_path))
  # The whole study municipalities under their urban sectors: each one as far
  # as the frame reaches
  context_paths <- if (is.null(context_shapes)) character(0) else {
    vapply(seq_len(nrow(context_shapes)), function(i) {
      path_data(inside_frame(sf::st_geometry(context_shapes)[i]))
    }, "")
  }
  stopifnot(all(nzchar(context_paths)))

  # Small map of the whole region with the study municipalities and the frame
  inset_width <- 330
  region_box <- sf::st_bbox(region_outline)
  inset_scale <- (inset_width - 24) / (region_box[["xmax"]] - region_box[["xmin"]])
  inset_height <- round((region_box[["ymax"]] - region_box[["ymin"]]) * inset_scale) + 24
  inset_left <- 14
  inset_top <- map_top + 14
  inset_x <- function(x) inset_left + 12 + (x - region_box[["xmin"]]) * inset_scale
  inset_y <- function(y) inset_top + 12 + (region_box[["ymax"]] - y) * inset_scale
  simple <- function(geometry) sf::st_simplify(geometry, dTolerance = 300)

  scale_km <- 10
  scale_right <- width - 40
  scale_left <- scale_right - scale_km * 1000 * scale
  scale_y <- legend_top - 34

  style <- paste0(
    ".mx-title{font:700 34px Helvetica,Arial,sans-serif;fill:", ink$primary, "}",
    ".mx-subtitle{font:25px Helvetica,Arial,sans-serif;fill:", ink$secondary, "}",
    ".mx-mun{stroke:", map_colours$border, ";stroke-width:2.3;stroke-linejoin:round}",
    ".mx-context{fill:", map_colours$context, ";stroke:", map_colours$limit,
    ";stroke-width:1.6;stroke-linejoin:round}",
    ".mx-label{font:700 ", number(label_size_pt * 25.4 / 72 * unit_mm),
    "px Helvetica,Arial,sans-serif;text-anchor:middle;fill:", ink$primary,
    ";stroke:#ffffff;stroke-width:3.6;stroke-linejoin:round;paint-order:stroke;pointer-events:none}",
    # On a dark colour the label is white, with a dark outline (the report decides which)
    ".mx-label.mx-label-light{fill:#ffffff;stroke:", ink$primary, ";stroke-opacity:0.55}",
    ".mx-legend-title{font:25px Helvetica,Arial,sans-serif;fill:", ink$secondary, "}",
    ".mx-legend-text{font:22px Helvetica,Arial,sans-serif;fill:", ink$primary, ";text-anchor:middle}",
    ".mx-scale{font:20px Helvetica,Arial,sans-serif;fill:", ink$secondary, ";text-anchor:middle}",
    ".mx-note{font:20px Helvetica,Arial,sans-serif;fill:", ink$secondary, ";text-anchor:end}"
  )

  function(family) {
    # One picture per group and area in a page: each has its own clipping path
    clip <- paste("mx-clip", family, area, sep = "-")
    polygons <- sprintf(
      '<path class="mx-mun" data-com="%d" fill="%s" fill-rule="evenodd" d="%s"><title>%s</title></path>',
      municipalities$com, map_colours$unpainted, study_paths, escape(municipalities$municipality)
    )
    context <- sprintf(
      '<path class="mx-context" fill-rule="evenodd" d="%s"><title>%s, outside its urban sector</title></path>',
      context_paths, escape(municipalities$municipality[seq_along(context_paths)])
    )                                    # no path, no line: the whole municipalities have no context
    labels <- sprintf('<text class="mx-label" data-com="%d" x="%s" y="%s" dy="0.35em"></text>',
                      municipalities$com, number(to_x(label_x)), number(to_y(label_y)))
    c(
      sprintf(paste0('<svg xmlns="http://www.w3.org/2000/svg" class="mx-svg" viewBox="0 0 %d %d" ',
                     'width="%d" height="%d" role="img" data-width-mm="%d" data-area="%s">'),
              width, height, width, height, width_mm, area),
      paste0("<style>", style, "</style>"),
      sprintf('<rect class="mx-page" x="0" y="0" width="%d" height="%d" fill="#ffffff"/>', width, height),
      '<text class="mx-title" x="0" y="34"></text>',
      '<text class="mx-subtitle" data-line="1" x="0" y="70"></text>',
      '<text class="mx-subtitle" data-line="2" x="0" y="100"></text>',
      sprintf('<clipPath id="%s"><rect x="0" y="%d" width="%d" height="%d"/></clipPath>',
              clip, map_top, width, map_height),
      sprintf('<g clip-path="url(#%s)">', clip),
      sprintf('<path fill="%s" fill-rule="evenodd" d="%s"/>', map_colours$backdrop, backdrop_path),
      sprintf('<path fill="none" stroke="%s" stroke-width="1.9" stroke-linejoin="round" d="%s"/>',
              map_colours$border, paste(other_paths, collapse = "")),
      context,
      polygons,
      "</g>",
      sprintf('<g class="mx-labels">%s</g>', paste(labels, collapse = "")),
      # Inset: the region, the study municipalities (in a lighter grey when
      # only their urban sectors are painted), what is painted and the frame
      sprintf(paste0('<rect x="%d" y="%d" width="%d" height="%d" fill="#ffffff" stroke="%s" ',
                     'stroke-width="1.5"/>'),
              inset_left, inset_top, inset_width, inset_height, ink$axis),
      sprintf('<path fill="%s" stroke="%s" stroke-width="1" fill-rule="evenodd" d="%s"/>',
              map_colours$backdrop, ink$muted, path_data(simple(region_outline), inset_x, inset_y)),
      if (!is.null(context_shapes)) {
        sprintf('<path fill="%s" fill-rule="evenodd" d="%s"/>', ink$neutral,
                path_data(simple(study_outline), inset_x, inset_y))
      },
      sprintf('<path fill="%s" fill-rule="evenodd" d="%s"/>', ink$secondary,
              path_data(simple(painted_outline), inset_x, inset_y)),
      sprintf('<rect x="%s" y="%s" width="%s" height="%s" fill="none" stroke="%s" stroke-width="2"/>',
              number(inset_x(frame[["xmin"]])), number(inset_y(frame[["ymax"]])),
              number((frame[["xmax"]] - frame[["xmin"]]) * inset_scale),
              number((frame[["ymax"]] - frame[["ymin"]]) * inset_scale), ink$primary),
      # Scale bar and frame
      sprintf('<path fill="none" stroke="%s" stroke-width="3" d="M%s %dL%s %d"/>', ink$secondary,
              number(scale_left), scale_y, number(scale_right), scale_y),
      sprintf('<text class="mx-scale" x="%s" y="%d">%d km</text>',
              number((scale_left + scale_right) / 2), scale_y - 10, scale_km),
      sprintf('<rect x="1" y="%d" width="%d" height="%d" fill="none" stroke="%s" stroke-width="2"/>',
              map_top, width - 2, map_height, ink$axis),
      sprintf('<g class="mx-legend" transform="translate(0 %d)"></g>', legend_top),
      # What the area leaves out, at the right of the legend
      sprintf('<text class="mx-note" x="%d" y="%d">%s</text>', width - 6,
              legend_top + 10 + 26 * seq_along(note), escape(note)),
      "</svg>"
    )
  }
}

# The pictures of a group of maps: one of map_canvas() for each area.
#   areas: the areas, named, in the order of their buttons (maps$areas of
#     config/config.yml)
map_pictures <- function(shapes, municipalities, width_mm, label_size_pt, areas) {
  stopifnot(length(areas) >= 1, !is.null(names(areas)), !anyDuplicated(names(areas)))
  lapply(setNames(nm = names(areas)), function(area) {
    map_canvas(shapes, municipalities, width_mm, label_size_pt, area)
  })
}

# Writes the file of one group of maps: its pictures, one for each area, its
# rows of buttons and the values of each of its maps.
#   file: the file of HTML to write
#   family_name: the group of maps
#   dimensions: its rows of buttons, each a list with `id`, `label` and
#     `options` (of map_options())
#   default: the option of each row that the map opens with
#   tables: of classify_maps()
#   pictures: one function of map_canvas() for each area, named by the area
#   areas: the names the report gives to those areas, in the order of the
#     buttons (maps$areas of config/config.yml)
#   default_area: the area the map opens with
#   municipalities: of read_map_municipalities()
#   png_dpi: resolution of the PNG file that the report saves
# Every choice of the reader either shows a map or is not offered. The values
# of a map are the same on every area: only the picture changes. Returns the
# number of maps of the group.
write_map_explorer <- function(file, family_name, dimensions, default, tables, pictures, areas,
                               default_area, municipalities, png_dpi) {
  areas <- unlist(areas)
  stopifnot(is.character(areas), length(areas) >= 1, !is.null(names(areas)), !anyDuplicated(names(areas)),
            identical(names(pictures), names(areas)), all(vapply(pictures, is.function, logical(1))),
            length(default_area) == 1, default_area %in% names(areas))
  catalogue <- tables$catalogue
  values <- tables$values
  classes <- tables$classes
  keys <- tables$selection[family == family_name]
  default_key <- paste(default, collapse = "|")
  offered <- do.call(expand.grid, c(lapply(dimensions, function(d) {
    vapply(d$options, `[[`, "", "id")
  }), stringsAsFactors = FALSE))
  offered_keys <- do.call(paste, c(offered, sep = "|"))
  stopifnot(nrow(keys) > 0, default_key %in% keys$choice, all(keys$choice %in% offered_keys))

  maps <- lapply(setNames(nm = unique(keys$map)), function(map_id) {
    entry <- catalogue[map == map_id]
    list(
      title = entry$title,
      subtitle = I(c(entry$subtitle_1, if (nzchar(entry$subtitle_2)) entry$subtitle_2)),
      unit = entry$unit, digits = entry$digits, kind = classes[[map_id]]$kind,
      limits = I(classes[[map_id]]$limits), labels = I(classes[[map_id]]$labels),
      colours = I(classes[[map_id]]$colours), missing = entry$missing_label,
      values = I(values[map == map_id, shown])
    )
  })
  data <- list(
    family = family_name,
    municipalities = lapply(seq_len(nrow(municipalities)), function(i) {
      list(com = municipalities$com[i], name = municipalities$municipality[i],
           abbreviation = municipalities$abbreviation[i])
    }),
    dimensions = dimensions,
    default = I(default),
    keys = as.list(setNames(keys$map, keys$choice)),
    maps = maps,
    missing_colour = tables$missing_colour,
    areas = map_options(areas),
    default_area = default_area,
    file_prefix = paste0("map_", family_name),
    png_dpi = png_dpi
  )
  json <- jsonlite::toJSON(data, auto_unbox = TRUE, digits = NA, na = "null")
  stopifnot(!grepl("</", json, fixed = TRUE))             # it goes inside a script element
  html <- c(
    sprintf('<div class="map-explorer" data-family="%s">', family_name),
    '<div class="mx-controls"></div>',
    # One picture per area; the report shows the one the reader chooses
    '<div class="mx-figure">',
    unlist(lapply(names(pictures), function(area) {
      c(sprintf('<div class="mx-area" data-area="%s"%s>', area, if (area == default_area) "" else " hidden"),
        pictures[[area]](family_name), "</div>")
    })),
    "</div>",
    '<div class="mx-downloads"></div>',
    # The values of the map on screen: the report fills this table. The box
    # scrolls, and its name is the one the Excel file of the table is given.
    '<details class="mx-values"><summary>Values of this map</summary>',
    sprintf(paste0('<div class="mx-table" data-download-name="map-values-%s" ',
                   'style="overflow-y: auto; max-height: 420px;"></div>'), family_name),
    "</details>",
    sprintf('<script type="application/json" class="mx-data">%s</script>', json),
    "</div>"
  )
  writeLines(enc2utf8(html), file, useBytes = TRUE)
  length(maps)
}

# ---- The table of a figure ----------------------------------------------------

# The values drawn in a figure, as the table that goes with it: every figure of
# a report has its table (tests/test_methods.R checks it). A long table gets a
# box with its own scroll.
#   data      one row per mark, or per group of marks, of the figure
#   columns   headers of the table, named by the columns of `data` they show
#   digits    decimals of the numeric columns
figure_values <- function(data, columns, digits = 1, height = "320px") {
  stopifnot(data.table::is.data.table(data), nrow(data) > 0, !is.null(names(columns)),
            all(names(columns) %in% names(data)))
  shown <- data.table::copy(data[, names(columns), with = FALSE])
  # Years and dates are labels, not quantities: written without a thousands separator
  for (column in names(shown)) {
    if (column == "year" || inherits(shown[[column]], "Date")) {
      data.table::set(shown, j = column, value = as.character(shown[[column]]))
    }
  }
  table <- kableExtra::kable_styling(
    knitr::kable(shown, format = "html", digits = digits, col.names = unname(columns),
                 format.args = list(big.mark = ",")),
    bootstrap_options = c("striped", "condensed"), font_size = 12
  )
  if (nrow(shown) > 12) kableExtra::scroll_box(table, height = height) else table
}

# Headers of a reshaped table: the ones given for its first columns, and the
# names of the columns for the rest
values_headers <- function(data, first) {
  stopifnot(length(first) <= ncol(data))
  setNames(c(first, names(data)[-seq_along(first)]), names(data))
}
