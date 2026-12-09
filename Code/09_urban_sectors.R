# 09_urban_sectors.R
# Cuts the urban sector of each study municipality: the part of its polygon
# inside the urban limit of Greater Santiago.
#
# Not a step of the pipeline: run_all.R does not call it, because the file it
# writes is part of the repository and the source polygons are not needed to
# run the analysis. The script records how the file was obtained. It writes
# the file when it is absent, and otherwise checks that the file in place is
# what the source gives.
#
# The maps of the reports can be limited to these sectors: several study
# municipalities extend beyond the urban limit, towards the Andes or to the
# north and to the west of the city, and on a map of the whole municipalities
# that territory takes most of the picture. Nothing is computed from the
# sectors: the value of a municipality is the same on either area, and only
# the area it is painted on changes.
#
# Inputs
#   inputs$urban_sectors_dir   ComunasGS.shp and its companion files: the
#                              municipalities of Greater Santiago cut by an
#                              urban limit, 34 polygons (the 33 study
#                              municipalities and San Bernardo), SIRGAS 2000.
#                              A file of the data analyst, made in April 2020
#                              by clipping the municipal division of the
#                              country (Division Politico Administrativa, of
#                              INE and SUBDERE by its metadata) with an urban
#                              limit that the metadata do not name. TO CONFIRM
#   config/metropolitan_region.geojson   the polygons of the maps (Code/06)
# Output
#   config/urban_sectors.geojson   one polygon per study municipality, WGS 84,
#                                  with its INE code; written only when it
#                                  does not exist
#
# How a sector is cut: cut_urban_sector() of Code/01_functions.R, with the
# values of maps$urban of config/config.yml. The polygon of the municipality
# is the one the maps draw, so the borders between municipalities are the same
# on the two areas, and only the urban limit comes from the source.

suppressPackageStartupMessages(library(sf))
source(here::here("Code", "00_setup.R"))
source(here::here("Code", "01_functions.R"))

rules <- get_param("maps")
cut_rules <- rules$urban
crs <- get_param("interpolation", "crs_epsg")
target <- here::here(rules$urban_polygons_file)
codes <- study_municipalities()$code

# ---- The polygons of the maps and the source ---------------------------------

shapes <- read_map_shapes(here::here(rules$region_polygons_file), rules$region_municipalities,
                          codes, rules$margin_km, crs)
study <- shapes$study

source_file <- file.path(input_path("urban_sectors_dir"), urban_source_files()[1])   # checked against the manifest
source_polygons <- sf::st_read(source_file, quiet = TRUE)
stopifnot(
  cut_rules$source_code_column %in% names(source_polygons),
  !is.na(sf::st_crs(source_polygons)),
  all(sf::st_geometry_type(source_polygons) %in% c("POLYGON", "MULTIPOLYGON"))
)
source_polygons <- sf::st_sf(
  com = as.integer(as.character(source_polygons[[cut_rules$source_code_column]])),
  geometry = sf::st_transform(sf::st_make_valid(sf::st_geometry(source_polygons)), crs)
)
stopifnot(!anyNA(source_polygons$com), !anyDuplicated(source_polygons$com),
          all(codes %in% source_polygons$com), all(sf::st_is_valid(source_polygons)))

# The urban limit: the outline of all the urban polygons of the source, a
# little simplified. Its own polygon tells each municipality which part of the
# limit is its own.
urban_limit <- sf::st_simplify(sf::st_union(sf::st_geometry(source_polygons)),
                               dTolerance = cut_rules$limit_tolerance_m, preserveTopology = TRUE)
stopifnot(length(urban_limit) == 1, sf::st_is_valid(urban_limit))
own <- source_polygons[match(study$com, source_polygons$com), ]

# ---- One sector per study municipality ----------------------------------------

sectors <- do.call(c, lapply(seq_len(nrow(study)), function(i) {
  cut_urban_sector(sf::st_geometry(study)[i], sf::st_geometry(own)[i], urban_limit,
                   cut_rules$own_distance_m, cut_rules$min_piece_km2, cut_rules$whole_share)
}))
# Coordinates with a fixed number of decimals (5 decimals of a degree are
# about one metre), as in config/metropolitan_region.geojson: the vertices that
# a sector shares with the polygon of its municipality are then the same
# numbers in the two files.
urban <- sf::st_sf(
  com = study$com,
  geometry = sf::st_cast(valid_rounded_polygons(sf::st_transform(sectors, 4326), rules$coordinate_decimals,
                                                cut_rules$speck_m2, crs), "MULTIPOLYGON")
)
km2 <- function(geometry) as.numeric(sf::st_area(sf::st_transform(geometry, crs))) / 1e6
share <- km2(sf::st_geometry(urban)) / km2(sf::st_geometry(study))
stopifnot(nrow(urban) == length(codes), identical(urban$com, sort(codes)),
          all(sf::st_is_valid(urban)), all(share > 0), all(share <= 1 + 1e-9))

# The file is written with those decimals. The layer is named, so that the
# file does not carry the name of the temporary file it is first written to.
write_polygons <- function(file) {
  sf::st_write(urban, file, layer = "urban_sectors", driver = "GeoJSON", quiet = TRUE,
               layer_options = sprintf("COORDINATE_PRECISION=%d", rules$coordinate_decimals))
}
read_polygons <- function(file) {
  polygons <- sf::st_read(file, quiet = TRUE)
  polygons[order(polygons$com), ]
}

rebuilt_file <- tempfile(fileext = ".geojson")
write_polygons(rebuilt_file)
rebuilt <- read_polygons(rebuilt_file)
stopifnot(all(sf::st_is_valid(rebuilt)), identical(rebuilt$com, urban$com))

if (file.exists(target)) {
  # The cut uses geometric operations whose last digits depend on the version
  # of the geometry library: the file in place must cover the same ground, not
  # hold the same vertices. One hectare of difference per municipality is allowed.
  in_place <- read_polygons(target)
  stopifnot(identical(in_place$com, rebuilt$com), all(sf::st_is_valid(in_place)))
  difference_km2 <- vapply(seq_len(nrow(rebuilt)), function(i) {
    sum(km2(sf::st_sym_difference(sf::st_geometry(in_place)[i], sf::st_geometry(rebuilt)[i])))
  }, numeric(1))
  if (max(difference_km2) > 0.01) {
    stop("The urban sectors in place are not those cut from the source: ", target,
         " (largest difference: ", format(max(difference_km2), digits = 3), " km2)", call. = FALSE)
  }
  message("The urban sectors in place are those cut from the source (largest difference: ",
          format(round(max(difference_km2) * 1e6), big.mark = ","), " m2).")
} else {
  stopifnot(file.copy(rebuilt_file, target))
  message("Urban sectors written: ", target)
}
message(sprintf(
  "%d study municipalities: %d urban in whole and %d in part; urban sectors of %s km2 out of %s km2; %s vertices",
  nrow(urban), sum(share > 1 - 1e-9), sum(share <= 1 - 1e-9),
  format(round(sum(km2(sf::st_geometry(urban)))), big.mark = ","),
  format(round(sum(km2(sf::st_geometry(study)))), big.mark = ","),
  format(nrow(sf::st_coordinates(urban)), big.mark = ",")
))
