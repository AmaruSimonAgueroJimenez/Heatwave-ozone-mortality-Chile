# 06_region_polygons.R
# Cuts the polygons of the municipalities of the Metropolitan Region from the
# data file of the R package chilemapas.
#
# Not a step of the pipeline: run_all.R does not call it, because the file it
# writes is part of the repository and the data file of the package is not
# needed to run the analysis. The script records how the file was obtained. It
# writes the file when it is absent, and otherwise checks that the file in
# place is what the data file gives.
#
# The maps of deliverable 1 draw these polygons: the 33 study municipalities
# over the other municipalities of the region. They are simplified outlines
# for reference, without geodetic precision and without legal validity, as
# the package says: nothing is computed from them.
#
# Input
#   inputs$chilemapas_comunas   data/mapa_comunas.rda of the R package
#                               chilemapas 0.3.1 (M. Vargas, Apache License
#                               2.0), commit 3642507 of
#                               github.com/pachadotdev/chilemapas: the
#                               municipalities of Chile, prepared by its
#                               author from data of the National Statistics
#                               Institute (INE) and the Undersecretariat of
#                               Regional Development (SUBDERE)
# Output
#   config/metropolitan_region.geojson   one polygon per municipality of the
#                                        region, WGS 84, with its INE code;
#                                        written only when it does not exist

suppressPackageStartupMessages(library(sf))
source(here::here("Code", "00_setup.R"))

rules <- get_param("maps")
target <- here::here(rules$region_polygons_file)

package_data <- new.env()
load(input_path("chilemapas_comunas"), envir = package_data)   # checked against the manifest
all_municipalities <- package_data$mapa_comunas
stopifnot(
  is.data.frame(all_municipalities),
  all(c("codigo_comuna", "codigo_region", "geometry") %in% names(all_municipalities)),
  inherits(all_municipalities$geometry, "sfc")
)

in_region <- all_municipalities$codigo_region == rules$region_code
region <- sf::st_sf(
  com = as.integer(all_municipalities$codigo_comuna[in_region]),
  geometry = sf::st_transform(all_municipalities$geometry[in_region], 4326)
)
region <- region[order(region$com), ]
stopifnot(
  nrow(region) == rules$region_municipalities, !anyDuplicated(region$com),
  all(sf::st_is_valid(region)),
  all(study_municipalities()$code %in% region$com)
)

# Coordinates are written with a fixed number of decimals (5 decimals of a
# degree are about one metre). The layer is named, so that the file does not
# carry the name of the temporary file it is first written to.
write_polygons <- function(file) {
  sf::st_write(region, file, layer = "metropolitan_region", driver = "GeoJSON", quiet = TRUE,
               layer_options = sprintf("COORDINATE_PRECISION=%d", rules$coordinate_decimals))
}
read_polygons <- function(file) {
  polygons <- sf::st_read(file, quiet = TRUE)
  polygons[order(polygons$com), ]
}

rebuilt_file <- tempfile(fileext = ".geojson")
write_polygons(rebuilt_file)
rebuilt <- read_polygons(rebuilt_file)
stopifnot(all(sf::st_is_valid(rebuilt)), identical(rebuilt$com, region$com))

if (file.exists(target)) {
  in_place <- read_polygons(target)
  same_vertices <- identical(in_place$com, rebuilt$com) &&
    nrow(sf::st_coordinates(in_place)) == nrow(sf::st_coordinates(rebuilt))
  if (!same_vertices ||
      max(abs(sf::st_coordinates(in_place)[, 1:2] - sf::st_coordinates(rebuilt)[, 1:2])) >
        10^-rules$coordinate_decimals) {
    stop("The polygons in place are not those cut from the data file of chilemapas: ",
         target, call. = FALSE)
  }
  message("The polygons in place are those cut from the data file of chilemapas.")
} else {
  stopifnot(file.copy(rebuilt_file, target))
  message("Polygons written: ", target)
}
message(nrow(region), " municipalities of region ", rules$region_code, ", ",
        nrow(sf::st_coordinates(region)), " vertices")
