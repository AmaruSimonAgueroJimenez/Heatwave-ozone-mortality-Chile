# Data

The data are not part of the repository. `Data/Input` and `Data/Derived` are ignored by git; `Data/input_manifest.csv` is tracked.

## Data/Input

Raw inputs, exactly as received. Scripts only read from this folder; nothing here is edited or overwritten. The layout below is the default of `config/config.yml`; a machine that keeps the files elsewhere sets its own paths in `config/local.yml` (see `config/local.example.yml`).

| Path under `Data/Input` | Content | Source |
|-------------------------|---------|--------|
| `CR2MET/CR2MET_v2.5_best_tmax_TS_comunas_1980_2025.csv` | Daily maximum temperature at one point of each of the 33 municipalities, 1980 to 2025: the main temperature series | CR2MET v2.5, Center for Climate and Resilience Research (CR)2; series extracted by the author of CR2MET and received on 3 December 2026; see below |
| `CR2MET/CR2MET_v2.5_best_tmin_TS_comunas_1980_2025.csv` | Daily minimum temperature at the same points, 1980 to 2025 | Same source |
| `CR2MET/CR2MET_tmax_v2.5_day_COM_TS_1980_2021.csv` | Daily maximum temperature of the whole territory of each municipality, 1980 to 2021: the other temperature series, kept as a sensitivity analysis | CR2MET v2.5, Center for Climate and Resilience Research (CR)2 |
| `CR2MET/CR2MET_tmin_v2.5_day_COM_TS_1980_2021.csv` | Daily minimum temperature of the whole territory of each municipality, 1980 to 2021 | CR2MET v2.5, Center for Climate and Resilience Research (CR)2 |
| `SINCA/1_04_daily_interpolated_opr.csv` | Daily ozone, PM2.5, PM10, NO2, humidity, temperature and wind interpolated to 33 municipalities; values within each monitor's operational period | Project team, from SINCA monitors; version received on 16 November 2026 |
| `SINCA/1_04_daily_interpolated_all.csv` | Same series, also with values modelled outside each monitor's operational period | Project team, from SINCA monitors; version received on 16 November 2026 |
| `SINCA_interpolation/imputed_series.RData` | Station series and station coordinates used by the interpolation, 2009 to 2020 | <https://github.com/ClimChange-NewbornHealth/pollution-interpolation-kriging-idw>, folder `Data`, commit `da97422` |
| `SINCA_interpolation/interpolation_locations.RData` | One target point per municipality | Same repository and commit |
| `SINCA_interpolation/municipalities_shape.RData` | Polygons of the 33 municipalities | Same repository and commit |
| `SINCA_hourly/o3/horario/RM_<station>_horario_2000-01-01_2026-09-03.csv` | Hourly ozone of the 11 stations listed in `config/stations.csv`, with the validation status of each record | SINCA, Ministry of the Environment, <https://sinca.mma.gob.cl>: hourly records of each station from 1 January 2000 to 3 September 2026 |
| `CAMS_EAC4/cams_eac4_<yyyymm>_chile_pixeles.nc` | CAMS global reanalysis (EAC4), one file per month from January 2009 to January 2021 | Copernicus Atmosphere Monitoring Service; see below |
| `DEIS/defunciones_RM_2009_2020_extracto.csv` | Deaths of residents of the Metropolitan Region, 2009 to 2020 | Cut from the public DEIS file by `Code/05_deis_extract.R`; see below |
| `DEIS/urgencias_RM_2009_2020_extracto/urgencias_RM_<year>_extracto.csv` | Emergency visits of the establishments of the health services of the Metropolitan Region, warm-season days of 2009 to 2020: one file for each public file of 2008 to 2020. Annex of deliverable 2 | Cut from the public DEIS files by `Code/07_emergency_extract.R`; see below |
| `DEIS/establecimientos_deis.csv` | Catalogue of health establishments: code, name, kind and municipality. Annex of deliverable 2 | DEIS, Ministry of Health of Chile, open data |
| `GRD/grd_santiago_2019_2020_extracto.csv` | Hospital discharges of residents of the study municipalities admitted in the warm-season months of 2019 and 2020. Annex of deliverable 2 | Cut from the public files of discharges with diagnosis-related groups (FONASA) by `Code/08_grd_extract.R`; see below |
| `INE/censo_proyecciones_ano_edad_genero.parquet` | Population projections 2002 to 2035 by municipality, sex and single year of age (0 to 79, and one group for 80 or more), long format | INE, estimates and projections of population by municipality, base 2017 |
| `DEIS/AtencionesUrgencia/AtencionesUrgencia<year>.csv` | Public yearly files of emergency visits, 2008 to 2020, the whole country. Not needed to run the analysis: only `Code/07_emergency_extract.R` reads them | DEIS, Ministry of Health of Chile, open data |
| `GRD/publico/GRD_PUBLICO_<year>.csv` | Public yearly files of hospital discharges with diagnosis-related groups, years of discharge 2019 to 2022, the whole country. Not needed to run the analysis: only `Code/08_grd_extract.R` reads them | National Health Fund (FONASA), open data |
| `chilemapas/mapa_comunas.rda` | Outlines of the municipalities of Chile. Not needed to run the analysis: only `Code/06_region_polygons.R` reads it | Data file of the R package `chilemapas` 0.3.1; see below |
| `urban_sectors/ComunasGS.shp`, with its `.shx`, `.dbf` and `.prj` | The municipalities of Greater Santiago clipped by an urban limit: 34 polygons. Not needed to run the analysis: only `Code/09_urban_sectors.R` reads them | File of the data analyst, April 2020; the source of the urban limit is to be confirmed; see below |

### The inputs are checked

`Data/input_manifest.csv` lists each input file with its size and MD5 checksum: 182 files of the sixteen inputs that the analysis reads, 1,689 MB, and the files that it does not need: the public DEIS file of deaths, the data file of `chilemapas`, the source polygons of the urban sectors, and the public yearly files of emergency visits and of hospital discharges. Every script checks the inputs it reads against the manifest and stops if a file is missing or is not the listed one, so a result cannot come unnoticed from another version of a file. `Rscript Code/03_input_manifest.R` checks all the inputs at once.

After a deliberate change of input, for example a new delivery of the interpolated series, `Rscript Code/03_input_manifest.R --write` writes a new manifest. Commit it together with the results that the new input produces.

### Notes on some inputs

- **Deaths.** The extract holds the header of the public file `DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.csv` (open data of DEIS, Ministry of Health of Chile; 870 MB, 3,182,446 deaths) followed by its 473,568 rows with year of death 2009 to 2020 and region of residence Metropolitana de Santiago, in their original order, with all the columns and the original bytes (Latin-1, semicolons). `Code/05_deis_extract.R` cuts it and checks it; the rule is in `config/config.yml` under `deis_extract`. The public file is not needed to run the analysis: to use it, place it under `Data/Input/DEIS` or give its path as `deis_official` in `config/local.yml`.
- **Emergency visits.** The public files are one per year (`AtencionesUrgencia<year>.csv`; Latin-1, semicolons; 6.3 GB for 2008 to 2020), with one row per establishment, day and cause. Each file of the extract holds the header of its public file followed by the rows of the establishments of the six health services of the Metropolitan Region (codes starting with 09 to 14) whose date is a warm-season day of 2009 to 2020, in their original order and with their original bytes: 6,100,272 rows in 13 files. Six of the public files (2008 to 2011, 2013 and 2014) write the month before the day when the day is 12 or less; a row is kept by the date it has once read as `emergency: day_month_exchanged_files` says, which is the reading that gives every row the epidemiological week it carries. The files of 2008 to 2011 hold the days of the epidemiological year: 1 to 3 January 2009 are in the file of 2008. `Code/07_emergency_extract.R` cuts the extract again from the public files and compares it with the manifest.
- **Hospital discharges.** The public files are one per year of discharge (`GRD_PUBLICO_<year>.csv`; UTF-8, fields separated by `|`, 129 columns), from 2019. The extract is one file with 18 of those columns (`hospital_admissions: columns`) and the 241,140 rows of the files of 2019 to 2022 whose municipality of residence is one of the 33 study municipalities and whose day of admission is in a warm-season month of 2019 or 2020. The records carry an encrypted identifier of the patient, which the scripts use in their checks and write to no dataset. `Code/08_grd_extract.R` cuts the extract again from the public files and compares it with the manifest.
- **Hourly ozone.** SINCA keeps validating records after they are published, so files downloaded later can differ from these. The folder may hold other pollutants and stations: the scripts read only the 11 files named by `station_series: hourly_file_pattern`.
- **CAMS reanalysis.** The files hold the 268 native cells of 0.75 degrees that intersect Chile, at the native 3-hourly UTC time steps, with no resampling. The variable used is `o3`: ozone mass mixing ratio of the full chemistry scheme (`go3`, GRIB parameter 210203), in kg/kg, analysis, on a model level that the files do not name. A local day ends three hours into the next UTC day, so the months needed for 2009 to 2020 run from January 2009 to January 2021; the scripts read exactly those 145 files, whatever else the folder holds.
- **Population.** A long-format copy of the INE projections, with columns `cut_region`, `region`, `cut_provincia`, `provincia`, `cut_comuna`, `comuna`, `edad`, `año`, `población` and `género`.
- **Interpolated series and CR2MET.** Delivered by the project team. The checksum of the manifest is what identifies the version in use.
- **CR2MET at the points of the municipalities.** Two files, maximum and minimum temperature, with the columns `year`, `month`, `day` and one column for each of the 33 municipalities, headed by its name; every day from 1 January 1980 to 31 December 2025, 29 February included. The files do not carry the coordinates of the points nor say how each value was taken from the grid, which is to be confirmed with their author. They came with four more files that the analysis does not read and the manifest does not list: the precipitation at the same points, and the three variables for the polygons of urban entities of the country, several for each municipality and without weights to combine them. Which series is the main one is set in `temperature: series_main` of `config/config.yml`.
- **Outlines of the municipalities.** `mapa_comunas.rda` is the file `data/mapa_comunas.rda` of the R package `chilemapas`, version 0.3.1 (M. Vargas; commit `3642507` of <https://github.com/pachadotdev/chilemapas>, Apache License 2.0): the municipalities of Chile, prepared by its author from data of INE and SUBDERE, simplified and without geodetic precision. `Code/06_region_polygons.R` cut from it the 52 municipalities of the Metropolitan Region into `config/metropolitan_region.geojson`, which is part of the repository and is what the maps of deliverable 1 read. The data file is not needed to run the analysis: with it in place, under `Data/Input/chilemapas` or at the path given as `chilemapas_comunas` in `config/local.yml`, that script checks the file of the repository against it.
- **Urban sectors.** `ComunasGS.shp` holds the urban part of 34 municipalities of Greater Santiago, the 33 of the study and San Bernardo, in SIRGAS 2000. By its metadata (`ComunasGS.shp.xml`, kept beside it) it was made in April 2020 by clipping the municipal division of the country (División Político Administrativa, of INE and SUBDERE) with an urban limit; the metadata do not name the source of that limit, which is to be confirmed. `Code/09_urban_sectors.R` cut from it the urban sector of each study municipality into `config/urban_sectors.geojson`, which is part of the repository and is what the maps read when they are limited to the urban sectors: the polygon of each municipality is that of `config/metropolitan_region.geojson`, and only the urban limit comes from this file. The source files are not needed to run the analysis: with them in place, under `Data/Input/urban_sectors` or at the path given as `urban_sectors_dir` in `config/local.yml`, that script checks the file of the repository against them.

## Data/Derived

Datasets created by the scripts in `Code/`. They can be deleted and rebuilt from the inputs at any time.

| File | Script | Content |
|------|--------|---------|
| `exposure_temperature.csv` | 10 | Temperature and heatwave indicators by municipality and day, from the main temperature series |
| `exposure_temperature_alternative.csv` | 10 | The same columns for the other temperature series, for the sensitivity analysis |
| `exposure_air_pollution.csv`, `exposure_air_pollution_all.csv` | 11 | Delivered interpolated series, versions `opr` and `all` |
| `ozone_station_daily.csv` | 12 | 24-hour mean and MDA8 of ozone by station and day |
| `ozone_rebuilt_municipal.csv` | 12 | Ozone rebuilt from validated hourly records, by municipality and day |
| `exposure_2009_2020.csv` | 13 | The exposure dataset |
| `validation_loso_predictions.csv` | 14 | Leave-one-station-out predictions |
| `municipality_polygons.geojson`, `interpolation_points.csv`, `ozone_station_points.csv` | 15 | Geometries in open formats |
| `cams_ozone_daily.csv`, `cams_city_daily.csv` | 16 | CAMS ozone by cell and day of the study years, and city-wide daily series |
| `deaths_clean.csv` | 20 | One row per death, with cause, age and sex groups |
| `case_crossover.csv`, `exposure_lagged.csv` | 21 | Case-crossover dataset and exposures at lags 0 to 3 |
| `case_crossover_analytic.csv` | 23 | The case-crossover dataset with the heatwave, the high ozone and the compound category of the working definitions at lags 0 to 3, ready for the models |
| `emergency_visits.csv` | 24 | Emergency visits by establishment, day with a report and cause, with the five age groups of the source (annex of deliverable 2) |
| `hospital_admissions.csv` | 25 | One row per discharge record: admission, municipality of residence, hospital, sex, age, type of admission, principal diagnosis and cause groups (annex of deliverable 2) |
| `emergency_analytic.csv`, `admissions_analytic.csv` | 26 | The emergency visits by establishment and day, and the urgent admissions with their referent days, each with the exposure of the working definitions at lags 0 to 3 (annex of deliverable 2) |
| `py_exposure_2009_2020.csv` | `docs/py_01_exposure.qmd` | The exposure dataset rebuilt in Python |
| `reproduction_check.csv` | `run_all.R` | Each table of `Output/Tables` against its copy from before the run |
| `run_all_log.txt`, `run_python_log.txt` | `run_all.R`, `run_python.py` | What every step of the last run printed |

Scripts 17 to 19, 22 and 30 to 50 write no dataset: their results are the tables of `Output/Tables` and the figures of `Output/Figures`, which are tracked in the repository. Scripts 23 to 26 write their tables there as well. `config/pipeline.yml` lists every file that each script writes.
