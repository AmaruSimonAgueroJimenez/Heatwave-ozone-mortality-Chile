# Heatwaves, ozone and mortality in Santiago, Chile

Code for the study *Combined effect of extreme temperature and ozone on mortality: evidence from Chile*.

The study asks whether simultaneous exposure to heatwaves and elevated ambient ozone has a combined effect on mortality that is larger than the sum of their separate effects. It covers the urban municipalities of Santiago (Santiago Province plus Puente Alto) during the warm seasons, 1 November to 31 March, of 2009 to 2020.

Reports, once GitHub Pages is enabled for the `docs/` folder: <https://amarusimonaguerojimenez.github.io/Heatwave-ozone-mortality-Chile/>

## Design

- Space-time-stratified case-crossover: each death is compared with the other days of the same municipality, year, month and day of the week.
- Conditional logistic regression for heatwave only, ozone only and compound exposure.
- Additive interaction between heatwave and ozone (REOI, AP, S).
- Attributable mortality burden by municipality, year and age group.
- Sensitivity analyses: alternative heatwave and ozone definitions, the other temperature series, adjustment for PM2.5, NO2 and humidity, all the lags in one model, distributed lag non-linear model of temperature.

## Status

| Deliverable | Content | State |
|---|---|---|
| 1 | Methodology, exposure dataset 2009-2020, data checks, maps of the exposure for every definition, time series of every municipality | Done: scripts 10 to 13, 18 and 19, page `docs/deliverable_1_exposure` |
| | Validation of the ozone exposure | Done: scripts 12, 14, 16 and 17, same page |
| 2 | Methodology, verification of the death records, clean deaths dataset, mortality by cause, age, sex, municipality and year, deaths in time and in space, case-crossover dataset with its checks and the analytic dataset | Done: scripts 20 to 23, page `docs/deliverable_2_mortality` |
| 2, annex | Emergency visits of the public network (DEIS) and admissions to the public hospitals (GRD): verification of the records, clean datasets, description by cause, age, place and time, and analytic datasets linked to the exposure. Not outcomes of the analysis plan | Done: scripts 24 to 26, with scripts 07 and 08 for the extracts, page `docs/deliverable_2_annex_morbidity` |
| 3 | Methodology, models, additive interaction, subgroups, scenarios of the compound exposure, exposure and model with the best fit, attributable burden and fractions | Done with the working definitions: scripts 30 to 34, page `docs/deliverable_3_models` |
| 4 | Methodology, sensitivity analyses, distributed lag models and vulnerability by age, each for every cause of death, publication figures | Done with the working definitions: scripts 40, 41, 42 and 50, page `docs/deliverable_4_sensitivity`. Final report pending |
| 4, continued | The sensitivity analyses, the lags and the age groups for every scenario of the compound exposure and in each of the three models of deliverable 3, with one tab per cause of death | Done with the working definitions: script 43, page `docs/deliverable_4_scenarios` |

Every result depends on working definitions that the principal investigator has still to confirm. They are listed below and marked `TO CONFIRM` in `config/config.yml`.

## Repository structure

```
Heatwave-ozone-mortality-Chile.Rproj   RStudio project: open this file to work on the project
_quarto.yml                            Quarto options shared by all reports
config/config.yml                      Study parameters, read by every script
config/municipalities.csv              The 33 municipalities: INE code and name
config/stations.csv                    The 11 ozone stations: SINCA code and name
config/pipeline.yml                    The scripts of the pipeline: what each one needs and writes
config/metropolitan_region.geojson     Outlines of the 52 municipalities of the region, for the maps
config/urban_sectors.geojson           Urban sector of each study municipality, the area a map can be limited to
config/municipality_abbreviations.csv  Abbreviation of each study municipality on the maps
config/heatwave_thresholds_reference.csv  Thresholds published by the reference study, for a check
config/icd10_chapters.csv              The 22 chapters of the ICD-10: codes and titles
config/emergency_causes.csv            Causes of the emergency visits that are read, with the name the source gives them
config/local.example.yml               Template for machine-specific paths
Code/                                  R scripts, run in numerical order, and the two runners
Code/run_all.R                         Runs the whole R pipeline with one command
Code/run_python.py                     Renders the Python reports with one command
tests/test_methods.R                   Checks of the shared functions
Data/Input/                            Raw inputs (not in the repository)
Data/input_manifest.csv                Size and checksum of every input file
Data/Derived/                          Datasets created by the scripts (not in the repository)
Output/Tables/                         Result tables, tracked in the repository
Output/Figures/                        Figures written as files (PDF and PNG) and the maps that
                                       deliverable 1 paints (HTML), tracked in the repository
Output/Models/                         Fitted models (not in the repository)
Output/run_environment.txt             Software of the machine that last ran the R pipeline
Output/run_environment_python.txt      Software of the machine that last rendered the Python reports
docs/                                  Reports: .qmd sources and rendered .html, served by GitHub Pages
renv.lock                              R version and package versions that produced the tracked results
requirements.txt                       Python packages of the Python reports, with their versions
```

## Scripts

| Script | Purpose |
|--------|---------|
| `00_packages.R` | The list of R packages of the project and the function that installs the missing ones. |
| `00_setup.R` | Packages, session settings, folders, study parameters and the check of each input against the manifest. Sourced by every script. |
| `01_functions.R` | Functions shared by the scripts. |
| `02_plot_style.R` | Theme and colours of the figures, the function that writes a figure as PDF and PNG, and the functions that draw the maps of the municipalities, whole or limited to their urban sectors, shared by scripts 19, 22 and 50 and by the reports. |
| `03_input_manifest.R` | Checks every input against `Data/input_manifest.csv`; with `--write`, writes the manifest. |
| `04_software.R` | Installs the R packages that are missing, finds Quarto and records the versions of the machine. |
| `05_deis_extract.R` | Cuts the deaths extract from the public DEIS file. Not a step of the pipeline: it documents and checks one input. |
| `06_region_polygons.R` | Cuts the outlines of the municipalities of the Metropolitan Region from the data file of the R package `chilemapas`. Not a step of the pipeline: it documents and checks `config/metropolitan_region.geojson`. |
| `07_emergency_extract.R` | Cuts the emergency extract from the public yearly files of DEIS, with the dates of each file read as the epidemiological week of its rows requires. Not a step of the pipeline: it documents and checks one input. |
| `08_grd_extract.R` | Cuts the hospital discharges extract from the public yearly files of discharges with diagnosis-related groups (GRD). Not a step of the pipeline: it documents and checks one input. |
| `09_urban_sectors.R` | Cuts the urban sector of each study municipality, the part of its polygon inside the urban limit of Greater Santiago, from polygons of the municipalities clipped by that limit. Not a step of the pipeline: it documents and checks `config/urban_sectors.geojson`. |
| `10_exposure_temperature.R` | The 15 heatwave indicators by municipality and day, from CR2MET, with the same calculation for each temperature series of the configuration: the main one, at one point of each municipality, and the series of the whole territory of each municipality. Checks its percentiles against the thresholds published by the reference study, and compares the two series. |
| `11_exposure_air_pollution.R` | Daily ozone, PM2.5, NO2 and humidity by municipality, from the delivered interpolated SINCA series. |
| `12_ozone_station_series.R` | Ozone rebuilt from the hourly SINCA records: 24-hour mean and MDA8 by station, interpolated to the municipalities. |
| `13_exposure_merge_qc.R` | Exposure dataset 2009-2020, alignment checks, ozone categories, compound exposure frequencies. |
| `14_interpolation_validation.R` | Leave-one-station-out cross-validation of IDW and ordinary kriging (the slow step). |
| `15_export_geodata.R` | Municipality polygons and station coordinates in open formats. |
| `16_reanalysis_comparison.R` | Ozone series against the CAMS EAC4 reanalysis. |
| `17_validation_summary.R` | Tables of the ozone validation: station inputs, cross-validation, delivered against rebuilt series. |
| `18_exposure_time_series.R` | Time series of the exposures over the whole study period, for every municipality and for their mean: three tables and seven figures (PDF and PNG). |
| `19_exposure_maps.R` | Maps of the exposure for every definition (percentile, threshold, duration, ozone series, interpolation method, cut-off): the study municipalities, whole or limited to their urban sectors, over the rest of the Metropolitan Region. Three tables, the map of the study area, and the maps that deliverable 1 paints. |
| `20_mortality_deis.R` | Deaths of residents of the study municipalities by cause, age and sex. |
| `21_case_crossover_dataset.R` | Case-crossover dataset and lagged exposures. |
| `22_mortality_description.R` | Checks of the death records (fields, cause coding, days with too few records) and description of the deaths: per day, month and day of the week, the series of every cause group and of every chapter of the ICD-10 (by month, within the warm season, by year and by period of three years), by cause, age and sex in every municipality and year, crude and age-standardised rates of the warm-season months per 100,000, and the maps of the municipalities for every cause, group and measure that deliverable 2 paints. |
| `23_case_crossover_checks.R` | Checks of the case-crossover dataset, missing exposure and informative deaths for every definition, the analytic dataset with the working definitions (`Data/Derived/case_crossover_analytic.csv`) and the codebooks. |
| `24_emergency_visits.R` | Annex of deliverable 2. Emergency visits of the public network in the establishments of the study municipalities: reading of the dates of each file, checks of the records, establishments that report, the dataset of visits and its description by cause, age group, kind of establishment, municipality and time. |
| `25_hospital_admissions.R` | Annex of deliverable 2. Admissions of residents of the study municipalities to the public hospitals with records (2019 and 2020): checks of the records, the admissions dataset and its description by type, cause, age, sex, hospital, municipality of residence and time. |
| `26_morbidity_exposure.R` | Annex of deliverable 2. The emergency visits and the urgent admissions linked to the exposure at lags 0 to 3: the two analytic datasets, their checks, the strata and the admissions whose days differ in exposure, and the codebooks. |
| `30_models_main.R` | Conditional logistic regression, compound exposure and additive interaction, by cause, age and sex, and over the grid of definitions. |
| `31_attributable_burden.R` | Excess deaths attributable to heatwave only, high ozone only and both, by municipality, year and age group. |
| `32_compound_scenarios.R` | The scenarios of the compound exposure: every heatwave definition with every cut-off of the working ozone series, for every cause. Odds ratios of the three exposed categories, each exposure at each level of the other, additive interaction, attributable fractions, deaths attributable to each category (whole period, by year and by municipality) and the deaths of the days with both exposures split into heatwave, ozone and interaction. Checks itself against scripts 13, 30 and 31. |
| `33_exposure_model_choice.R` | Which scenario of the compound exposure fits the deaths best, and which model estimates it best. Every scenario is fitted with the model of each reference study (case-crossover with conditional logistic regression; quasi-Poisson time series in two stages with humidity and PM2.5) and with a model of another type (case time series), each also with the covariates of the others. Fit of each scenario within each model (AIC, QAIC, Akaike weights), the scenario chosen and the same ranks with one warm season left out, the designs compared with the same covariates (precision and Hausman test), and the exposure of a later day as a negative control. Then the exposure chosen is fitted in each model to every cause of death, with the deaths attributable to it, in all and in each municipality, and the deaths attributable to every scenario are computed with the odds ratios of each model, for the outcomes of the choice and then for every cause of death. Checks itself against script 32. |
| `34_result_maps.R` | Maps of the study municipalities for what the models use and give: the days of each category of the compound exposure, and the deaths that each model attributes to them (working definitions with the model of the plan; exposure with the best fit in the three models, for every cause they estimate). Writes what each map shows, its values, and the files that the report paints, with buttons to choose the map. A map whose values can be negative is orange above zero and blue below it. Stops if the days of a category differ between scripts 13, 31 and 33. |
| `40_sensitivity_analyses.R` | For every cause of death (`sensitivity: outcomes`): adjustment for PM2.5, NO2, humidity and temperature, with the mortality burden computed with the adjusted odds ratios; three ozone levels; alternative ozone series; the other temperature series; the model without the strata of the days with few death records and on the deaths before the pandemic (`sensitivity: pandemic_start`). The adjustment and the two series analyses are repeated for the exposure that script 33 chooses (tables `sensitivity_chosen_*`). A fit of a cause with a category without deaths keeps its row, marked as not estimable. |
| `41_distributed_lag_models.R` | For every cause of death (`distributed_lags: outcomes`), all the lags in one model: exposure categories (also over the grid of definitions), temperature (dlnm) and ozone. |
| `42_age_groups.R` | Vulnerability by age, for every cause of death: the compound model on the deaths of each age group (`age_groups` of `config/config.yml`: those of the plan, finer bands and thresholds for the older adults), for the working definitions and for the exposure that script 33 chooses; Cochran's Q test of the difference between the age groups of a set that covers every age; excess deaths of each age group with its own odds ratios. |
| `43_scenarios_in_each_model.R` | Every scenario of the compound exposure (script 32) in each of the three models of deliverable 3 (script 33), for every cause of death: by age group, without the days with few death records, before the pandemic and at each lag, with the heterogeneity between age groups and the excess deaths. The three models are fitted with shared functions (`fit_daily_models()` of `Code/01_functions.R`); the script stops if its fits differ from those of scripts 33, 42, 40 and 32 where they overlap |
| `50_figures_publication.R` | Publication figures in PDF and PNG, drawn from the result tables: figures 1 to 7 with the working definitions, figures 8 and 9 with the odds ratios and the excess deaths of every scenario of the compound exposure. |
| `run_all.R` | The R pipeline with one command: software, inputs, checks of the methods, every script in order, the R reports, and the comparison of the tables with those from before the run. |
| `run_python.py` | The Python reports with one command: prepares the Python packages and renders `docs/py_*.qmd`. Separate from the R pipeline, which does not need Python. |

## Reports

One page for each deliverable of the data analysis, with one section for each product that was requested, and three pages that repeat the analysis in Python.

| Report | Language | Content |
|--------|----------|---------|
| `docs/index` | | Overview and open decisions |
| `docs/deliverable_1_exposure` | R | Deliverable 1: methodology (sources of the data and definitions), verification and quality control of the exposure data, validation of the ozone exposure, exposure dataset 2009-2020, municipal maps of every definition of the exposures, and time series of single and compound exposure for every municipality and for their mean. Its long parts are divided into tabs |
| `docs/deliverable_2_mortality` | R | Deliverable 2: methodology (design, death records, selection, cause groups, checks of the records, rates, referent days), verification of the death records, clean deaths dataset, mortality summary by cause, age, sex, municipality and year, deaths in time (with the series of every cause group and of every chapter of the ICD-10) and in space with maps for every cause, group and measure, case-crossover dataset with its checks, the exposure at lags 0 to 3, the informative deaths and the analytic dataset |
| `docs/deliverable_2_annex_morbidity` | R | Annex of deliverable 2: emergency visits (DEIS) and hospital admissions (GRD), which are not outcomes of the analysis plan. Methodology, selection, the reading of the dates of the emergency files, checks of the records, establishments, causes, age, visits and admissions in time and by municipality, the datasets and the two analytic datasets linked to the exposure |
| `docs/deliverable_3_models` | R | Deliverable 3: methodology (models, additive interaction, scenarios, attributable burden and fractions, with their formulas, and the reference studies), main models, additive interaction, subgroups, scenarios of the compound exposure, the exposure and the model with the best fit (the models of the two reference studies and a model of another type, each model and each exposure in its tab, the chosen ones open), each model for each cause of death (odds ratios and attributable deaths of the exposure chosen), every scenario in each model (odds ratios and excess deaths of the 45 scenarios in the three models), attributable mortality burden for the working definitions and for each scenario, maps of the exposure and of the deaths each model attributes to it by municipality (each map with its table), points to settle (preliminary) |
| `docs/deliverable_4_sensitivity` | R | Deliverable 4: methodology (adjustments, reference category, ozone series, lag models, causes of death, age groups), sensitivity analyses, all the lags in one model, the exposure of best fit and vulnerability by age, each with one tab per cause of death, publication figures (preliminary) |
| `docs/deliverable_4_scenarios` | R | Deliverable 4, continued: for every scenario of the compound exposure and each of the three models of deliverable 3, the covariates, the days with few death records, the period before the pandemic, the lags and the age groups, with one tab per cause of death, each with its figure and its table |
| `docs/py_01_exposure` | Python | Independent rebuild of the exposure dataset, compared with R |
| `docs/py_02_models` | Python | Independent rebuild of the mortality selection and the models, compared with R |
| `docs/py_03_burden_sensitivity_lags` | Python | Independent rebuild of the burden, the adjusted models and the models with all the lags, compared with R |

All code is shown folded inside each report, and each section names the scripts and the files behind its tables and figures. Each table has a button that saves it as an Excel file and each figure a button that saves it as a PNG at 600 dpi; both are written by the browser from what the page holds, with no other program.

The files of `docs/` whose names start with `_` are shared by the reports: `_nav.html` is the bar of links at the top, `_downloads.html` adds the download buttons, `_tabs.html` opens the tab of the section a link points to, and `_prune_icons.ts` is run by Quarto after each render to remove from the page the icon classes it does not use. `_maps.html` paints the maps of deliverables 1 and 2 that the reader chooses: the definition or the cause, the area each municipality is painted on (its urban sector or its whole territory) and whether the study municipalities carry their abbreviation, their value or no label. It saves the map on screen as a PNG at 600 dpi or as SVG.

## Getting started

Place the inputs under `Data/Input` as described in [Data/README.md](Data/README.md), or copy `config/local.example.yml` to `config/local.yml` and point it to where they are. Then two commands run everything. They are independent: the R pipeline does not need Python.

### The R pipeline

Open `Heatwave-ozone-mortality-Chile.Rproj` in RStudio and press Source on `Code/run_all.R`, or type `source("Code/run_all.R")`. From a terminal in the project folder the command is `Rscript Code/run_all.R`.

It needs R 4.3 or later and Quarto, which comes with RStudio. Everything else is done by the script, in this order:

1. It installs the R packages that are missing, from CRAN.
2. It checks every input against `Data/input_manifest.csv`.
3. It runs the checks of the methods.
4. It runs the scripts in numerical order, each in a fresh R session.
5. It renders the R reports.
6. It compares each table with its copy from before the run.

What every step prints is kept in `Data/Derived/run_all_log.txt`. A complete run takes about two and a half hours on two cores; scripts 12, 14, 30 and 43 (about 20, 70, 15 and 35 minutes there) use up to eight cores, and on a laptop with eight it took 14 minutes before script 43 was added. `options(mc.cores = 4)` or the environment variable `MC_CORES` sets another number.

No other program has to be installed. On macOS the PDF device of R that embeds the fonts (`cairo_pdf`) needs XQuartz; where it does not open, the PDF figures are drawn with the standard `pdf` device, and the PNG figures are the same either way.

| Option | Effect |
|---|---|
| `--from=30` | Starts at script 30, after a run that stopped there. The software, the inputs and the checks of the methods are always done. |
| `--no-install` | Stops if an R package is missing, instead of installing it. |

In RStudio the options are given before sourcing: `run_all_arguments <- "--from=30"; source("Code/run_all.R")`.

The scripts can also be run one by one from RStudio, in numerical order, and one report is rendered with `quarto render docs/deliverable_3_models.qmd`. On Windows the scripts run on one core, because R cannot fork processes there.

**A report runs the scripts that have not been run.** `config/pipeline.yml` lists, for each script, the scripts it needs and the files it writes. A report that is rendered on its own looks for the files of the scripts it reads from: a script with a missing file is run then, after the scripts it needs whose files are missing too, each in a fresh R session, and a script whose files exist is not run again (`run_missing_scripts()` in `Code/01_functions.R`). This fills in what has not been run, and nothing more: it does not notice a change in the code, in the inputs or in `config/config.yml`. After such a change, `Code/run_all.R` is what brings every file up to date.

### The Python reports

`python3 Code/run_python.py`, from a terminal in the project folder, after the R pipeline: the Python reports compare their own results with the tables written by R.

It needs Python 3 and Quarto. If the Python that runs it has the packages of `requirements.txt` in those versions, it uses them. Otherwise it creates an environment for this project in the cache folder of the user, outside the project folder, installs the packages there, and renders the reports with it. With `--no-install` it installs nothing and stops if a package is missing. What it prints is kept in `Data/Derived/run_python_log.txt`.

To publish the reports, enable GitHub Pages for the `docs/` folder of the `main` branch in the repository settings.

## Study parameters and open decisions

All parameters are in `config/config.yml`; no script holds a parameter of its own. A parameter set to `null` stops any script that needs it. The working values still to be confirmed:

- Temperature series: the CR2MET series at one point of each municipality (working value since 8 December 2026, `temperature: series_main` of `config/config.yml`) or the series of the whole territory of each municipality, which was the main one until then and is kept as a sensitivity analysis. The files of the points do not carry the coordinates of the points nor say how each value was taken from the grid: to be confirmed with their author.
- Handling of 29 February, absent from the CR2MET series of the whole territory of each municipality. The series at the points has those days.
- Ozone series for the main analysis: delivered 24-hour mean, 24-hour mean rebuilt from validated hourly records, or MDA8 (the metric named in the analysis plan).
- Use of validated SINCA records only.
- Interpolation method for the main analysis: inverse distance weighting or ordinary kriging.
- Percentile cut-offs of ozone computed within each municipality.
- Treatment of kriging values below zero.
- Headline heatwave definition and ozone cut-off of the models.
- Primary lag: the day of exposure (working value), the day after, or the four lags together.
- Reference category: every non-heatwave day at or below the ozone cut-off (working value), or ozone at or below the 50th percentile as worded in the plan.
- Scale of temperature in the continuous models: percentile within the municipality (working value) or degrees Celsius.
- Age groups of the rates per 100,000, which are rates of the warm-season months and not annual rates: the INE projections by municipality end in one group for 80 years or more, so the groups 65-84 and 85 or more of the plan have no denominator.
- The warm-season months of the pandemic (2020): kept (working value), or excluded. The deaths coded as COVID-19 (U07.1 and U07.2, `mortality_description: covid19_codes`) are not an external cause and are outside non-accidental mortality as the plan defines it (A00-R99): they do not enter the outcome, and deliverable 2 leaves them out of every group it describes, all causes included.
- Five days at the end of December (2013, 2016 and 2017) that lack most of their death records: kept (working value), or left out in a sensitivity analysis.
- Ischemic stroke: I63 as in the plan, with or without the strokes not specified as ischemic or hemorrhagic (I64).
- Breaks in the series of the specific causes: the deaths of several chapters of the ICD-10 change abruptly from one year to the next (endocrine diseases from 2018, ill-defined causes from 2017), and the respiratory and hypertensive groups rise with pneumonia and essential hypertension. To ask DEIS whether the certification or the coding of the underlying cause changed.
- Standard population of the age-standardised rates: the 33 municipalities over the study years (working value).
- Age groups of the analysis by age of deliverable 4 (`age_groups` of `config/config.yml`): the three of the plan, and, as a proposal, children under five, ten-year bands among the older adults and the thresholds of 65 and of 75 years.
- Resolution of the figures of deliverable 4 that are repeated for every cause of death (`figures: png_dpi_cause_tabs`, 300 dpi as a working value; the other figures are stored at 600 dpi), which keeps the page within the size that GitHub accepts for a file.
- Second page of deliverable 4 (`docs/deliverable_4_scenarios`): the cause groups fitted (`scenario_models: outcomes`), the resolution of its figures (`figures: png_dpi_scenario_pages`, 200 dpi as a working value) and how far their axis shows a confidence interval (`figures: scenario_pages_odds_ratio_axis`).
- Abbreviations of the study municipalities on the maps (`config/municipality_abbreviations.csv`).
- Area of the maps: each municipality is painted on its urban sector (`maps: default_area` of `config/config.yml`, set by the data analyst on 8 December 2026), and the reader can change it to the whole territory. The source of the urban limit behind `config/urban_sectors.geojson` is to be confirmed.
- Annex of deliverable 2, emergency visits and hospital admissions: whether these sources, which are not in the analysis plan, enter the study; and, if they do, the establishments, the admissions and the months of the pandemic that an analysis would use. Six of the yearly files of emergency visits are read with the month before the day when the day is 12 or less, the only reading that gives every row the epidemiological week it carries (`emergency: day_month_exchanged_files`).

Settled: the percentiles of temperature. The principal investigator refers their calculation to the article of the reference study and to its code, and they are computed as in that code: within each municipality, over all the days of the year of the reference years, which the analysis plan of this study sets to 1990-2020. Applied to the years of the reference study, 1980-2021, script 10 returns the thresholds published in its repository, and stops if it does not. The principal investigator confirmed on 27 November 2026 that the percentiles are computed over the whole period, not over the warm season only.

## Reproducibility

The project is built to give the same results on another computer, and to say so when it does not.

- **One folder, relative paths.** Scripts and reports find the project through the RStudio project file (`here::here()`). No script sets a working directory or holds a path of a particular computer; where the inputs are on a machine, if not under `Data/Input`, goes in `config/local.yml`, which is not tracked.
- **Parameters in one place.** Every parameter is in `config/config.yml`.
- **Checked inputs.** `Data/input_manifest.csv` gives the size and MD5 checksum of each input file. Every script and report checks the inputs it reads and stops if one is missing or is not the listed file.
- **Recorded software.** Each run writes the system, the versions of R, Quarto and the packages, and how they differ from `renv.lock`, to `Output/run_environment.txt`; the Python runner does the same in `Output/run_environment_python.txt`. They describe the machine that produced the tracked results. `renv.lock` holds the complete set of R packages of the first machine tested (R 4.3.3) and `requirements.txt` the Python versions. The runners install what is missing: `Code/run_all.R` the current CRAN version of an R package, `Code/run_python.py` the versions of `requirements.txt`. To work with exactly the R packages of `renv.lock`, run `renv::activate()` and then `renv::restore()`, which installs them in a library of the project.
- **Nothing left to the machine.** The collation is fixed, so text sorts in the same order under any language setting. The session must use UTF-8, which is what R does on macOS, on Linux with a UTF-8 language setting and on Windows from R 4.2: `Code/00_setup.R` stops otherwise, because a configuration file read in another encoding would be cut short without an error. The files of `config/` are plain ASCII, and a file that cannot be read whole stops the run. Times are handled in UTC with the offset of the configuration. The analysis uses no random numbers; the checks of the methods do, with a fixed seed. The results do not depend on the number of cores; a parallel job that fails stops the run, and the jobs of a worker process that dies are run again. The linear algebra library is asked for one thread: with several, the worker processes can crash (they did on macOS with Apple's Accelerate). The 8-hour running sums are added window by window, so that they carry no rounding error that depends on the processor.
- **One iterative estimate.** The pooled estimates of the two-stage model of script 33 (in `selection_fit.csv`, `selection_negative_control.csv`, `selection_causes.csv`, `selection_causes_burden.csv`, `selection_causes_burden_by_municipality.csv`, `selection_burden.csv`, `selection_scenario_causes.csv` and `selection_scenario_causes_burden.csv`, and from them the maps of script 34) come from restricted maximum likelihood, which the R package metafor finds by iteration. On one machine a second run gives the same bytes, with one worker process as with two. These tables have not been compared between machines or between versions of the package, where their last digits may differ beyond the tolerance.
- **From the inputs, every time.** `Code/run_all.R` runs each script in a fresh R session, in numerical order. It compares each table with its copy from before the run: identical, equal within a relative tolerance of 1e-8 (`reproduction: tolerance`), or different. After a complete run it ends with an error if any table, figure, dataset or R report of the project was not written by the run, or if the files of the scripts are not those that `config/pipeline.yml` lists.

**What has been tested.** Two machines have run the whole pipeline from the inputs.

| | First machine | Second machine |
|---|---|---|
| System | Linux, Intel-type processor (x86_64) | macOS, Apple silicon (arm64) |
| R and packages | R 4.3.3, the versions of `renv.lock` | R 4.5.2, the CRAN versions of November 2026 (`Output/run_environment.txt`) |
| Linear algebra library | reference BLAS | Apple's Accelerate |
| Worker processes, time | 2, 116 minutes | 8, 14 minutes |

On each machine a second run gives the results of the first. On the first machine, a copy of the project holding only the tracked files and the inputs rebuilt everything with `Code/run_all.R`: every dataset, table and PNG figure had the same bytes as in earlier builds made in another folder and under another language setting, and the PDF figures differed in their creation date only. Parts of the pipeline were repeated there with one worker process, one thread and another time zone, with identical tables. On the second machine, a second complete run gave the same 45 tables as the run before it, and 10 PNG figures with the same bytes.

Between the two machines, of the 45 tables:

- 15 have the same bytes;
- 17 are equal within the tolerance, the largest relative difference being 2e-11. They include the odds ratios and the interaction measures of the main models, the attributable deaths, the adjusted models and the models with all the lags;
- 13 differ beyond the tolerance, and only in the rows built on the ordinary kriging that this project computes: the rebuilt series `o3obs_ok` and `o3mda8_ok` (script 12) and the kriging predictions of the cross-validation (script 14). Every row built on the delivered series or on inverse distance weighting is within the tolerance.

Scripts 18 and 19, and the check of the percentiles in script 10, were added after these comparisons: their tables and figures are not among the 45 tables and the 10 figures counted here.

**Ordinary kriging is not reproducible to the last digit between machines.** The interpolation of the data author chooses the variogram model of each day automatically. On some days it chooses a Gaussian or a smooth Matérn model without nugget; the kriging system is then close to singular, and its solution changes with rounding in the last digit, of the data or of the arithmetic. The two machines do not round in the same way: their processors and their linear algebra libraries differ. Their daily station values are the same except for 69 of 82,994, which differ by at most 1e-13 ppb, and yet the kriged municipal values differ by more than 1e-6 ppb on 37 days of each series (of 4,384), by up to 0.95 ppb; on 72 of those 74 days the station values are identical. Of the 34,655 kriging predictions of the cross-validation, 307 differ by more than 1e-6 ppb, by up to 4.0 ppb. Downstream, the odds ratios of the sensitivity models that use those two series change by up to 0.004, their percentile cut-offs by up to 0.02 ppb, and the error of the cross-validation in its fifth digit (RMSE of the 8-hour maximum 7.8934 and 7.8931 ppb). The package version is not the cause: on the first machine, versions 2.1-1 and 2.1-6 of gstat gave identical values on the 95 days tested, while reading the station values back from their file, which keeps 15 significant digits, was enough to change the kriged values of those days by up to 0.9 ppb. Inverse distance weighting gives the same values on both machines, within 1e-12 ppb, on every day.

The main analysis uses the delivered series interpolated by inverse distance weighting, and none of its results is affected.

The pipeline has not been run on Windows.

## Related repositories

- Heatwave indicators from CR2MET: <https://github.com/ClimChange-NewbornHealth/HeatWave_PretermBirth_Chile>
- Interpolation of SINCA air pollution monitors: <https://github.com/ClimChange-NewbornHealth/pollution-interpolation-kriging-idw>

## Data and results of others kept in this repository

- `config/metropolitan_region.geojson`: outlines of the 52 municipalities of the Metropolitan Region, cut by `Code/06_region_polygons.R` from `data/mapa_comunas.rda` of the R package `chilemapas`, version 0.3.1 (M. Vargas; commit `3642507` of <https://github.com/pachadotdev/chilemapas>; [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0)). The package prepared them from data of the National Statistics Institute (INE) and the Undersecretariat of Regional Development (SUBDERE). What was changed: only the municipalities of the region were kept, with their codes, in WGS 84 coordinates written with five decimals. They are simplified outlines for reference, without geodetic precision and without legal validity, as the package states; the maps draw them and nothing is computed from them.
- `config/urban_sectors.geojson`: the urban sector of each of the 33 study municipalities, cut by `Code/09_urban_sectors.R` from the polygons above and from `ComunasGS.shp`, a file of the data analyst with the municipalities of Greater Santiago clipped by an urban limit. By its metadata that file was made in April 2020 from the División Político Administrativa of INE and SUBDERE; the metadata do not name the source of the urban limit, which is to be confirmed. They are outlines for reference: a map can be limited to them, and nothing is computed from them.
- `config/heatwave_thresholds_reference.csv`: the 90th, 95th and 99th percentiles of the daily maximum temperature of the 33 municipalities over 1980-2021, copied from `Output/Descriptives/Ref_tmin_tmax_com_1980_2021.xlsx` of `HeatWave_PretermBirth_Chile` (commit `09fb489`; MIT License, copyright 2024 José Daniel Conejeros). Script 10 uses them to check its calculation of the percentiles.
- `config/icd10_chapters.csv`: number, range of codes and English title of the 22 chapters of the International Statistical Classification of Diseases and Related Health Problems, 10th Revision, of the World Health Organization. Script 22 uses them to count the deaths by chapter and to check that each cause lies in the chapter its record names.

## Team

Principal investigator: Estela Blanco, Pontificia Universidad Católica de Chile.
Data analysis: Amaru Agüero Jiménez.

Funded by ANID FONDECYT 11240322.
