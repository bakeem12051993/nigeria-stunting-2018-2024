# Child stunting in Nigeria, 2018 to 2023-24: R code

Analysis code for a study of the change in child stunting between the 2018 and
2023-24 Nigeria Demographic and Health Surveys (NDHS). It estimates how much of the
rise reflects where children live, how the surveys were designed, and conflict, food
inflation and climate shocks in early life.

The repository holds code only. The survey microdata cannot be redistributed;
`metadata.txt` explains how to obtain each dataset and lists the variables used. To
see the code run without the survey data, run `make_sample_data.R`, which builds a
small simulated dataset, and then steps 21 and 22 in the folder it creates.

## 1. Folder layout

Set your project folder in `00_settings.R`:

```
project_dir <- "path/to/project"
```

Put the scripts in that folder. You do not need to unzip or rename anything:

1. Create `data/downloads` in the project folder (or run `00_organize_files.R`
   once and it creates it for you).
2. Copy everything you downloaded into it, still zipped: the DHS zips for 2018
   and 2023-24 (and, for the comparisons over time, the 2013 NDHS and the 2021
   Malaria Indicator Survey, MIS), the UCDP zip, the World Bank food price CSV
   and the ERA5-Land files.
3. Run `00_organize_files.R`. It unzips everything (including zips inside zips)
   and files each dataset as below, then prints a checklist of what the
   analysis will find. Rerun it whenever you add downloads.

```
project folder/
  00_organize_files.R, 00_settings.R, 00_functions.R, 00_design_tables.R, 01_prepare_dhs.R to 22_state_growth.R, run_all.R
  data/
    downloads/       what you downloaded, untouched
    dhs/
      NGKR7BDT/  NGPR7BDT/  NGHR7BDT/  NGGE7AFL/     (2018)
      NGKR8BDT/  NGPR8BDT/  NGHR8BDT/  NGGE8AFL/     (2023-24)
      NGKR6ADT/  NGHR6ADT/                           (2013; steps 10, 21 and 22)
      NGPR81DT/  NGHR81DT/                           (2021 MIS; steps 09, 10 and 22)
    external/
      ucdp/      GEDEvent_v26_1.csv
      prices/    NGA_RTFP_mkt_*.csv
      era5/      the .nc files, under any names
      floods/    cluster_month_floods.csv            (optional)
      glofas/    the GloFAS .nc files, under any names (step 15)
      acled/     the ACLED CSV export                 (step 15)
      boundaries/  GADM 4.1 states and LGAs          (downloaded by steps 11 and 19)
      mics/      NigeriaMICS2021GeoCov.xlsx          (step 20)
  derived/   (created by the scripts)
  output/    (created by the scripts)
```

The external files are found by name pattern, so they keep the names they were
downloaded with. For ERA5-Land, the three variables can arrive in one file or
several; the code finds t2m, d2m and tp inside them.

Keep `data/dhs` out of any shared or synced location that people outside the
registered team can open: the DHS terms do not allow redistribution of the
microdata.

## 2. Packages

```r
install.packages(c("haven", "survey", "terra", "foreign"))
install.packages("SPEI")   # recommended: gives SPEI-3; without it the code uses an SPI-type index
install.packages("ncdf4")  # recommended: reads the dates stored in Climate Data Store NetCDF files
install.packages("geodata") # steps 11 and 19: downloads the GADM boundaries once
install.packages("readxl")  # step 20: reads the MICS geospatial covariates
install.packages("metafor") # step 22: random-effects model for differences between states
```

The fixed-effects models use a base-R estimator (in `00_functions.R`), so
`fixest` is not required. Its coefficients and cluster-robust (CR1) standard
errors were checked against `lm()` with dummy variables and match exactly. If
you prefer `fixest` for the final tables, model B is
`feols(haz ~ x | cl_key + round_zone_age + round_zone_bmoy, weights = ~wt, cluster = ~psu)`.

## 3. External data (all free)

| Domain | Source | What to download |
|---|---|---|
| Conflict | UCDP Georeferenced Event Dataset (GED) 26.1, ucdp.uu.se/downloads | Global CSV (ged261-csv.zip), covering 1989 to 2025. License CC BY 4.0. Set `ucdp_last_month` in `00_settings.R` to the last month it covers. |
| Food prices | World Bank Real Time Food Prices (RTFP), microdata.worldbank.org, catalog 4503 | Nigeria market-level CSV. Needs columns `mkt_name`, `lat`, `lon`, `DATES`, `c_food_price_index`. |
| Climate | ERA5-Land monthly averaged reanalysis, Copernicus Climate Data Store (free account) | Variables `2m_temperature`, `2m_dewpoint_temperature`, `total_precipitation`; years 1991 to 2025; all months; area North 14.5, West 2.5, South 4, East 15; NetCDF. One request for all three is fine (the Store may send a zip of two .nc files). |
| River floods (step 15) | GloFAS historical reanalysis, Copernicus Early Warning Data Store (ewds.climate.copernicus.eu, free account; accept the dataset licence), dataset `cems-glofas-historical` | System version 4.0, hydrological model LISFLOOD, product type consolidated, timespan time-mean, variable `average_river_discharge_in_the_last_24_hours` (named `river_discharge_in_the_last_24_hours` before July 2026); years 2011 to 2024 (2025 optional: the exposure windows end with the last interviews in 2024), all months and days; sub-region North 14.5, West 2.5, South 4, East 15; NetCDF. One request per year keeps each file small. |
| Conflict, second source (step 15) | ACLED, acleddata.com (free academic registration) | Data Export Tool: country Nigeria; 1 January 2011 to 31 December 2025; event types Battles, Violence against civilians, Explosions/Remote violence; CSV. |
| Boundaries (steps 11 and 19) | GADM version 4.1, gadm.org | Nothing to download by hand: the first run of step 11 (states) or 19 (LGAs) fetches them with the geodata package. |
| Population (step 20) | MICS GIS data repository, mics.unicef.org/mics-gis/mics-gis-results (free login) | Nigeria, MICS6 2021, Geospatial Covariates (NigeriaMICS2021GeoCov_0.zip); put the Excel file in `data/external/mics`. Its population counts are WorldPop estimates. |
| Floods (optional) | Copernicus Global Flood Monitoring (GFM) | A CSV with columns `round` ("2018" or "2023-24"), `v001` (cluster number), `month` ("YYYY-MM") and `flooded` (1 if the cluster was flooded that month). Skip if not built; the code runs without it. |

## 4. Run order

Open `run_all.R` and source it, or run the scripts one at a time:

| Script | What it does | Main outputs |
|---|---|---|
| `01_prepare_dhs.R` | Replicates the official stunting figures and re-estimates them with corrected weights, harmonizes the two rounds, adds GPS and household buffers, sets the analysis weights | `01_official_replication.csv`, `01b_zone_mix_all_vs_measured.csv`, `02_data_quality.csv` |
| `02_decomposition.R` | Pooled asset index, descriptive change, Kitagawa decomposition, sampling-frame check, checks on clusters not surveyed and Oaxaca-Blinder; key results again with the published weights | `03a` to `07b` tables, including `04b_frame_constant.csv`, `04c_clusters_not_surveyed.csv` and `04d_coverage_sensitivity.csv` |
| `03_exposure_conflict.R` | Conflict deaths within 10, 25 and 50 km of each cluster, by month | `derived/conflict_panels.rds` |
| `04_exposure_prices.R` | Year-on-year food inflation at the nearest market | `derived/price_panels.rds` |
| `05_exposure_climate.R` | Humid heat (wet-bulb), SPEI-3 drought, very wet months, hot-dry months | `derived/climate_panels.rds` |
| `06_child_exposures.R` | Each child's exposure in pregnancy, year 1, year 2, and the placebo windows | `derived/children_exposures.rds` |
| `07_models.R` | Models A to H (fixed effects: cluster, round by zone by age, round by zone by birth month) | `08_models.csv`, `fig_window_effects.png` |
| `08_attribution.R` | How much of the 2018 to 2023-24 change each shock domain explains | `09_attribution.csv`, `fig_attribution.png` |
| `09_survey_checks.R` | Where children under 5 live and anemia in 2018, 2021 (MIS, if present) and 2023-24; households picked for measuring versus the rest | `10` to `12` tables |
| `10_figures.R` | The six manuscript figures (shock timeline, zones, age, survey design, Oaxaca-Blinder, shocks by window), 600 dpi and 174 mm wide | `output/figures/fig1_timeline.png` to `fig6_shocks.png` |
| `11_map.R` | Map of stunting by state in 2018 and 2023-24 and the change, with zone boundaries. Downloads GADM 4.1 state boundaries once into `data/external/boundaries` (needs `install.packages("geodata")` and internet the first time) | `output/figures/fig_map_stunting.png`, `11_state_stunting.csv` |
| `12_submission_figures.R` | Copies the figures to their manuscript numbers (Figure1.png to Figure5.png and FigureA-1.png, FigureA-2.png and FigureB-1.png; Figure3.png once step 17 has run), checks they are 600 dpi at 174 mm wide, zips them, and saves R and package versions. Uses the zip package if installed | `output/submission_figures/`, `submission_figures.zip`, `session_info.txt` |
| `13_food_markets_bounds.R` | Two added analyses, specified before running: (A) the main model refit on clusters within 25, 50 and 100 km of a monitored market, with the placebo before conception, and an interaction with being within 50 km, to test whether distance to markets weakens the food inflation estimates; (B) minimum detectable effects (80% power) and the most harmful effects and contributions inside the 95% CIs | `13a_food_near_markets.csv`, `13b_detectable_effects.csv`, `13c_contribution_bounds.csv` |
| `14_multiple_testing.R` | Benjamini-Hochberg false discovery rates for the 15 main-model coefficients, for every shock coefficient estimated in steps 07, 13, 15 and 16, and for the step 15 and step 16 analyses as their own families (specified before running) | `14_fdr.csv` |
| `15_floods_acled_severe.R` | Three added analyses, specified before any data were downloaded: river floods from GloFAS (flood months in each window), conflict measured with ACLED (fatalities and events within 25 km, in place of UCDP), and severe stunting (HAZ below -3); each with its placebo where it applies. Skips any part whose data are missing, then reruns step 14 | `15_added_models.csv`, `15_flood_contribution.csv`, `15_severe_prevalence.csv`, `15_exposure_summary.csv`; saves the flood panel for step 16 |
| `16_diet_acute.R` | Child diet and acute outcomes, specified before running: minimum dietary diversity (youngest child 6-23 months, DHS standard food groups for each round), weight-for-height and wasting, hemoglobin and anemia (6-59 months), and diarrhea in the last 2 weeks, against each shock in the 3 months before the interview, with the 24 months before that as a control and the 3 months after the interview as a placebo; state-by-round, zone-by-interview-month and zone-by-age fixed effects. Runs step 15 first if the GloFAS flood panel is not saved yet, then reruns step 14 | `16_diet_acute_models.csv`, `16_reading.csv`, `16_prevalence.csv`, `16_food_groups.csv`, `16_exposure_summary.csv` |
| `17_summary_figure.R` | Figure 3: where the rise came from, in percentage points with 95% confidence intervals (the change, the Kitagawa split by zone, the rise on the 2018 household distribution, and each shock's contribution from steps 13 and 15); then reruns step 12 so that Figure3.png joins the submission figures | `figures/fig8_summary.png`, `submission_figures/Figure3.png` |
| `18_spatial_se.R` | Standard errors that allow for neighboring clusters, specified before running: for the main model, the placebo before conception and the flood model, and for each shock's contribution to the change, recomputes the variance clustered by DHS cluster (as reported), with Conley spatial standard errors (Bartlett kernel, 50 and 100 km) and clustered by state | `18_spatial_se.csv`, `18_contribution_bounds.csv` |
| `19_borno_lga_check.R` | Places each surveyed Borno cluster in a local government area (LGA) by its displaced coordinates on GADM 4.1 LGA boundaries, in both rounds, and counts the LGAs with no surveyed cluster (Appendix A). Downloads the LGA boundaries once (needs geodata) | `19_borno_lga_clusters.csv`, `19_borno_six_lga_summary.csv` |
| `20_worldpop_share.R` | Unplanned descriptive check (Discussion): the North's share of all people and of children under 5 in 2021 in the WorldPop estimates summed by zone in the MICS 2021 geospatial covariates | `20_worldpop_north_share.csv` |
| `21_frame_tests.R` | The rise with households held fixed, with an interval for the difference; the change split among households, children per household and the level within states; the same split for 2013 to 2018 (needs the 2013 NDHS files KR and HR in `data/dhs`), with the quality of the 2013 height data, and for other indicators; selected against other households within clusters | `21a` to `21i` tables |
| `22_state_growth.R` | Cochran's Q, between-state standard deviation and q-values for the 37 state changes; the North's share of households in each survey (with the 2013 NDHS and the 2021 MIS, if present) and the growth gap it implies, against the 1991 and 2006 censuses. Needs step 11 and `install.packages("metafor")` | `22a` to `22d` tables |
| `make_sample_data.R` | Not part of the analysis. Builds simulated survey files in the folder `sample_project`, so that steps 21 and 22 can be run without the restricted data | `sample_project/` |

Step 01 starts by printing which DHS files it found and runs on every round that
is complete. Any step that cannot run yet is marked "Skipped" with the reason,
and the run carries on:

- With 2023-24 only: 01 runs in full, 02 saves the one-round descriptive tables,
  and the decomposition (02) and attribution (08) wait for the 2018 files.
- Without the conflict, food price and climate files: 03 to 05 note what is
  missing, and 06 to 08 wait for at least one of them.

## 5. Checks before the first full run

1. **DHS files found**: step 01 (and `00_organize_files.R`) lists the file it
   found for each recode and round. The files are located by type and phase,
   so the 2018 version letters do not need to be typed.
2. **2018 zone and state variables**: `zone_var` uses `v024` for 2018 and
   `szone` for 2023-24; `state_var` uses `sstate` and `sstate1`. After step 01,
   the zone table must show the same six zone names in both rounds, and the
   "state names present in only one round" message should list none (or only
   spelling differences to fix, such as "fct-abuja").
3. **2018 response codes** (`codes` in `00_settings.R`): confirm clean cooking
   fuels (v161) for DHS-7, plus the water, toilet and facility-birth codes.
   Set `show_code_labels <- TRUE` (the default) to print the labels.
4. **Official replication**: `01_official_replication.csv` should give about
   37% stunting for 2018 and 39.5% for 2023-24 (2023-24 already replicates).
5. **Exposure coverage**: step 06 prints the share of children with a value for
   each exposure. A domain enters the models only if at least 80% of children in
   each round have it.

## 6. Weighting

Children were measured only in the one-in-three households picked for the men's
interview. In both rounds, the picked households list more young children than the
others in the three southern zones and, by smaller margins, in the North Central
zone; the two look alike in the Northwest, and in the Northeast in 2018 (see
`12_measured_households_check.csv` and `21e_selection_test.csv`; mothers' birth
histories, collected in every household, show the same pattern). With the published
weights the measured children therefore over-represent the South, where stunting is
lower.

`weighting` in `00_settings.R` sets the analysis weights:

- `"state_residence"` (default, main analysis): measured children are
  post-stratified to the state and urban/rural mix of all children under 5 in
  the same survey.
- `"zone"`: the same, by zone only.
- `"published"`: DHS weights unchanged.

`01_official_replication.csv` reports national stunting under all three, and
`07b_published_weights.csv` repeats the key decomposition results with the
published weights. Post-stratification treats the all-children totals as known,
so intervals for composition terms are somewhat narrow.

**Sampling frames.** The 2018 survey sampled from the 2006 census enumeration
areas; the 2023-24 survey (like the 2021 MIS) used the new frame prepared for the
planned census, and the North's share of households is higher under it.
`04b_frame_constant.csv` repeats the change in stunting and HAZ with both rounds
put on one round's household distribution across states (each state's child
weights times the ratio of the two rounds' household shares), so that only
children per household and stunting within states change.

**Clusters not surveyed.** Insecurity kept survey teams out of some selected
clusters (in the data, 10 in 2018 and 20 in 2023-24, 10 of them in
Zamfara), and in 2018 out of 11 Borno LGAs whose clusters were replaced from the
rest of the state. `00_design_tables.R` holds each report's cluster allocation by
state and residence (Appendix A, Table A.3) and the 2023 frame households (FR395,
Table A.1). Step 02 then (a) checks, for 2023-24, whether the DHS weights carry
the share of the missing clusters, by comparing each stratum's weighted share of
households with its frame share (`04c_clusters_not_surveyed.csv`); (b) recomputes
the change with children in the missing clusters made worse than the rest of
their stratum, in one or both rounds (a tipping-point analysis); and (c) drops the
states that lost clusters (`04d_coverage_sensitivity.csv`).

## 7. Where each table and figure comes from

Numbers refer to the article and its appendix. `12_submission_figures.R` writes the
figure files to `output/submission_figures`.

| Table or figure | Script |
|---|---|
| Table 1 | `01_prepare_dhs.R`, `02_decomposition.R` |
| Table 2 | `21_frame_tests.R` |
| Figure 1 | `10_figures.R` (`Figure1.png`) |
| Figure 2 | `10_figures.R` (`Figure2.png`) |
| Figure 3 | `17_summary_figure.R` (`Figure3.png`) |
| Figure 4 | `10_figures.R` (`Figure4.png`) |
| Figure 5 | `10_figures.R` (`Figure5.png`) |
| Table A-1 | `00_design_tables.R`, `02_decomposition.R` |
| Table A-2 | `02_decomposition.R` |
| Table A-3 | `11_map.R`; tests of differences between states in `22_state_growth.R` |
| Tables A-4, A-5 | `21_frame_tests.R` |
| Growth calculations in Appendix A | `22_state_growth.R` |
| Figure A-1 | `11_map.R` (`FigureA-1.png`) |
| Figure A-2 | `10_figures.R` (`FigureA-2.png`) |
| Figure B-1 | `10_figures.R` (`FigureB-1.png`) |
| Table C-1 | `07_models.R` |
| Table C-2 | `13_food_markets_bounds.R` |
| Table C-3 | `08_attribution.R`, `13_food_markets_bounds.R` |
| Table C-4 | `13_food_markets_bounds.R` |
| Table C-5 | `15_floods_acled_severe.R` |
| Table C-6 | `15_floods_acled_severe.R`, `14_multiple_testing.R` |
| Table C-7 | `15_floods_acled_severe.R` |
| Tables C-8, C-9 | `18_spatial_se.R` |
| Table D-1 | `16_diet_acute.R`, `14_multiple_testing.R` |

## 8. Notes

- The placebo after the interview (model D) needs exposure data that reach 12
  months past the last 2023-24 interview. It is skipped automatically until the
  conflict and price files cover 2025.
- Rural residence is constant within a cluster, so in model F only its
  interactions with the shocks are estimated.
- Send a PDF of any resulting publication to references@dhsprogram.com, as the
  DHS terms require.

## 9. Changes

**December 2026, version 2.1**

- New: `21_frame_tests.R` (interval for the effect of the household distribution,
  three-part split of the change, falsification test on 2013 to 2018, and a
  randomization test of the households selected for measurement),
  `22_state_growth.R` (differences between states, and the growth needed to move the
  North's share of households), `make_sample_data.R` and `metadata.txt`.
- Corrected: `09_survey_checks.R` now counts children listed at ages 0 to 4. It
  used the recode's own count (`hv014`), which also includes children aged 5, so the
  averages plotted in Figure 2A were too high. No other estimate used that count.
- Figures: `10_figures.R` draws Figure 2A with marks that stay visible where they
  overlap and moves the Figure 4 legend off an interval. `12_submission_figures.R`
  uses the current figure numbers.
