# =============================================================================
#  run_all.R: runs the whole analysis in order.
#  First time: copy your downloads into data/downloads and run
#  00_organize_files.R, which files them where these scripts look.
#  Then open this project folder in RStudio (or setwd() to it) and run this file.
#  Each step can also be run on its own once the steps before it have run.
#  Steps that cannot run yet (missing 2018 files or exposure data) are skipped
#  with a message, and the run carries on.
# =============================================================================

steps <- c("01_prepare_dhs.R",        # DHS files, official replication, quality, GPS
           "02_decomposition.R",      # descriptive change, Kitagawa and Oaxaca-Blinder decompositions
           "03_exposure_conflict.R",  # UCDP conflict around each cluster
           "04_exposure_prices.R",    # food inflation at the nearest market
           "05_exposure_climate.R",   # ERA5-Land climate anomalies, drought, floods
           "06_child_exposures.R",    # each child's exposure in each window
           "07_models.R",             # fixed-effects models
           "08_attribution.R",        # share of the change each shock explains
           "09_survey_checks.R",      # zone shares, anemia, measured households
           "10_figures.R",            # manuscript figures (output/figures)
           "11_map.R",                # state map (downloads boundaries once; needs geodata)
           "12_submission_figures.R", # figures at 600 dpi, zipped; R and package versions
           "13_food_markets_bounds.R", # food inflation near markets; detectable effects and bounds
           "14_multiple_testing.R",   # false discovery rate across the shock estimates
           "15_floods_acled_severe.R", # floods (GloFAS), ACLED conflict, severe stunting; reruns 14
           "16_diet_acute.R",         # child diet and acute outcomes (interview windows); reruns 14
           "17_summary_figure.R",     # summary figure: where the rise came from; reruns 12
           "18_spatial_se.R",         # standard errors allowing for neighboring clusters (Conley; state)
           "19_borno_lga_check.R",    # surveyed Borno clusters by LGA (Appendix A; needs geodata)
           "20_worldpop_share.R",     # WorldPop share of children under 5 in the North, 2021 (needs readxl)
           "21_frame_tests.R",        # frame effect, three-part decomposition, falsification and selection tests
           "22_state_growth.R")       # differences between states; growth needed to shift households (needs metafor)

for (s in steps) {
  cat("\n==============================", s, "==============================\n")
  tryCatch(source(s, echo = FALSE),
           skip_step = function(e) message("Skipped: ", conditionMessage(e)))
}
cat("\nFinished. Results are in the output folder; any step marked Skipped is waiting for data.\n")
