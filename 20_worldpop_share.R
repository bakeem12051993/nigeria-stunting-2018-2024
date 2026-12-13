# =============================================================================
#  20_worldpop_share.R: the North's share of children under 5 in WorldPop, 2021
#  An unplanned descriptive check (Discussion, Section 4.1): the MICS 2021
#  geospatial covariates sum WorldPop population estimates over each of the six
#  zones, which gives the North's share of children under 5 in 2021 to set
#  against the survey shares (67.0% in the 2018 NDHS, 63.5% in the 2021 MICS,
#  71.4% in the 2021 MIS and 75.0% in the 2023-24 NDHS). The file covers only
#  the parts of Borno that MICS surveyed.
#  Needs: readxl (install.packages("readxl")) and the covariates Excel file from
#  the MICS GIS data repository (mics.unicef.org/mics-gis/mics-gis-results,
#  Nigeria, MICS6 2021, Geospatial Covariates; free login), saved in
#  data/external/mics.
#  Writes: output/20_worldpop_north_share.csv
# =============================================================================

source("00_settings.R"); source("00_functions.R")
if (!requireNamespace("readxl", quietly = TRUE)) skip_step("20: package readxl is not installed")
if (!file.exists(mics_geocov_file))
  skip_step(paste0("20: MICS 2021 geospatial covariates not found (", mics_geocov_file, ")"))

zones <- as.data.frame(readxl::read_excel(mics_geocov_file, sheet = "Data - mics2"))
if (!"MICSGEO" %in% names(zones)) stop("CHECK: no MICSGEO column in the 'Data - mics2' sheet")
cols <- c(all_people = "All_Population_Count_2021", children_under_5 = "U5_Population_2021")
miss <- setdiff(cols, names(zones))
if (length(miss)) stop("CHECK: columns not found in the covariates file: ", paste(miss, collapse = ", "))
north <- grepl("^North", zones$MICSGEO)
if (sum(north) != 3 || nrow(zones) != 6)
  stop("CHECK: expected the six zones with three northern ones; found ", paste(zones$MICSGEO, collapse = ", "))

out <- data.frame(population = names(cols),
                  north    = sapply(cols, function(v) sum(as.numeric(zones[[v]][north]))),
                  nigeria  = sapply(cols, function(v) sum(as.numeric(zones[[v]]))), row.names = NULL)
out$north_share_pct <- round(100 * out$north / out$nigeria, 1)
write.csv(out, file.path(out_dir, "20_worldpop_north_share.csv"), row.names = FALSE)
cat("\nWorldPop 2021 (MICS 2021 geospatial covariates), North = North Central, Northeast and Northwest:\n")
print(out, row.names = FALSE)
step_done("20 done: WorldPop share of the North")
