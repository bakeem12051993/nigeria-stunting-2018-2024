# =============================================================================
#  19_borno_lga_check.R: did the surveyed Borno clusters reach every LGA?
#
#  Background: in 2018, 11 of Borno's 27 LGAs were dropped for insecurity and
#  their clusters were replaced from the other 16 (FR359, Appendix A.3). The
#  2023-24 report mentions no LGAs left out, but six (Abadam, Chibok, Guzamala,
#  Magumeri, Marte, Mobbar) were reported to be outside the fieldwork.
#  This script counts the surveyed Borno clusters in each LGA, in both rounds,
#  from the DHS cluster coordinates and GADM 4.1 LGA boundaries.
#
#  How to read it:
#   - 2018 is the check on the method: the 11 LGAs dropped before sampling
#     should hold no clusters, apart from clusters displaced across a border.
#   - DHS displaces coordinates by up to 2 km (urban) and 5 km (rural; 1% of
#     rural clusters up to 10 km), so a cluster near an LGA border may be
#     counted on the wrong side. "Could be in the six" counts clusters whose
#     true location could lie inside the six LGAs given that displacement.
#   - Borno has about 38 clusters, so a sparsely settled LGA can hold none by
#     chance. Zero clusters in the six is consistent with their exclusion, not
#     proof of it; clusters clearly inside them would argue against it.
#
#  Needs: terra and foreign (install.packages(c("terra", "foreign"))) and, the
#  first time only, geodata and internet to download the LGA boundaries.
#  Reads:  the household recode (HR) and GPS (GE) files of each round
#  Writes: output/19_borno_lga_clusters.csv (clusters by LGA and round;
#          Table S11 of the manuscript)
#          output/19_borno_six_lga_summary.csv
# =============================================================================

source("00_settings.R"); source("00_functions.R")
for (p in c("terra", "foreign")) if (!requireNamespace(p, quietly = TRUE))
  skip_step(paste0("19: package ", p, " is not installed"))

rounds <- available_rounds()

# The six LGAs, as patterns on lower-case names with spaces and symbols removed
six_lga <- c(Abadam = "^abadam", Chibok = "^chibok", Guzamala = "^guzam",
             Magumeri = "^magumeri", Marte = "^marte", Mobbar = "^mob")


# ---- LGA boundaries (GADM 4.1, level 2), downloaded once --------------------------
bnd_dir  <- file.path(external_dir, "boundaries")
lga_file <- file.path(bnd_dir, "nga_lga_gadm41.gpkg")
if (!file.exists(lga_file)) {
  if (!requireNamespace("geodata", quietly = TRUE))
    skip_step("19: install the geodata package once (install.packages(\"geodata\")) to download LGA boundaries")
  dir.create(bnd_dir, showWarnings = FALSE, recursive = TRUE)
  g <- geodata::gadm(country = "NGA", level = 2, path = bnd_dir, version = "4.1")
  if (is.null(g)) skip_step("19: the GADM download failed; check the internet connection and rerun")
  terra::writeVector(g, lga_file, overwrite = TRUE)
}
lga <- terra::vect(lga_file)
lga <- lga[key_of(lga$NAME_1) == "borno", ]
if (nrow(lga) == 0) stop("No Borno LGAs in ", lga_file)
lga$lga  <- lga$NAME_2
lga$six  <- NA_character_
for (nm in names(six_lga)) {
  hit <- grepl(six_lga[[nm]], key_of(lga$lga))
  if (sum(hit) != 1) stop("CHECK the LGA name for ", nm, ": ", sum(hit), " matches. Borno LGAs in the file: ",
                          paste(sort(lga$lga), collapse = ", "))
  lga$six[hit] <- nm
}
six_area <- terra::aggregate(lga[!is.na(lga$six), ])
cat("\nBorno LGAs in the boundary file:", nrow(lga), "\n")


# ---- Surveyed Borno clusters, with coordinates ----------------------------------------
# The state comes from the household recode, not from the coordinates, so a
# cluster displaced across the state border still counts as Borno.
borno_clusters <- function(yr) {
  sv <- pr_state_var[[yr]]
  hr <- read_dhs(dhs_path(yr, "hr"), c("hv001", "hv025", sv))
  cl <- data.frame(v001  = getv(hr, "hv001"),
                   state = state_key(lab_of(hr, sv)),
                   urban = getv(hr, "hv025") == 1)
  cl <- cl[!duplicated(cl$v001) & cl$state %in% "borno", ]
  ge <- foreign::read.dbf(dhs_path(yr, "ge"), as.is = TRUE)
  gi <- match(cl$v001, ge$DHSCLUST)
  cl$lat <- ge$LATNUM[gi]; cl$lon <- ge$LONGNUM[gi]
  cl$has_gps <- !is.na(cl$lat) & !(cl$lat == 0 & cl$lon == 0)
  cl$round <- round_label[[yr]]
  cl
}
cl <- do.call(rbind, lapply(rounds, borno_clusters))
if (nrow(cl) == 0) stop("No Borno clusters found; CHECK pr_state_var in 00_settings.R")
g <- cl[cl$has_gps, ]
pts <- terra::vect(g, geom = c("lon", "lat"), crs = "EPSG:4326")
if (!terra::same.crs(pts, lga)) pts <- terra::project(pts, lga)

# LGA each displaced point falls in (NA: outside every Borno polygon)
ex <- terra::extract(lga[, "lga"], pts)
ex <- ex[!duplicated(ex$id.y), ]
g$lga <- ex$lga[match(seq_len(nrow(g)), ex$id.y)]
g$lga[is.na(g$lga)] <- "(outside the Borno boundary)"
g$in_six <- g$lga %in% lga$lga[!is.na(lga$six)]

# Distance to the six LGAs (0 inside) and whether the true location could be there
g$km_to_six    <- as.vector(terra::distance(pts, six_area)) / 1000
g$max_shift_km <- ifelse(g$urban, 2, 5)
g$could_be_six <- g$km_to_six <= g$max_shift_km
g$within_10km  <- g$km_to_six <= 10


# ---- Tables -------------------------------------------------------------------------------
rl <- unname(round_label[rounds])
all_lga <- c(sort(lga$lga), "(outside the Borno boundary)")
by_lga <- data.frame(lga = all_lga,
                     in_six = all_lga %in% lga$lga[!is.na(lga$six)])
for (r in rl) by_lga[[paste0("clusters_", r)]] <- as.vector(table(factor(g$lga[g$round == r], levels = all_lga)))
write.csv(by_lga, file.path(out_dir, "19_borno_lga_clusters.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(rl, function(r) {
  x <- g[g$round == r, ]
  data.frame(round = r,
             borno_clusters         = sum(cl$round == r),
             with_gps               = nrow(x),
             inside_six             = sum(x$in_six),
             could_be_in_six        = sum(x$could_be_six),
             within_10km_of_six     = sum(x$within_10km),
             lgas_with_no_clusters  = sum(by_lga[[paste0("clusters_", r)]][by_lga$lga != "(outside the Borno boundary)"] == 0))
}))
write.csv(summ, file.path(out_dir, "19_borno_six_lga_summary.csv"), row.names = FALSE)

cat("\nSurveyed Borno clusters by LGA (* = one of the six):\n")
print(data.frame(LGA = paste0(by_lga$lga, ifelse(by_lga$in_six, " *", "")), by_lga[, -(1:2)],
                 check.names = FALSE), row.names = FALSE)
cat("\nThe six LGAs (Abadam, Chibok, Guzamala, Magumeri, Marte, Mobbar):\n")
print(summ, row.names = FALSE)
for (r in rl) {
  z <- by_lga$lga[by_lga[[paste0("clusters_", r)]] == 0 & by_lga$lga != "(outside the Borno boundary)"]
  cat(sprintf("\n%s: LGAs with no cluster (%d): %s\n", r, length(z), paste(z, collapse = ", ")))
}
near <- g[g$could_be_six & !g$in_six, c("round", "v001", "urban", "lga", "km_to_six")]
if (nrow(near)) {
  cat("\nClusters outside the six whose true location could be inside them:\n")
  near$km_to_six <- round(near$km_to_six, 1)
  print(near, row.names = FALSE)
}
step_done("19 done: Borno clusters by LGA")
