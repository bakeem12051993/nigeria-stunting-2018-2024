# =============================================================================
#  22_state_growth.R: do states differ, and could real growth explain the shift?
#  Specified before running (written analysis plan, Part 8, 24 December 2026).
#
#  G. State changes in stunting: Cochran's Q, the between-state standard deviation
#     (random-effects model, restricted maximum likelihood) and Benjamini-Hochberg
#     q-values across the 37 states. The paper names a state only if q < 0.05.
#  F. How much faster northern than southern households would have to grow, in
#     percentage points a year, to move the North's share of households from one
#     survey to the next, set against the censuses of 1991 and 2006.
#
#  Needs: step 11 (output/11_state_stunting.csv), the DHS member recodes, the
#  2021 MIS member recode and the 2013 NDHS household recode if present, and the
#  metafor package.
#  Writes output/22a_state_changes_fdr.csv, 22b_state_heterogeneity.csv,
#  22c_growth_gap.csv and 22d_growth_gap_difference.csv
# =============================================================================

source("00_settings.R"); source("00_functions.R")


# ---- G. State changes ---------------------------------------------------------------
f_state <- file.path(out_dir, "11_state_stunting.csv")
if (!requireNamespace("metafor", quietly = TRUE)) {
  message("22: part G skipped; install the metafor package (install.packages(\"metafor\")) and rerun")
} else if (!file.exists(f_state)) {
  message("22: part G skipped; run 11_map.R first")
} else {
  s <- read.csv(f_state)
  s$se <- 100 * sqrt(s$se_2018^2 + s$se_2024^2)
  s$p  <- 2 * pnorm(-abs(s$change_pp / s$se)); s$q <- p.adjust(s$p, "BH")
  m  <- metafor::rma(yi = s$change_pp, sei = s$se, method = "REML")
  ci <- confint(m)$random
  het <- data.frame(states = nrow(s), Q = m$QE, df = m$k - 1, p = m$QEp, sd_between = sqrt(m$tau2),
                    sd_lower = ci["tau", "ci.lb"], sd_upper = ci["tau", "ci.ub"], I2 = m$I2,
                    intervals_excluding_zero = sum(s$p < 0.05), q_below_0.05 = sum(s$q < 0.05))
  s <- s[order(s$p), c("zone", "state", "change_pp", "change_lower", "change_upper", "p", "q")]
  cat("\nG. Do changes differ between states? (points)\n"); print(het, digits = 3, row.names = FALSE)
  cat("\n   The ten states with the smallest p-values:\n"); print(head(s, 10), digits = 3, row.names = FALSE)
  write.csv(s, file.path(out_dir, "22a_state_changes_fdr.csv"), row.names = FALSE)
  write.csv(het, file.path(out_dir, "22b_state_heterogeneity.csv"), row.names = FALSE)
}


# ---- F. The North's share of households, and the growth gap it implies -----------------
rounds <- available_rounds()
srv <- lapply(rounds, function(yr) list(label = paste(round_label[[yr]], "NDHS"),
                                        pr = dhs_path(yr, "pr"), zone = pr_zone_var[[yr]]))
for (f in list.files(dhs_dir, pattern = "^NGPR[0-9][0-9]FL\\.dta$", recursive = TRUE, ignore.case = TRUE)) {
  yr <- getv(read_dhs(file.path(dhs_dir, f), "hv007")[1, ], "hv007")
  if (yr == 2021) srv[[length(srv) + 1]] <- list(label = "2021 MIS", pr = file.path(dhs_dir, f), zone = "hv024")
}
# 2013 NDHS, if present (household recode), on the same 2006 census frame as 2018. Added after the
# results for the other surveys were known, so it is descriptive.
hr13 <- file.path(dhs_dir, dhs_find("HR", "6"))
if (file.exists(hr13)) srv[[length(srv) + 1]] <- list(label = "2013 NDHS", pr = hr13, zone = "hv024")
old_opt <- options(survey.lonely.psu = "adjust")                      # one 2013 stratum has a single cluster
share <- do.call(rbind, lapply(srv, function(x) {
  p <- read_dhs(x$pr, c("hv001", "hv002", "hv005", "hv008", "hv021", "hv022", x$zone))
  d <- data.frame(cl = getv(p, "hv001"), hh = getv(p, "hv002"), wt = getv(p, "hv005") / 1e6, cmc = getv(p, "hv008"),
                  psu = getv(p, "hv021"), strata = getv(p, "hv022"),
                  north = as.numeric(grepl("^North", zone_from(lab_of(p, x$zone)))))
  d <- d[!duplicated(d[, c("cl", "hh")]), ]                          # one row per household
  des <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt, data = d, nest = TRUE)
  m <- svymean(~north, des)
  data.frame(survey = x$label, households = nrow(d), date = 1900 + (wmean(d$cmc, d$wt) - 0.5) / 12,
             north_share = as.numeric(coef(m)), se = as.numeric(SE(m)))
}))
share <- share[order(share$date), ]; options(old_opt)
gap_between <- function(a, b, from, to) {                             # a, b: rows with share, se and date
  yrs <- b$date - a$date
  g  <- 100 * (qlogis(b$north_share) - qlogis(a$north_share)) / yrs
  sg <- 100 * sqrt((a$se / (a$north_share * (1 - a$north_share)))^2 +
                   (b$se / (b$north_share * (1 - b$north_share)))^2) / yrs
  data.frame(from = from, to = to, share_from = 100 * a$north_share, share_to = 100 * b$north_share,
             years = yrs, gap = g, lower = g - 1.96 * sg, upper = g + 1.96 * sg)
}
pairs <- utils::combn(nrow(share), 2)
gaps <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(j) { a <- share[pairs[1, j], ]; b <- share[pairs[2, j], ]
  gap_between(a, b, a$survey, b$survey) }))
# Population of the 19 northern states and Abuja, and of the 17 southern states.
# 1991: provisional state figures (statoids.com/ung.html). 2006: National Bureau of
# Statistics (nigerianstat.gov.ng/download/474). Census dates: November 1991, March 2006.
census <- data.frame(year = c(1991, 2006), date = c(1991.90, 2006.22), north = c(47261959, 75269722), south = c(41252542, 65162068))
census$north_share <- census$north / (census$north + census$south); census$se <- 0
gaps <- rbind(gaps, gap_between(census[1, ], census[2, ], "1991 census", "2006 census"))
gaps$lower[nrow(gaps)] <- gaps$upper[nrow(gaps)] <- NA                # a count, not a sample
# Do consecutive gaps differ? The surveys are independent, but the middle one enters both gaps.
gap_diff <- NULL
if (nrow(share) >= 3) gap_diff <- do.call(rbind, lapply(seq_len(nrow(share) - 2), function(r) {
  x <- share[r:(r + 2), ]; y <- diff(x$date)
  v <- (100 * x$se / (x$north_share * (1 - x$north_share)))^2
  k <- c(1 / y[1], -1 / y[1] - 1 / y[2], 1 / y[2])                    # later gap minus earlier gap
  d <- sum(k * 100 * qlogis(x$north_share)); sd_d <- sqrt(sum(k^2 * v))
  data.frame(earlier = paste(x$survey[1], "to", x$survey[2]), later = paste(x$survey[2], "to", x$survey[3]),
             difference = d, lower = d - 1.96 * sd_d, upper = d + 1.96 * sd_d, p = 2 * pnorm(-abs(d / sd_d)))
}))
cat("\nF. The North's share of households:\n"); print(transform(share, date = sprintf("%.2f", date)), digits = 4, row.names = FALSE)
cat("\n   Growth gap (points a year by which the North would have to grow faster):\n")
print(gaps, digits = 3, row.names = FALSE)
if (!is.null(gap_diff)) {
  cat("\n   Later gap minus earlier gap (points a year):\n"); print(gap_diff, digits = 3, row.names = FALSE)
  write.csv(gap_diff, file.path(out_dir, "22d_growth_gap_difference.csv"), row.names = FALSE)
}
if (!any(share$survey == "2021 MIS")) message("22: the 2021 MIS member recode was not found, so its rows are missing")
write.csv(gaps, file.path(out_dir, "22c_growth_gap.csv"), row.names = FALSE)
step_done("22 done: state heterogeneity and growth gaps saved")
