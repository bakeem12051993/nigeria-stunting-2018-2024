# =============================================================================
#  16_diet_acute.R: child diet and acute outcomes, specified before any run
#  (written analysis plan, 23 November 2026). Reported whatever they show.
#
#  Linear growth responds to shocks slowly; diet and acute outcomes respond
#  within weeks. These models test whether the shock measures reach households.
#
#  Windows are anchored to the interview month (settings: acute_windows):
#    r3    the 3 months before the interview month        (tested)
#    bg    months 4 to 27 before the interview month      (control, not tested)
#    lead  the 3 months after the interview month         (placebo)
#  Domains, all together: conflict (log(1 + UCDP deaths) within 25 km), food
#  inflation (per 10 points), humid heat (SD), drought (SD, positive = drier),
#  very wet months (count), GloFAS flood months (count).
#  Fixed effects: state x round; round x zone x calendar month of interview;
#  round x zone x age in months. No cluster fixed effects: children in a cluster
#  were interviewed within days, so these windows barely differ within it.
#  Standard errors clustered by DHS cluster; linear probability for 0/1 outcomes.
#
#  I. Diet: minimum dietary diversity (5 of 8 food groups), youngest child aged
#     6-23 months living with the mother, all interviewed women, published
#     weights. Food groups follow the DHS Program's standard indicator code for
#     each round (DHS-7 and DHS-8 questionnaires differ slightly).
#  J. Acute outcomes:
#     weight-for-height z-score and wasting (below -2), measured children 0-59 months;
#     hemoglobin (altitude-adjusted, g/dL) and anemia (below 11.0), tested children
#       6-59 months; both with weights matched to all children by state and residence;
#     diarrhea in the last 2 weeks, all living children under 5 with their mother,
#       published weights.
#  Each outcome: main model (r3 + bg) and placebo model (r3 + bg + lead).
#
#  Reads the DHS children's recodes and derived/clusters.rds, conflict_panels.rds,
#  price_panels.rds, climate_panels.rds, glofas_floods.rds (made by step 15; if
#  missing, step 15 is run first).
#  Writes output/16_diet_acute_models.csv, 16_prevalence.csv, 16_food_groups.csv,
#  16_exposure_summary.csv, 16_reading.csv; then reruns step 14.
# =============================================================================

source("00_settings.R"); source("00_functions.R")
need <- file.path(derived_dir, c("clusters.rds", "conflict_panels.rds", "price_panels.rds", "climate_panels.rds"))
for (f in need) if (!file.exists(f)) skip_step(paste0("16: ", basename(f), " not found; run steps 01 to 05 first"))
flood_rds <- file.path(derived_dir, "glofas_floods.rds")
if (!file.exists(flood_rds) && file.exists("15_floods_acled_severe.R")) {
  message("16: the GloFAS flood panel is not saved yet; running step 15 first")
  source("15_floods_acled_severe.R")
}
source("00_settings.R"); source("00_functions.R")     # step 15 may have changed the workspace
rounds <- available_rounds()

if (!exists("acute_windows")) acute_windows <- list(r3 = c(-3, -1), bg = c(-27, -4), lead = c(1, 3))


# ---- 1. Children from the children's recode --------------------------------------
food_vars <- c("v411", "v411a", "v412a", "v413a", "v414a", "v414b", "v414c", "v414e", "v414f",
               "v414g", "v414h", "v414i", "v414j", "v414k", "v414l", "v414m", "v414n", "v414o",
               "v414p", "v414v")
kr16_vars <- c("caseid", "bidx", "v001", "v002", "v005", "v008", "v021", "v022", "v025",
               "b3", "b5", "b9", "b19", "m4", "hw70", "hw72", "hw53", "hw56", "h11",
               food_vars, "v024", "szone", "sstate", "sstate1")

read_round <- function(yr) {
  kr <- read_dhs(dhs_path(yr, "kr"), kr16_vars)
  g <- function(v) getv(kr, v)
  d <- data.frame(round = round_label[[yr]], year = yr,
                  caseid = as.character(kr$caseid), bidx = g("bidx"),
                  v001 = g("v001"), cl_key = paste(yr, g("v001"), sep = "_"),
                  psu = paste(yr, g("v021")), wt_dhs = g("v005") / 1e6,
                  alive = g("b5"), with_mother = g("b9"),
                  interview_cmc = g("v008"), birth_cmc = g("b3"))
  b19 <- g("b19")
  d$age_m <- ifelse(!is.na(b19), b19, d$interview_cmc - d$birth_cmc)
  d$residence <- factor(g("v025"), levels = 1:2, labels = c("urban", "rural"))
  zkey <- key_of(lab_of(kr, zone_var[[yr]]))
  d$zone  <- ifelse(zkey %in% names(zone_display), zone_display[zkey], zkey)
  d$state <- state_key(lab_of(kr, state_var[[yr]]))

  # Outcomes (DHS codes: z-scores x100 with 9996+ flagged or missing; hemoglobin x10)
  hw72 <- g("hw72"); d$whz <- ifelse(!is.na(hw72) & hw72 < 9996, hw72 / 100, NA)
  d$wasted <- as.numeric(d$whz < -2)
  hb <- g("hw56"); if (all(is.na(hb))) hb <- g("hw53")
  d$hb <- ifelse(!is.na(hb) & hb >= 30 & hb <= 250, hb / 10, NA)
  d$anemic <- as.numeric(d$hb < 11)
  h11 <- g("h11"); d$diarrhea <- ifelse(h11 %in% 1:2, 1, ifelse(h11 %in% 0, 0, NA))

  # Minimum dietary diversity, as in the DHS Program's standard code for each phase
  y <- function(...) Reduce(`|`, lapply(c(...), function(v) g(v) %in% 1))
  phase <- dhs_phase[[yr]]
  grp <- if (phase == "8") cbind(
    breastmilk = g("m4") %in% 95,
    dairy      = y("v411a", "v411", "v413a", "v414v", "v414p"),
    grains     = y("v414e", "v414f"),
    vita       = y("v414i", "v414j", "v414k"),
    fruitveg   = y("v414a", "v414l"),
    eggs       = y("v414g"),
    flesh      = y("v414b", "v414h", "v414m", "v414n"),
    legumes    = y("v414o", "v414c")) else cbind(
    breastmilk = g("m4") %in% 95,
    dairy      = y("v411a", "v411", "v414p", "v414v"),
    grains     = y("v412a", "v414e", "v414f"),
    vita       = y("v414i", "v414j", "v414k"),
    fruitveg   = y("v414l"),
    eggs       = y("v414g"),
    flesh      = y("v414h", "v414m", "v414n"),
    legumes    = y("v414o"))
  grp <- 1 * grp
  colnames(grp) <- paste0("fg_", colnames(grp))
  d <- cbind(d, grp)
  d$food_groups <- rowSums(grp)
  d$mdd <- as.numeric(d$food_groups >= 5)
  d
}
kr <- do.call(rbind, lapply(rounds, read_round))

# Youngest child under 2 living with the mother (DHS selection for feeding indicators)
iy <- kr[kr$age_m < 24 & kr$with_mother %in% 0 & !is.na(kr$age_m), ]
iy <- iy[order(iy$caseid, iy$round, iy$bidx), ]
iy <- iy[!duplicated(paste(iy$round, iy$caseid)), ]
iy <- iy[iy$age_m >= 6, ]
iy$wt <- iy$wt_dhs

# Living children under 5 with the mother
u5 <- kr[kr$alive %in% 1 & kr$with_mother %in% 0 & kr$age_m >= 0 & kr$age_m < 60, ]

# Measured or tested children, weighted to all children by state and residence (as in 01)
cell <- switch(weighting, published = rep("all", nrow(u5)),
               zone = paste(u5$round, u5$zone),
               state_residence = paste(u5$round, u5$state, u5$residence))
matched <- function(measured, eligible) u5$wt_dhs * match_factor(u5$wt_dhs, measured, eligible, cell)
anth <- u5; anth$wt <- matched(!is.na(u5$whz), rep(TRUE, nrow(u5)))
anth <- anth[!is.na(anth$whz), ]
hbd  <- u5; hbd$wt <- matched(!is.na(u5$hb) & u5$age_m >= 6, u5$age_m >= 6)
hbd  <- hbd[!is.na(hbd$hb) & hbd$age_m >= 6, ]
dia  <- u5[!is.na(u5$diarrhea), ]; dia$wt <- dia$wt_dhs


# ---- 2. Exposures in windows anchored to the interview -----------------------------
conflict <- readRDS(file.path(derived_dir, "conflict_panels.rds"))
prices   <- readRDS(file.path(derived_dir, "price_panels.rds"))
climate  <- readRDS(file.path(derived_dir, "climate_panels.rds"))
floods   <- if (file.exists(flood_rds)) readRDS(flood_rds) else NULL
if (is.null(floods)) message("16: no GloFAS flood panel (step 15 found no GloFAS files); floods left out")

panels <- list()
if (!is.null(conflict)) panels$conf <- list(M = conflict$panels[[paste0("deaths_r", conflict_radius_km)]], f = function(s, n) log1p(s))
if (!is.null(prices))   panels$food <- list(M = prices$panels$food_infl / 10, f = function(s, n) s / n)
if (!is.null(climate)) {
  panels$heat <- list(M = climate$panels$heat,    f = function(s, n) s / n)
  panels$dry  <- list(M = climate$panels$drought, f = function(s, n) s / n)
  panels$wet  <- list(M = climate$panels$wet_m,   f = function(s, n) s)
}
if (!is.null(floods)) panels$gflood <- list(M = floods$panel, f = function(s, n) s)
panels <- Filter(function(p) !is.null(p$M), panels)
if (!length(panels)) skip_step("16: no exposure panels found")

add_acute <- function(d) {
  for (k in names(panels)) {
    P <- prep_cum(panels[[k]]$M); row <- match(d$cl_key, rownames(panels[[k]]$M))
    for (w in names(acute_windows)) {
      a <- d$interview_cmc + acute_windows[[w]][1]; b <- d$interview_cmc + acute_windows[[w]][2]
      d[[paste0(k, "_", w)]] <- panels[[k]]$f(window_sum(P, row, a, b), diff(acute_windows[[w]]) + 1)
    }
  }
  d$round_state       <- paste(d$round, d$state)
  d$round_zone_imonth <- paste(d$round, d$zone, d$interview_cmc)
  d$round_zone_age    <- paste(d$round, d$zone, d$age_m)
  d
}
samples <- lapply(list(iy = iy, anth = anth, hb = hbd, dia = dia), add_acute)

# Domains with at least 80% coverage of the recent and lead windows in every round
cover <- function(d, v) all(tapply(is.finite(d[[v]]), d$round, mean) >= 0.8)
dom <- names(panels)[vapply(names(panels), function(k)
  all(vapply(samples, function(d) cover(d, paste0(k, "_r3")) && cover(d, paste0(k, "_lead")), TRUE)), TRUE)]
dropped <- setdiff(names(panels), dom)
if (length(dropped)) message("16: left out (under 80% coverage): ", paste(dropped, collapse = ", "))
cat("16: domains:", paste(dom, collapse = ", "), "\n")
x_r3 <- paste0(dom, "_r3"); x_bg <- paste0(dom, "_bg"); x_lead <- paste0(dom, "_lead")


# ---- 3. Models ----------------------------------------------------------------------
fe16 <- c("round_state", "round_zone_imonth", "round_zone_age")
outcomes <- list(
  list(s = "iy",   y = "mdd",      label = "I. Minimum dietary diversity (linear probability)", harm = -1),
  list(s = "anth", y = "whz",      label = "J. Weight-for-height (WHZ)",                         harm = -1),
  list(s = "anth", y = "wasted",   label = "J. Wasting (linear probability)",                   harm = +1),
  list(s = "hb",   y = "hb",       label = "J. Hemoglobin (g/dL)",                              harm = -1),
  list(s = "hb",   y = "anemic",   label = "J. Anemia (linear probability)",                    harm = +1),
  list(s = "dia",  y = "diarrhea", label = "J. Diarrhea, last 2 weeks (linear probability)",    harm = +1))

results <- list()
for (o in outcomes) {
  d <- samples[[o$s]]
  for (pl in c(FALSE, TRUE)) {
    label <- if (pl) paste0(o$label, ", placebo after the interview") else o$label
    x <- c(x_r3, x_bg, if (pl) x_lead)
    fit <- tryCatch(fe_reg(d, o$y, x, fe16), error = function(e) { message("  ", label, ": ", conditionMessage(e)); NULL })
    if (!is.null(fit)) { r <- tidy_fe(fit, label); r$outcome <- o$y; r$harm <- o$harm; results[[label]] <- r }
  }
}
tab <- do.call(rbind, results)
write.csv(tab, file.path(out_dir, "16_diet_acute_models.csv"), row.names = FALSE)


# ---- 4. Descriptive checks ------------------------------------------------------------
prev_row <- function(d, y, label) {
  do.call(rbind, lapply(sort(unique(as.character(d$round))), function(r) {
    k <- d$round == r & !is.na(d[[y]])
    data.frame(outcome = label, round = r, mean = wmean(d[[y]][k], d$wt[k]), n = sum(k))
  }))
}
prev <- rbind(prev_row(samples$iy, "mdd", "Minimum dietary diversity, 6-23 months (share)"),
              prev_row(samples$iy, "food_groups", "Food groups, 6-23 months (mean of 8)"),
              prev_row(samples$anth, "whz", "Weight-for-height z-score (mean)"),
              prev_row(samples$anth, "wasted", "Wasting (share)"),
              prev_row(samples$hb, "hb", "Hemoglobin, 6-59 months (g/dL, mean)"),
              prev_row(samples$hb, "anemic", "Anemia, 6-59 months (share)"),
              prev_row(samples$dia, "diarrhea", "Diarrhea in the last 2 weeks (share)"))
write.csv(prev, file.path(out_dir, "16_prevalence.csv"), row.names = FALSE)
cat("\nOutcomes by round (weighted). Published 2023-24 NDHS: 12.4% of children 6-23 months met minimum dietary diversity.\n")
print(prev, digits = 3, row.names = FALSE)

fg <- grep("^fg_", names(samples$iy), value = TRUE)
fgt <- do.call(rbind, lapply(fg, function(v) prev_row(samples$iy, v, sub("^fg_", "", v))))
write.csv(fgt, file.path(out_dir, "16_food_groups.csv"), row.names = FALSE)
cat("\nShare of children 6-23 months given each food group (weighted):\n")
print(reshape(fgt[, c("outcome", "round", "mean")], idvar = "outcome", timevar = "round", direction = "wide"),
      digits = 2, row.names = FALSE)

expo_sum <- do.call(rbind, lapply(names(samples), function(s) {
  d <- samples[[s]]
  do.call(rbind, lapply(c(x_r3, x_lead), function(v) do.call(rbind, lapply(sort(unique(as.character(d$round))), function(r) {
    k <- d$round == r & is.finite(d[[v]])
    m <- wmean(d[[v]][k], d$wt[k])
    data.frame(sample = s, measure = v, round = r, mean = m,
               sd = sqrt(wmean((d[[v]][k] - m)^2, d$wt[k])), share_any = wmean(d[[v]][k] != 0, d$wt[k]))
  }))))
}))
write.csv(expo_sum, file.path(out_dir, "16_exposure_summary.csv"), row.names = FALSE)


# ---- 5. False discovery rate, then the reading set in advance ------------------------------
step_done("16 done: diet and acute-outcome models saved; rerunning step 14")
source("14_multiple_testing.R")
fdr <- read.csv(file.path(out_dir, "14_fdr.csv"))
fdr <- fdr[fdr$step == "16", c("model", "term", "q_acute", "q_secondary")]

main <- tab[!grepl("placebo", tab$model) & tab$term %in% x_r3, ]
plc  <- tab[grepl("placebo", tab$model) & tab$term %in% x_lead, ]
plc$model <- sub(", placebo after the interview$", "", plc$model)
plc$term  <- sub("_lead$", "_r3", plc$term)
read16 <- merge(main[, c("model", "outcome", "harm", "term", "estimate", "lower", "upper", "p_value", "n")],
                setNames(plc[, c("model", "term", "estimate", "lower", "upper")],
                         c("model", "term", "lead_estimate", "lead_lower", "lead_upper")),
                by = c("model", "term"), all.x = TRUE)
read16 <- merge(read16, fdr, by = c("model", "term"), all.x = TRUE)
adverse   <- sign(read16$estimate) == read16$harm
excludes0 <- read16$lower > 0 | read16$upper < 0
lead_ok   <- !is.na(read16$lead_lower) & read16$lead_lower <= 0 & read16$lead_upper >= 0
q_ok      <- !is.na(read16$q_acute) & read16$q_acute < 0.05
read16$reading <- ifelse(adverse & excludes0 & lead_ok & q_ok, "evidence of harm",
                  ifelse(adverse & excludes0 & lead_ok, "suggestive (fails the false discovery rate)",
                  ifelse(!adverse & excludes0, "interval excludes zero, not in the harmful direction", "none")))
# I is a single pre-specified test, judged on its interval and placebo
is_diet <- read16$outcome == "mdd" & read16$term == "food_r3"
read16$reading[is_diet] <- ifelse(adverse[is_diet] & excludes0[is_diet] & lead_ok[is_diet],
                                  "food measure reaches household diets", "not shown to reach household diets")
read16 <- read16[order(match(read16$outcome, sapply(outcomes, `[[`, "y")), match(read16$term, x_r3)), ]
is_diet <- read16$outcome == "mdd" & read16$term == "food_r3"
write.csv(read16, file.path(out_dir, "16_reading.csv"), row.names = FALSE)

cat("\nI. Diet check (pre-specified single test): food inflation in the 3 months before the interview\n")
print(read16[is_diet, c("estimate", "lower", "upper", "p_value", "lead_estimate", "lead_lower", "lead_upper", "q_acute", "reading", "n")],
      digits = 3, row.names = FALSE)
cat("\nAll outcomes: recent window (3 months before the interview), its placebo after the interview, and the reading set in advance\n")
print(read16[, c("outcome", "term", "estimate", "lower", "upper", "lead_estimate", "lead_lower", "lead_upper", "q_acute", "reading")],
      digits = 3, row.names = FALSE)
step_done("16 done: reading saved (16_reading.csv)")
