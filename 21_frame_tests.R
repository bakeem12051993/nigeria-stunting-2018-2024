# =============================================================================
#  21_frame_tests.R: how much of the change follows the sampling frame, and were
#  households selected for measurement at random?
#  Specified before running (written analysis plan, Part 8, 24 December 2026).
#
#  A. The frame effect with its own interval: the rise as surveyed minus the rise
#     with the distribution of households across states held fixed
#  B. Three-part decomposition: households across states, children per household,
#     and the level within states (average over the six orders of replacement)
#  C. Falsification test: the same decomposition for 2013 to 2018, two surveys on
#     the 2006 census frame (runs only if the 2013 NDHS files are in data/dhs)
#  D. The same accounting for other indicators
#  E. Randomization test: selected against other households within clusters
#  F. The rise if northern households had really grown faster since 2018
#
#  Unlike step 02, household shares and the totals used for post-stratification
#  are recomputed in every bootstrap replicate, so their sampling error counts.
#  Reads the KR, HR and PR files. Writes output/21a to 21i. About 2 to 5 minutes.
# =============================================================================

source("00_settings.R"); source("00_functions.R")
rounds <- available_rounds()
if (length(rounds) < 2) skip_step("21: needs the 2018 and the 2023-24 files")
set.seed(20261224)
n_perm <- 2000                                    # random reassignments in part E

# ---- Files, 2013 included if present ---------------------------------------------
files <- dhs_files
files[["2013"]] <- list(kr = dhs_find("KR", "6"), hr = dhs_find("HR", "6"))
has_2013 <- all(file.exists(file.path(dhs_dir, unlist(files[["2013"]]))))
path_of  <- function(yr, f) file.path(dhs_dir, files[[yr]][[f]])
label_of <- c("2013" = "2013", round_label)
kr_state <- c("2013" = "sstate",  state_var)
hr_state <- c("2013" = "shstate", pr_state_var)
north    <- names(zone_of_state)[grepl("^north", zone_of_state)]
cat("2013 NDHS files:", if (has_2013) "found; part C will run\n" else
    "not found; part C is skipped (add NGKR6A and NGHR6A to data/downloads and run 00_organize_files.R)\n")


# ---- Indicators ----------------------------------------------------------------------
# Each returns 1, 0 or a z-score, and NA where not observed. `who` picks the children
# the indicator applies to; `measured` marks those taken only in selected households.
z_below <- function(v, cut) ifelse(!is.na(v) & v < 9990, as.numeric(v < cut), NA)
indicators <- list(
  stunted      = list(label = "Stunting",                          measured = TRUE,  who = function(d) TRUE,
                      y = function(g) z_below(g("hw70"), -200)),
  haz          = list(label = "Mean HAZ (SD)",                     measured = TRUE,  who = function(d) TRUE,
                      y = function(g) { v <- g("hw70"); ifelse(!is.na(v) & v < 9990, v / 100, NA) }),
  underweight  = list(label = "Underweight",                       measured = TRUE,  who = function(d) TRUE,
                      y = function(g) z_below(g("hw71"), -200)),
  wasted       = list(label = "Wasting",                           measured = TRUE,  who = function(d) TRUE,
                      y = function(g) z_below(g("hw72"), -200)),
  diarrhea     = list(label = "Diarrhea, last 2 weeks",            measured = FALSE, who = function(d) TRUE,
                      y = function(g) ifelse(g("h11") %in% 1:2, 1, ifelse(g("h11") %in% 0, 0, NA))),
  no_dpt       = list(label = "No DPT vaccination, 12-23 months",  measured = FALSE, who = function(d) d$age_m %in% 12:23,
                      y = function(g) { a <- g("h3"); b <- g("h51")      # DPT 1, or pentavalent 1
                        ifelse(a %in% 1:3 | b %in% 1:3, 0, ifelse(a %in% 0 | b %in% 0, 1, NA)) }),
  home_birth   = list(label = "Home birth, last 2 years",          measured = FALSE, who = function(d) d$age_m %in% 0:23,
                      y = function(g) { m <- g("m15"); ifelse(is.na(m) | m >= 97, NA, as.numeric(m %in% 10:19)) }),
  no_education = list(label = "Mother with no education",          measured = FALSE, who = function(d) TRUE,
                      y = function(g) { v <- g("v106"); ifelse(v %in% 0:3, as.numeric(v == 0), NA) }),
  open_defec   = list(label = "Open defecation",                   measured = FALSE, who = function(d) TRUE,
                      y = function(g) { v <- g("v116"); ifelse(is.na(v) | v %in% codes$toilet_na[-1], NA,
                                                               as.numeric(v %in% codes$toilet_open)) }))
raw_vars <- c("hw70", "hw71", "hw72", "h11", "h3", "h51", "m15", "v106", "v116")


# ---- One row per cluster --------------------------------------------------------------
# hh  weighted households; for each indicator k: D_k weighted children it applies to,
# M_k weighted children observed, Y_k their weighted sum. Everything below is a
# function of these cluster totals.
cluster_table <- function(yr) {
  h <- read_dhs(path_of(yr, "hr"), c("hv001", "hv005", "hv008", "hv021", "hv022", "hv025", hr_state[[yr]]))
  H <- data.frame(cl = getv(h, "hv001"), w = getv(h, "hv005") / 1e6, cmc = getv(h, "hv008"),
                  psu = getv(h, "hv021"), strata = getv(h, "hv022"), res = getv(h, "hv025"),
                  state = state_key(lab_of(h, hr_state[[yr]])))
  k <- read_dhs(path_of(yr, "kr"), c("v001", "v005", "v008", "v042", "b3", "b5", "b9", raw_vars, kr_state[[yr]]))
  g <- function(v) getv(k, v)
  d <- data.frame(cl = g("v001"), w = g("v005") / 1e6, age_m = g("v008") - g("b3"), selected = g("v042") %in% 1,
                  ok = g("b5") %in% 1 & g("b9") %in% 0)
  d$ok <- d$ok & d$age_m >= 0 & d$age_m < 60
  first <- function(x) x[1]
  out <- data.frame(cl = sort(unique(H$cl)))
  at  <- function(v, by, f) as.vector(tapply(v, factor(by, levels = out$cl), f))
  out$hh     <- at(H$w, H$cl, sum)
  out$psu    <- paste(yr, at(H$psu, H$cl, first))
  out$strata <- paste(yr, at(H$strata, H$cl, first))
  out$res    <- at(H$res, H$cl, first)
  out$state  <- at(H$state, H$cl, first)
  if (anyNA(out$state)) {                         # state missing in HR: take it from KR
    ks <- tapply(state_key(lab_of(k, kr_state[[yr]])), d$cl, first)
    i <- is.na(out$state); out$state[i] <- ks[as.character(out$cl[i])]
  }
  cover <- c()
  for (n in names(indicators)) {
    I  <- indicators[[n]]; y <- I$y(g)
    el <- d$ok & I$who(d); ob <- el & !is.na(y)
    out[[paste0("D_", n)]] <- at(ifelse(el, d$w, 0), d$cl, sum)
    out[[paste0("M_", n)]] <- at(ifelse(ob, d$w, 0), d$cl, sum)
    out[[paste0("Y_", n)]] <- at(ifelse(ob, d$w * y, 0), d$cl, sum)
    base <- if (I$measured && any(d$selected)) el & d$selected else el
    cover[n] <- 100 * sum(d$w[ob]) / sum(d$w[base])
  }
  out[is.na(out)] <- 0                            # clusters with no children under 5
  out$round <- label_of[[yr]]
  attr(out, "cover") <- cover; attr(out, "mid") <- mean(H$cmc, na.rm = TRUE)
  out
}
years <- c(if (has_2013) "2013", rounds)
tabs  <- setNames(lapply(years, cluster_table), label_of[years])
cover <- sapply(tabs, attr, "cover"); mid <- sapply(tabs, attr, "mid")
all_cl <- do.call(rbind, tabs); rownames(all_cl) <- NULL
all_cl$one <- 1
cat("\nShare of eligible children observed (%):\n"); print(round(cover, 1))

# A stratum with a single cluster cannot be resampled, so it is joined to the other stratum
# of its state (2013 only: urban Akwa Ibom). This affects the intervals, not the estimates.
size <- table(all_cl$strata)
for (one_cl in names(size)[size == 1]) {
  i <- all_cl$strata == one_cl
  all_cl$strata[all_cl$round == all_cl$round[i] & all_cl$state == all_cl$state[i]] <- paste(one_cl, "joined")
}
replicates_for <- function(rows) as.svrepdesign(
  svydesign(ids = ~psu, strata = ~strata, weights = ~one, data = all_cl[rows, ], nest = TRUE),
  type = "subbootstrap", replicates = n_boot)
main <- all_cl$round != "2013"
rdes <- replicates_for(main)
RW   <- matrix(0, nrow(all_cl), n_boot)            # one column of cluster multipliers per replicate
RW[main, ] <- as.matrix(weights(rdes, "analysis"))
if (any(!main)) {                                 # 2013 has draws of its own, so that adding it
  seed <- get(".Random.seed", envir = globalenv()); set.seed(2013)             # leaves every other interval unchanged
  RW[!main, ] <- as.matrix(weights(replicates_for(!main), "analysis"))
  assign(".Random.seed", seed, envir = globalenv())
}


# ---- The three factors in each state -----------------------------------------------------
# H share of households, C children per household, P level (post-stratified by
# urban and rural residence). National level = sum(H * C * P) / sum(H * C).
states <- sort(unique(all_cl$state))
factors_of <- function(w, k, n) {
  i  <- all_cl$round == k; d <- all_cl[i, ]; w <- w[i]
  st <- factor(d$state, levels = states); ce <- interaction(st, factor(d$res, levels = 1:2))
  s  <- function(v, f) { t <- tapply(w * v, f, sum); t[is.na(t)] <- 0; as.vector(t) }
  hh <- s(d$hh, st)
  D  <- s(d[[paste0("D_", n)]], ce); M <- s(d[[paste0("M_", n)]], ce); Y <- s(d[[paste0("Y_", n)]], ce)
  Ds <- s(d[[paste0("D_", n)]], st); Ms <- s(d[[paste0("M_", n)]], st); Ys <- s(d[[paste0("Y_", n)]], st)
  r  <- ifelse(M > 0, Y / M, rep(Ys / Ms, 2))     # a cell with none observed takes its state's level
  r[!is.finite(r)] <- 0
  P  <- colSums(matrix(D * r, nrow = 2, byrow = TRUE)) / Ds; P[!is.finite(P)] <- 0
  C  <- Ds / hh; C[!is.finite(C)] <- 0
  list(H = hh / sum(hh), C = C, P = P)
}
level <- function(H, C, P) sum(H * C * P) / sum(H * C)
three_part <- function(a, b) {                    # a = earlier round, b = later round
  f <- function(h, c, p) level((if (h) b else a)$H, (if (c) b else a)$C, (if (p) b else a)$P)
  v <- function(...) f(...)
  o <- c(households = (2 * (v(1,0,0) - v(0,0,0)) + (v(1,1,0) - v(0,1,0)) + (v(1,0,1) - v(0,0,1)) + 2 * (v(1,1,1) - v(0,1,1))) / 6,
         children   = (2 * (v(0,1,0) - v(0,0,0)) + (v(1,1,0) - v(1,0,0)) + (v(0,1,1) - v(0,0,1)) + 2 * (v(1,1,1) - v(1,0,1))) / 6,
         within     = (2 * (v(0,0,1) - v(0,0,0)) + (v(1,0,1) - v(1,0,0)) + (v(0,1,1) - v(0,1,0)) + 2 * (v(1,1,1) - v(1,1,0))) / 6)
  c(total = v(1,1,1) - v(0,0,0), o)
}
boot <- function(fun) {                           # point estimate, bootstrap SE and 95% interval
  est <- fun(all_cl$one)
  th  <- t(apply(RW, 2, fun)); if (length(est) == 1) th <- matrix(th, ncol = 1)
  se  <- sqrt(diag(as.matrix(svrVar(th, rdes$scale, rdes$rscales, mse = rdes$mse, coef = est))))
  data.frame(term = names(est), estimate = est, se = se, lower = est - 1.96 * se, upper = est + 1.96 * se, row.names = NULL)
}
unit <- function(n) if (n == "haz") 1 else 100    # percentage points, or SD
scaled <- function(r, n) { r[c("estimate", "se", "lower", "upper")] <- r[c("estimate", "se", "lower", "upper")] * unit(n); r }
A <- "2018"; B <- round_label[["2024"]]


# ---- A. Frame effect ------------------------------------------------------------------------
frame_effect <- function(n) function(w) {
  a <- factors_of(w, A, n); b <- factors_of(w, B, n)
  s  <- level(b$H, b$C, b$P) - level(a$H, a$C, a$P)
  f18 <- level(a$H, b$C, b$P) - level(a$H, a$C, a$P)
  f24 <- level(b$H, b$C, b$P) - level(b$H, a$C, a$P)
  c(as_surveyed = s, households_fixed_2018 = f18, households_fixed_2024 = f24,
    frame_effect_2018 = s - f18, frame_effect_2024 = s - f24)
}
outA <- do.call(rbind, lapply(c("stunted", "haz"), function(n)
  cbind(outcome = indicators[[n]]$label, scaled(boot(frame_effect(n)), n))))
cat("\nA. Rise as surveyed, with households fixed, and the difference (points; SD for HAZ):\n")
print(outA, digits = 3, row.names = FALSE)
write.csv(outA, file.path(out_dir, "21a_frame_effect.csv"), row.names = FALSE)
old <- file.path(out_dir, "04b_frame_constant.csv")
if (file.exists(old)) {                           # the same point estimates by step 02
  o <- read.csv(old); o <- 100 * o$estimate[grepl("^stunted", o$analysis)]
  gap <- max(abs(o - outA$estimate[1:3]))
  cat(sprintf("Check against step 02: largest difference in the three point estimates %.3f points%s\n", gap,
              if (gap > 0.05) "  <-- CHECK: larger than expected" else " (agrees)"))
}


# ---- B. Three-part decomposition; D. other indicators ------------------------------------------
usable <- names(indicators)[sapply(names(indicators), function(n) all(cover[n, c(A, B)] >= 90))]
if (length(setdiff(names(indicators), usable)))
  message("Left out of part D (observed for under 90% of eligible children): ",
          paste(setdiff(names(indicators), usable), collapse = ", "))
parts <- function(n, a = A, b = B) function(w) three_part(factors_of(w, a, n), factors_of(w, b, n))
levels_of <- function(n, k) { f <- factors_of(all_cl$one, k, n); level(f$H, f$C, f$P) * unit(n) }
gap_of <- function(n) {                           # North minus South in 2018, children as weights
  f <- factors_of(all_cl$one, A, n); i <- states %in% north
  (level(f$H * i, f$C, f$P) - level(f$H * !i, f$C, f$P)) * unit(n)
}
outD <- do.call(rbind, lapply(union(c("stunted", "haz"), usable), function(n)
  cbind(outcome = indicators[[n]]$label, level_2018 = levels_of(n, A), level_2024 = levels_of(n, B),
        north_south_gap_2018 = gap_of(n), scaled(boot(parts(n)), n))))
cat("\nB and D. Change from 2018 to 2023-24 in three parts (points; SD for HAZ):\n")
print(outD[, c("outcome", "term", "estimate", "lower", "upper")], digits = 3, row.names = FALSE)
write.csv(outD[outD$outcome %in% c("Stunting", "Mean HAZ (SD)"), ], file.path(out_dir, "21b_three_part.csv"), row.names = FALSE)
write.csv(outD, file.path(out_dir, "21d_indicators.csv"), row.names = FALSE)


# ---- C. Falsification test, 2013 to 2018 ----------------------------------------------------------
if (has_2013) {
  outC <- do.call(rbind, lapply(c("stunted", "haz"), function(n)
    cbind(outcome = indicators[[n]]$label, scaled(boot(parts(n, "2013", A)), n))))
  h1 <- outC[outC$outcome == "Stunting" & outC$term == "households", ]
  h2 <- outD[outD$outcome == "Stunting" & outD$term == "households", ]
  pass <- (h1$lower <= 0 & h1$upper >= 0) || abs(h1$estimate) < abs(h2$estimate) / 2
  cat("\nC. The same for 2013 to 2018, both on the 2006 census frame:\n"); print(outC, digits = 3, row.names = FALSE)
  nh <- sapply(names(tabs), function(k) 100 * sum(factors_of(all_cl$one, k, "stunted")$H[states %in% north]))
  cat("North's share of households (%):", paste(names(nh), round(nh, 1), collapse = "; "), "\n")
  cat("Falsification test:", if (pass) "PASSES" else "FAILS: the household part cannot be tied to the new frame", "\n")
  write.csv(outC, file.path(out_dir, "21c_falsification_2013_2018.csv"), row.names = FALSE)

  # Quality of the 2013 height data, with the definitions that step 01 uses for the
  # other two rounds (02_data_quality.csv). Height was measured in all households in 2013.
  quality13 <- local({
    k <- read_dhs(path_of("2013", "kr"), c("v008", "b3", "b5", "b9", "hw13", "hw70"))
    age <- getv(k, "v008") - getv(k, "b3")
    e <- getv(k, "b5") %in% 1 & getv(k, "b9") %in% 0 & age >= 0 & age < 60
    v <- getv(k, "hw70")[e]; z <- ifelse(!is.na(v) & v < 9996, v / 100, NA)
    data.frame(round = "2013", eligible = sum(e), pct_measured = 100 * mean(getv(k, "hw13")[e] %in% 0),
               pct_valid_haz = 100 * mean(!is.na(z)), pct_flagged_haz = 100 * mean(v %in% 9996:9998),
               sd_haz = sd(z, na.rm = TRUE))
  })
  cat("Quality of the 2013 height data:\n"); print(quality13, digits = 3, row.names = FALSE)
  write.csv(quality13, file.path(out_dir, "21i_height_quality_2013.csv"), row.names = FALSE)
}


# ---- F. The rise under real growth gaps -----------------------------------------------------------
yrs <- (mid[[B]] - mid[[A]]) / 12
grow <- function(w) {
  a <- factors_of(w, A, "stunted"); b <- factors_of(w, B, "stunted"); i <- states %in% north
  out <- sapply(0:3, function(g) { h <- a$H * ifelse(i, exp(g / 100 * yrs), 1); h <- h / sum(h)
                                   level(h, b$C, b$P) - level(a$H, a$C, a$P) })
  shr <- function(h) sum(h[i]) / sum(h)
  c(setNames(out, paste0("rise_if_gap_", 0:3)), gap_needed = 100 * (qlogis(shr(b$H)) - qlogis(shr(a$H))) / yrs / 100)
}
outF <- scaled(boot(grow), "stunted")
cat(sprintf("\nF. Rise in stunting (points) if northern households had grown 0 to 3 points a year faster over %.1f years,\n   and the gap (points a year) that would reproduce the surveyed shift:\n", yrs))
print(outF, digits = 3, row.names = FALSE)
write.csv(outF, file.path(out_dir, "21g_growth_scenarios.csv"), row.names = FALSE)


# ---- E. Selected against other households within clusters --------------------------------------------
household_counts <- function(yr) {
  h <- read_dhs(dhs_path(yr, "hr"), c("hv001", "hv002", "hv042", pr_zone_var[[yr]]))
  H <- data.frame(cl = getv(h, "hv001"), id = paste(getv(h, "hv001"), getv(h, "hv002")),
                  sel = as.numeric(getv(h, "hv042") %in% 1), zone = zone_from(lab_of(h, pr_zone_var[[yr]])))
  p <- read_dhs(dhs_path(yr, "pr"), c("hv001", "hv002", "hv104", "hv105"))
  id <- factor(paste(getv(p, "hv001"), getv(p, "hv002")), levels = H$id)
  age <- getv(p, "hv105"); sex <- getv(p, "hv104")
  n <- function(keep) { t <- tapply(as.numeric(keep %in% TRUE), id, sum); t[is.na(t)] <- 0; as.vector(t) }
  cbind(H, under5 = n(age %in% 0:4), age5to9 = n(age %in% 5:9), women15to49 = n(sex == 2 & age %in% 15:49),
        men15to59 = n(sex == 1 & age %in% 15:59), members = n(rep(TRUE, length(age))),
        a34 = n(age %in% 3:4), a56 = n(age %in% 5:6), round = round_label[[yr]])
}
groups <- c(under5 = "Children under 5", a34 = "Children 3 and 4", a56 = "Children 5 and 6",
            age5to9 = "Children 5 to 9", women15to49 = "Women 15 to 49",
            men15to59 = "Men 15 to 59", members = "All members")
random_test <- function(H) {
  H <- H[!is.na(H$zone), ]; H <- H[order(H$cl), ]
  nk <- ave(H$sel, H$cl, FUN = sum); n <- ave(H$sel, H$cl, FUN = length)
  H <- H[nk > 0 & nk < n, ]                       # clusters with both kinds of household
  nk <- ave(H$sel, H$cl, FUN = sum); n <- ave(H$sel, H$cl, FUN = length)
  z  <- factor(H$zone); start <- match(H$cl, H$cl) - 1
  Yt <- sapply(names(groups), function(v) H[[v]] - ave(H[[v]], H$cl))   # within-cluster deviations
  den <- as.vector(rowsum((H$sel - nk / n)^2, z))
  stat <- function(x) rowsum(x * Yt, z) / den                           # mean within-cluster difference
  tot34 <- as.vector(rowsum(H$a34, z)); tot56 <- as.vector(rowsum(H$a56, z))
  rat <- function(x) { s34 <- as.vector(rowsum(x * H$a34, z)); s56 <- as.vector(rowsum(x * H$a56, z))
    log(s56 / s34) - log((tot56 - s56) / (tot34 - s34)) }
  obs <- stat(H$sel); obr <- rat(H$sel)
  perS <- array(0, c(dim(obs), n_perm)); perR <- matrix(0, nlevels(z), n_perm)
  for (b in seq_len(n_perm)) {
    o <- order(H$cl, runif(nrow(H)))
    x <- numeric(nrow(H)); x[o] <- as.numeric(seq_along(o) - start[o] <= nk[o])
    perS[, , b] <- stat(x); perR[, b] <- rat(x)
  }
  pv <- function(o, p) (1 + sum(abs(p) >= abs(o) - 1e-12)) / (length(p) + 1)
  mean_by <- function(v, s) as.vector(tapply(H[[v]][H$sel == s], z[H$sel == s], mean))
  e <- do.call(rbind, lapply(seq_along(groups), function(j) { se <- apply(perS[, j, ], 1, sd)
    data.frame(round = H$round[1], zone = levels(z), group = groups[[j]], mean_selected = mean_by(names(groups)[j], 1),
               mean_other = mean_by(names(groups)[j], 0), difference = obs[, j], lower = obs[, j] - 1.96 * se,
               upper = obs[, j] + 1.96 * se, p = sapply(seq_len(nlevels(z)), function(i) pv(obs[i, j], perS[i, j, ]))) }))
  sr <- apply(perR, 1, sd)
  r <- data.frame(round = H$round[1], zone = levels(z), ratio_selected = as.vector(rowsum(H$sel * H$a56, z) / rowsum(H$sel * H$a34, z)),
                  ratio_other = as.vector(rowsum((1 - H$sel) * H$a56, z) / rowsum((1 - H$sel) * H$a34, z)),
                  ratio_of_ratios = exp(obr), lower = exp(obr - 1.96 * sr), upper = exp(obr + 1.96 * sr),
                  p = sapply(seq_len(nlevels(z)), function(i) pv(obr[i], perR[i, ])))
  list(e = e, r = r)
}
tests <- lapply(rounds, function(yr) random_test(household_counts(yr)))
outE <- do.call(rbind, lapply(tests, `[[`, "e")); outR <- do.call(rbind, lapply(tests, `[[`, "r"))
u5 <- outE$group == groups[["under5"]]
outE$q <- NA; outE$q[u5] <- p.adjust(outE$p[u5], "BH")      # the 12 zone-by-round tests
rownames(outE) <- NULL; rownames(outR) <- NULL
cat("\nE. Selected minus other households, within clusters (people per household):\n")
print(outE, digits = 2, row.names = FALSE)
cat("\n   Children aged 5 and 6 for each child aged 3 and 4 (descriptive: the last ratio falls below 1 both when\n   ages are moved past 5 and when young children are left out, so the reading below uses counts):\n")
print(outR, digits = 3, row.names = FALSE)
# Reading, for the zones and rounds where the test for children under 5 has q < 0.05
pick <- function(g) { x <- outE[outE$group == groups[[g]], ]; x[match(paste(flag$round, flag$zone), paste(x$round, x$zone)), ] }
flag <- outE[u5 & outE$q < 0.05, c("round", "zone", "difference", "q")]
if (nrow(flag)) {
  above <- function(g) pick(g)$lower > 0; below <- function(g) pick(g)$upper < 0
  flag$reading <- ifelse(flag$difference < 0, "fewer young children in the selected households",
    ifelse(above("age5to9") & above("women15to49") & above("men15to59"), "larger households selected",
    ifelse(above("a34") & below("a56"), "ages moved past 5 in the other households",
    ifelse(!above("a56") & !below("a56") & !above("women15to49") & !above("men15to59"),
           "young children left out of the other households", "unclear"))))
  cat("\n   Reading where q < 0.05:\n"); print(flag, digits = 2, row.names = FALSE)
} else cat("\n   No zone has q < 0.05: no sign that the selected households differ in young children.\n")
write.csv(outE, file.path(out_dir, "21e_selection_test.csv"), row.names = FALSE)
write.csv(flag, file.path(out_dir, "21h_selection_reading.csv"), row.names = FALSE)
write.csv(outR, file.path(out_dir, "21f_age_ratio.csv"), row.names = FALSE)
step_done("21 done: frame, composition and selection tests saved")
