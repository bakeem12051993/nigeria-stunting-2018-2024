# =============================================================================
#  18_spatial_se.R: standard errors that allow for neighboring clusters,
#  specified before any run (written analysis plan, 23 November 2026).
#
#  Exposures are shared across nearby clusters (conflict within 25 km, the
#  nearest market, climate grid cells), so standard errors clustered by DHS
#  cluster may be too small. Coefficients do not change; only the variance is
#  recomputed, four ways:
#    dhs        clustered by DHS cluster (as reported; reproduced as a check)
#    conley50   Conley spatial standard errors, Bartlett kernel, 50 km cutoff,
#    conley100  and 100 km, between DHS clusters of both rounds (displaced
#               cluster coordinates)
#    state      clustered by state (37 states, both rounds together)
#  Models: main model (HAZ, stunting), placebo before conception (HAZ), and the
#  main model with flood windows (HAZ, stunting) when step 15 saved the flood panel.
#  Contributions to the change (Equation 4) for each domain, with each variance.
#  Reads derived/children_exposures.rds, clusters.rds, main_fits.rds and, if
#  present, glofas_floods.rds.
#  Writes output/18_spatial_se.csv and output/18_contribution_bounds.csv
# =============================================================================

source("00_settings.R"); source("00_functions.R")
for (f in file.path(derived_dir, c("children_exposures.rds", "clusters.rds", "main_fits.rds")))
  if (!file.exists(f)) skip_step(paste0("18: ", basename(f), " not found; run steps 01 to 07 first"))
ch       <- readRDS(file.path(derived_dir, "children_exposures.rds"))
clusters <- readRDS(file.path(derived_dir, "clusters.rds"))
fits     <- readRDS(file.path(derived_dir, "main_fits.rds"))

ch$round_zone_age  <- paste(ch$round, ch$zone, ch$age_m)
ch$round_zone_bmoy <- paste(ch$round, ch$zone, ch$birth_moy)
fe_main <- c("cl_key", "round_zone_age", "round_zone_bmoy")
x_main  <- fits$x_main
x_pre   <- paste0(unlist(fits$dom), "_pre")
cutoffs <- c(conley50 = 50, conley100 = 100)

# Flood windows, as in step 15
flood_rds <- file.path(derived_dir, "glofas_floods.rds")
xf <- character(0)
if (file.exists(flood_rds)) {
  M <- readRDS(flood_rds)$panel
  P <- prep_cum(M); row <- match(ch$cl_key, rownames(M))
  for (w in c("preg", "y1", "y2")) {
    a <- ch$birth_cmc + windows[[w]][1]; b <- pmin(ch$birth_cmc + windows[[w]][2], ch$interview_cmc)
    ch[[paste0("gflood_", w)]] <- window_sum(P, row, a, b)
  }
  xf <- paste0("gflood_", c("preg", "y1", "y2"))
} else message("18: no flood panel (derived/glofas_floods.rds); the flood model is left out")


# ---- The fixed-effects fit, keeping what the variances need ---------------------------
# Same steps as fe_reg() in 00_functions.R, then four variances from one fit.
fe_fit <- function(data, y, x, fe, w = "wt") {
  vars <- unique(c(y, x, fe, w, "psu"))                  # the same rows as fe_reg()
  d <- data[complete.cases(data[, vars]), c(vars, "state"), drop = FALSE]
  d$state[is.na(d$state)] <- "unknown"
  num <- vapply(d, is.numeric, logical(1))
  if (any(num)) d <- d[Reduce(`&`, lapply(d[num], is.finite)), , drop = FALSE]
  d <- d[d[[w]] > 0, , drop = FALSE]
  repeat {
    keep <- rep(TRUE, nrow(d))
    for (f in fe) { n <- table(d[[f]]); keep <- keep & n[as.character(d[[f]])] > 1 }
    if (all(keep)) break
    d <- d[keep, , drop = FALSE]
  }
  Z <- demean_fe(as.matrix(d[, c(y, x)]), d[fe], d[[w]])
  yd <- Z[, 1]; Xd <- Z[, -1, drop = FALSE]; wt <- d[[w]]
  keepx <- apply(Xd, 2, function(v) sum(abs(v)) > 1e-8)
  Xd <- Xd[, keepx, drop = FALSE]
  XtWX <- crossprod(Xd, Xd * wt)
  beta <- solve(XtWX, crossprod(Xd, yd * wt))[, 1]
  e <- yd - as.vector(Xd %*% beta)
  list(coef = beta, bread = solve(XtWX), score = Xd * (wt * e), N = nrow(d), K = ncol(Xd),
       cl_key = d$cl_key, psu = d$psu, state = d$state, y = y)
}
vc_groups <- function(fit, g) {
  S <- rowsum(fit$score, g); G <- nrow(S)
  V <- fit$bread %*% crossprod(S) %*% fit$bread * (G / (G - 1)) * ((fit$N - 1) / (fit$N - fit$K))
  dimnames(V) <- list(names(fit$coef), names(fit$coef)); V
}
# Distances between all clusters (km), computed once
cl_xy <- clusters[!is.na(clusters$lat), c("cl_key", "lat", "lon")]
rad <- pi / 180
la <- cl_xy$lat * rad; lo <- cl_xy$lon * rad
cosd <- outer(sin(la), sin(la)) + outer(cos(la), cos(la)) * cos(outer(lo, lo, "-"))
cosd[cosd > 1] <- 1
D <- 6371 * acos(cosd); rm(cosd)
dimnames(D) <- list(cl_xy$cl_key, cl_xy$cl_key)
vc_conley <- function(fit, cutoff) {
  S <- rowsum(fit$score, fit$cl_key); G <- nrow(S)
  k <- match(rownames(S), rownames(D))
  if (anyNA(k)) stop("18: clusters without coordinates: ", paste(rownames(S)[is.na(k)], collapse = ", "))
  W <- 1 - D[k, k] / cutoff; W[W < 0] <- 0                # Bartlett kernel
  V <- fit$bread %*% (t(S) %*% W %*% S) %*% fit$bread * (G / (G - 1)) * ((fit$N - 1) / (fit$N - fit$K))
  dimnames(V) <- list(names(fit$coef), names(fit$coef)); V
}
variances <- function(fit) c(list(dhs = vc_groups(fit, fit$psu)),
                             lapply(cutoffs, function(km) vc_conley(fit, km)),
                             list(state = vc_groups(fit, fit$state)))


# ---- Models ---------------------------------------------------------------------------------
specs <- list(
  list(label = "B. All shocks (HAZ)", y = "haz", x = x_main, ref = fits$haz),
  list(label = "B. All shocks (stunting, linear probability)", y = "stunted", x = x_main, ref = fits$stunted),
  list(label = "D. Placebo: before conception (HAZ)", y = "haz", x = c(x_main, x_pre), ref = NULL))
if (length(xf)) specs <- c(specs, list(
  list(label = "F. Floods added to all shocks (HAZ)", y = "haz", x = c(x_main, xf), ref = NULL),
  list(label = "F. Floods added to all shocks (stunting, linear probability)", y = "stunted", x = c(x_main, xf), ref = NULL)))

coef_rows <- list(); fitted <- list()
for (s in specs) {
  fit <- fe_fit(ch, s$y, s$x, fe_main)
  V <- variances(fit)
  if (!is.null(s$ref)) {                                   # reproduces step 07 exactly?
    gap <- max(abs(sqrt(diag(V$dhs)) - s$ref$se[names(fit$coef)]))
    cat(sprintf("%s: DHS-cluster standard errors reproduce step 07 (largest difference %.1e)\n", s$label, gap))
    if (gap > 1e-6) warning("18: DHS-cluster standard errors differ from step 07 for ", s$label)
  }
  se <- sapply(V, function(v) sqrt(diag(v)))
  r <- data.frame(model = s$label, term = names(fit$coef), estimate = fit$coef, n = fit$N,
                  clusters = length(unique(fit$psu)), states = length(unique(fit$state)), row.names = NULL)
  for (m in colnames(se)) {
    r[[paste0("se_", m)]]    <- se[, m]
    r[[paste0("lower_", m)]] <- fit$coef - 1.96 * se[, m]
    r[[paste0("upper_", m)]] <- fit$coef + 1.96 * se[, m]
    if (m != "dhs") r[[paste0("ratio_", m)]] <- se[, m] / se[, "dhs"]
  }
  coef_rows[[s$label]] <- r
  fitted[[s$label]] <- list(fit = fit, V = V, y = s$y)
}
coefs <- do.call(rbind, coef_rows)
write.csv(coefs, file.path(out_dir, "18_spatial_se.csv"), row.names = FALSE)


# ---- Contributions to the change (Equation 4), as in steps 08 and 15 -------------------------------
contrib <- function(label, outcome, scale, groups) {
  f <- fitted[[label]]; if (is.null(f)) return(NULL)
  x <- names(f$fit$coef)
  d <- ch[complete.cases(ch[, c(f$y, x, "wt", "cl_key")]), ]
  r <- d$round == "2023-24"
  dx <- sapply(x, function(v) wmean(d[[v]][r], d$wt[r]) - wmean(d[[v]][!r], d$wt[!r]))
  do.call(rbind, lapply(names(groups), function(g) {
    use <- groups[[g]]; a <- setNames(rep(0, length(x)), x); a[use] <- dx[use]
    est <- sum(a * f$fit$coef) * scale
    out <- data.frame(outcome = outcome, domain = g, contribution = est)
    for (m in names(f$V)) {
      se <- sqrt(as.numeric(t(a) %*% f$V[[m]] %*% a)) * scale
      out[[paste0("lower_", m)]] <- est - 1.96 * se
      out[[paste0("upper_", m)]] <- est + 1.96 * se
    }
    out
  }))
}
dom <- fits$dom
grp <- lapply(dom, function(p) grep(paste0("^(", paste(p, collapse = "|"), ")_(preg|y1|y2)$"), x_main, value = TRUE))
grp[["All shocks"]] <- x_main
cb <- rbind(contrib("B. All shocks (HAZ)", "HAZ (SD units)", 1, grp),
            contrib("B. All shocks (stunting, linear probability)", "Stunting (points)", 100, grp),
            if (length(xf)) contrib("F. Floods added to all shocks (HAZ)", "HAZ (SD units)", 1, list(floods = xf)),
            if (length(xf)) contrib("F. Floods added to all shocks (stunting, linear probability)", "Stunting (points)", 100, list(floods = xf)))
ms <- c("dhs", names(cutoffs), "state")
harm_up <- grepl("^Stunting", cb$outcome)
cb$most_harmful_dhs <- ifelse(harm_up, cb$upper_dhs, cb$lower_dhs)
cb$most_harmful_any <- ifelse(harm_up, apply(cb[, paste0("upper_", ms)], 1, max), apply(cb[, paste0("lower_", ms)], 1, min))
cb$most_conservative <- ms[ifelse(harm_up, apply(cb[, paste0("upper_", ms)], 1, which.max), apply(cb[, paste0("lower_", ms)], 1, which.min))]
write.csv(cb, file.path(out_dir, "18_contribution_bounds.csv"), row.names = FALSE)


# ---- Report ---------------------------------------------------------------------------------------
cat("\nStandard error ratios to the DHS-cluster standard errors (median and range over coefficients), by model:\n")
for (lab in names(coef_rows)) {
  r <- coef_rows[[lab]]
  cat(sprintf("  %s\n", lab))
  for (m in c(names(cutoffs), "state"))
    cat(sprintf("    %-10s median %.2f (%.2f to %.2f)\n", m, median(r[[paste0("ratio_", m)]]),
                min(r[[paste0("ratio_", m)]]), max(r[[paste0("ratio_", m)]])))
}
flip <- function(r, m) (r$lower_dhs > 0 | r$upper_dhs < 0) != (r[[paste0("lower_", m)]] > 0 | r[[paste0("upper_", m)]] < 0)
fl <- do.call(rbind, lapply(coef_rows, function(r) {
  z <- sapply(c(names(cutoffs), "state"), function(m) flip(r, m))
  if (!any(z)) return(NULL)
  k <- which(rowSums(z) > 0)
  data.frame(model = r$model[k], term = r$term[k], estimate = r$estimate[k],
             dhs = sprintf("%.3f to %.3f", r$lower_dhs[k], r$upper_dhs[k]),
             conley50 = sprintf("%.3f to %.3f", r$lower_conley50[k], r$upper_conley50[k]),
             conley100 = sprintf("%.3f to %.3f", r$lower_conley100[k], r$upper_conley100[k]),
             state = sprintf("%.3f to %.3f", r$lower_state[k], r$upper_state[k]))
}))
cat("\nIntervals that change whether they include zero:\n")
if (is.null(fl)) cat("  none\n") else print(fl, row.names = FALSE)
b <- coef_rows[["B. All shocks (HAZ)"]]
cat("\nMain model, HAZ (SD per unit), 95% CI by method:\n")
print(data.frame(term = b$term, estimate = round(b$estimate, 3),
                 dhs = sprintf("%.3f to %.3f", b$lower_dhs, b$upper_dhs),
                 conley50 = sprintf("%.3f to %.3f", b$lower_conley50, b$upper_conley50),
                 conley100 = sprintf("%.3f to %.3f", b$lower_conley100, b$upper_conley100),
                 state = sprintf("%.3f to %.3f", b$lower_state, b$upper_state)), row.names = FALSE)
cat("\nContributions to the change, 95% CI by method (stunting in percentage points):\n")
show <- cb[, c("outcome", "domain", "contribution", paste0(rep(c("lower_", "upper_"), length(ms)), rep(ms, each = 2)))]
show[, -(1:2)] <- round(show[, -(1:2)], 3)
print(show, row.names = FALSE)
cat("\nMost harmful contribution inside the 95% CI: DHS-cluster and most conservative method\n")
print(data.frame(cb[, c("outcome", "domain")], dhs = round(cb$most_harmful_dhs, 3),
                 most_conservative = round(cb$most_harmful_any, 3), method = cb$most_conservative), row.names = FALSE)
step_done("18 done: spatial standard errors saved (18_spatial_se.csv, 18_contribution_bounds.csv)")
