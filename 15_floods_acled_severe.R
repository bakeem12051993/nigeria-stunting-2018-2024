# =============================================================================
#  15_floods_acled_severe.R: three added analyses, specified before any data
#  were downloaded (written analysis plan, 22 November 2026). All are reported
#  whatever they show.
#
#  F. Floods from GloFAS v4.0 daily river discharge (2011-2025). For each
#     cluster, the river cell is the grid cell within flood_river_km of the
#     cluster point with the largest mean discharge; clusters whose largest mean
#     discharge is below flood_min_discharge are treated as not exposed. The
#     flood threshold is the median annual maximum daily discharge of that cell
#     over the complete years downloaded (about the 2-year return level); a flood
#     month has at least one day above it. Exposure: number of flood months in each window.
#     Models: main model + flood windows (HAZ and stunting); placebo with every
#     before-conception window; flood contribution to the change (Equation 4).
#  G. Conflict measured with ACLED (battles, violence against civilians,
#     explosions/remote violence; geo-precision 1-2), within 25 km:
#     log(1 + fatalities) and log(1 + events), each in place of the UCDP measure,
#     with its placebo.
#  H. Severe stunting (HAZ below -3), linear probability, main model; weighted
#     prevalence by round.
#  Ends by rerunning step 14, so the false discovery rate covers these estimates.
#
#  Reads derived/children_exposures.rds, clusters.rds, main_fits.rds, the GloFAS
#  .nc files (data/external/glofas) and the ACLED csv (data/external/acled).
#  Either data source may be missing; its part is then skipped with a message.
#  Writes output/15_added_models.csv, 15_flood_contribution.csv,
#  15_severe_prevalence.csv, 15_exposure_summary.csv, and the cluster-month
#  flood panel derived/glofas_floods.rds (reused by step 16)
# =============================================================================

source("00_settings.R"); source("00_functions.R")
for (f in file.path(derived_dir, c("children_exposures.rds", "clusters.rds", "main_fits.rds")))
  if (!file.exists(f)) skip_step(paste0("15: ", basename(f), " not found; run steps 01 to 07 first"))
ch       <- readRDS(file.path(derived_dir, "children_exposures.rds"))
clusters <- readRDS(file.path(derived_dir, "clusters.rds"))
fits     <- readRDS(file.path(derived_dir, "main_fits.rds"))

ch$round_zone_age  <- paste(ch$round, ch$zone, ch$age_m)
ch$round_zone_bmoy <- paste(ch$round, ch$zone, ch$birth_moy)
fe_main  <- c("cl_key", "round_zone_age", "round_zone_bmoy")
main_win <- c("preg", "y1", "y2")
x_main   <- fits$x_main
x_pre    <- paste0(unlist(fits$dom), "_pre")
terms_for <- function(prefix, wins = main_win) paste(prefix, wins, sep = "_")
cmc_range <- c(min(ch$birth_cmc) + windows$pre[1], max(ch$interview_cmc) + post_window[2])

results <- list(); summ <- list()
fit_and_store <- function(label, y, x, data = ch) {
  fit <- tryCatch(fe_reg(data, y, x, fe_main), error = function(e) { message("  ", label, ": ", conditionMessage(e)); NULL })
  if (!is.null(fit)) results[[label]] <<- tidy_fe(fit, label)
  fit
}

# Windows for each child, as in step 06 (lived months only; placebo before conception)
win <- list()
for (w in names(windows)) {
  a <- ch$birth_cmc + windows[[w]][1]; b <- ch$birth_cmc + windows[[w]][2]
  if (w != "pre") b <- pmin(b, ch$interview_cmc)
  win[[w]] <- list(a = a, b = b)
}
add_windows <- function(M, name, transform) {
  P <- prep_cum(M); row <- match(ch$cl_key, rownames(M))
  for (w in names(win)) ch[[paste0(name, "_", w)]] <<- transform(window_sum(P, row, win[[w]]$a, win[[w]]$b))
}
has <- function(v) v %in% names(ch) && all(tapply(is.finite(ch[[v]]), ch$round, mean) >= 0.8)


# ---- F. Floods from GloFAS ----------------------------------------------------------------
glofas_files <- list.files(glofas_dir, pattern = "\\.nc$", full.names = TRUE, ignore.case = TRUE)
if (!length(glofas_files)) {           # in case they were filed with the ERA5-Land files
  e <- list.files(era5_dir, pattern = "\\.nc$", full.names = TRUE, ignore.case = TRUE)
  glofas_files <- e[vapply(e, function(f) any(grepl("dis24|avg_dis", nc_vars(f))), logical(1))]
}

build_floods <- function(files) {
  if (!requireNamespace("ncdf4", quietly = TRUE)) { message("F: install the ncdf4 package to read GloFAS"); return(NULL) }
  grid <- NULL; need <- NULL; mon <- list(); dsum <- 0; dn <- 0; ann <- list(); ndays <- list()
  for (f in sort(files)) {
    nc <- ncdf4::nc_open(f)
    v  <- grep("dis24|avg_dis", names(nc$var), value = TRUE)[1]  # dis24, or avg_dis since 2026
    if (is.na(v)) v <- names(nc$var)[vapply(nc$var, function(x) x$ndims, 1) == 3][1]
    dn_ <- vapply(nc$var[[v]]$dim, function(d) d$name, "")
    lon_n <- dn_[grepl("^lon", dn_)][1]; lat_n <- dn_[grepl("^lat", dn_)][1]
    tim_n <- dn_[!dn_ %in% c(lon_n, lat_n)][1]
    lon <- ncdf4::ncvar_get(nc, lon_n); lat <- ncdf4::ncvar_get(nc, lat_n)
    if (is.null(grid)) {
      grid <- list(lon = lon, lat = lat)
      # Candidate river cells: every cell within flood_river_km of some cluster
      cand <- lapply(seq_len(nrow(clusters)), function(i) {
        li <- which(abs(lon - clusters$lon[i]) <= 0.2); lj <- which(abs(lat - clusters$lat[i]) <= 0.2)
        if (!length(li) || !length(lj)) return(NULL)
        g <- expand.grid(i = li, j = lj)
        d <- haversine_km(clusters$lat[i], clusters$lon[i], lat[g$j], lon[g$i])
        g[d <= flood_river_km, , drop = FALSE]
      })
      need <- unique(do.call(rbind, cand))
      need$id <- paste(need$i, need$j)
      cand <- lapply(cand, function(g) if (is.null(g)) character(0) else paste(g$i, g$j))
    } else if (length(lon) != length(grid$lon) || length(lat) != length(grid$lat) ||
               max(abs(lon - grid$lon)) > 1e-6 || max(abs(lat - grid$lat)) > 1e-6) {
      ncdf4::nc_close(nc); stop("F: GloFAS files do not share one grid; download them with the same area")
    }
    tt <- nc_valid_time(f)
    if (is.null(tt)) { ncdf4::nc_close(nc); stop("F: no dates readable in ", basename(f)) }
    # GloFAS stamps "average discharge in the last 24 hours" at the END of the day
    # (00:00 the next day), so a year's file runs from 2 January to 1 January.
    # Step back one day so each value belongs to the day it covers.
    if (all(format(tt, "%H:%M:%S", tz = "UTC") == "00:00:00") && format(min(tt), "%m-%d", tz = "UTC") == "01-02")
      tt <- tt - 86400
    perm <- match(c(lon_n, lat_n, tim_n), dn_)
    # Read at most a year of days at a time, so one large multi-year file also works
    for (bk in split(seq_along(tt), ceiling(seq_along(tt) / 366))) {
      start <- rep(1, length(dn_)); count <- rep(-1, length(dn_))
      start[perm[3]] <- bk[1]; count[perm[3]] <- length(bk)
      arr <- aperm(ncdf4::ncvar_get(nc, v, start = start, count = count, collapse_degen = FALSE), perm)
      tb <- tt[bk]
      X <- matrix(arr[cbind(rep(need$i, each = length(tb)), rep(need$j, each = length(tb)),
                            rep(seq_along(tb), nrow(need)))], nrow = nrow(need), byrow = TRUE)
      rm(arr)
      cmc <- cmc_from_date(as.Date(tb)); yr <- as.integer(format(tb, "%Y"))
      mx <- function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)   # ocean cells: missing
      by_max <- function(g) { m <- t(apply(X, 1, function(r) tapply(r, g, mx)))
                              if (length(unique(g)) == 1) m <- t(m)
                              colnames(m) <- sort(unique(g)); m }
      mon[[length(mon) + 1]] <- by_max(cmc)
      ann[[length(ann) + 1]] <- by_max(yr)
      ndays[[length(ndays) + 1]] <- table(yr)
      dsum <- dsum + rowSums(X, na.rm = TRUE); dn <- dn + rowSums(!is.na(X))
    }
    ncdf4::nc_close(nc)
    cat("  read", basename(f), ":", length(tt), "days\n")
  }
  max_by_name <- function(L) {               # a month or year split across reads: take the max
    Z <- do.call(cbind, L); nm <- sort(unique(colnames(Z)))
    mx <- function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)
    matrix(vapply(nm, function(k) apply(Z[, colnames(Z) == k, drop = FALSE], 1, mx), numeric(nrow(Z))),
           nrow = nrow(Z), dimnames = list(NULL, nm))
  }
  M_cell <- max_by_name(mon)
  A_cell <- max_by_name(ann)
  mean_q <- dsum / pmax(dn, 1)
  nd_all <- unlist(lapply(ndays, function(x) setNames(as.vector(x), names(x))))
  nd <- tapply(nd_all, names(nd_all), sum)
  full_years <- names(nd)[nd >= 360]                     # thresholds from complete years only
  if (!length(full_years)) stop("F: no complete year of GloFAS data")
  thr    <- apply(A_cell[, colnames(A_cell) %in% full_years, drop = FALSE], 1, median, na.rm = TRUE)
  cat("F: flood thresholds from", length(full_years), "complete years:", min(full_years), "to", max(full_years), "\n")

  # River cell for each cluster
  pick <- vapply(cand, function(ids) {
    if (!length(ids)) return(NA_integer_)
    k <- match(ids, need$id); k[which.max(mean_q[k])]
  }, integer(1))
  river_q <- ifelse(is.na(pick), NA, mean_q[pick])
  exposed <- !is.na(pick) & river_q >= flood_min_discharge

  months <- seq(cmc_range[1], cmc_range[2])
  M <- matrix(NA_real_, nrow(clusters), length(months), dimnames = list(clusters$cl_key, months))
  cov <- intersect(as.character(months), colnames(M_cell))
  M[, cov] <- 0
  if (any(exposed)) {
    F <- M_cell[pick[exposed], cov, drop = FALSE] > thr[pick[exposed]]
    M[exposed, cov] <- 1 * F
  }
  cat(sprintf("F: %d of %d clusters have a river cell with mean discharge of at least %g m3/s within %g km\n",
              sum(exposed), nrow(clusters), flood_min_discharge, flood_river_km))
  cat("F: GloFAS months used:", cmc_label(min(as.integer(cov))), "to", cmc_label(max(as.integer(cov))), "\n")
  list(panel = M, clusters = data.frame(cl_key = clusters$cl_key, river_mean_q = river_q, exposed = exposed))
}

floods <- if (length(glofas_files)) tryCatch(build_floods(glofas_files), error = function(e) { message(conditionMessage(e)); NULL }) else {
  message("F: no GloFAS files in ", glofas_dir, "; floods skipped"); NULL }
if (!is.null(floods)) saveRDS(floods, file.path(derived_dir, "glofas_floods.rds"))   # reused by step 16

if (!is.null(floods)) {
  add_windows(floods$panel, "gflood", function(s) s)
  xf <- terms_for("gflood")
  if (all(sapply(c(xf, "gflood_pre"), has))) {
    fh <- fit_and_store("F. Floods added to all shocks (HAZ)", "haz", c(x_main, xf))
    fs <- fit_and_store("F. Floods added to all shocks (stunting, linear probability)", "stunted", c(x_main, xf))
    fit_and_store("F. Floods, placebo before conception (HAZ)", "haz", c(x_main, xf, x_pre, "gflood_pre"))
    # Contribution of floods to the change between rounds (Equation 4)
    contrib <- lapply(list(list(fh, "haz", 1, "HAZ (SD units)"), list(fs, "stunted", 100, "Stunting (points)")), function(z) {
      if (is.null(z[[1]])) return(NULL)
      d <- ch[complete.cases(ch[, c(z[[2]], names(z[[1]]$coef), "wt")]), ]
      r <- d$round == "2023-24"
      dx <- sapply(xf, function(v) wmean(d[[v]][r], d$wt[r]) - wmean(d[[v]][!r], d$wt[!r]))
      est <- lincom(z[[1]], setNames(dx, xf)) * z[[3]]
      data.frame(outcome = z[[4]], contribution = est[["estimate"]], se = est[["se"]],
                 lower = est[["lower"]], upper = est[["upper"]],
                 mde_contribution = (qnorm(0.975) + qnorm(0.8)) * est[["se"]],
                 observed_change = z[[3]] * (wmean(d[[z[[2]]]][r], d$wt[r]) - wmean(d[[z[[2]]]][!r], d$wt[!r])))
    })
    write.csv(do.call(rbind, contrib), file.path(out_dir, "15_flood_contribution.csv"), row.names = FALSE)
    for (v in c(xf, "gflood_pre"))
      summ[[v]] <- data.frame(measure = v, round = names(tapply(ch[[v]], ch$round, mean, na.rm = TRUE)),
                              mean = as.vector(tapply(ch[[v]], ch$round, mean, na.rm = TRUE)),
                              share_any = as.vector(tapply(ch[[v]] > 0, ch$round, mean, na.rm = TRUE)))
  } else message("F: flood exposure covers less than 80% of children in a round; check the GloFAS years (2011-2025 needed)")
}


# ---- G. Conflict measured with ACLED -------------------------------------------------------
build_acled <- function() {
  a <- read.csv(acled_file, stringsAsFactors = FALSE)
  need <- c("event_date", "event_type", "latitude", "longitude", "fatalities", "geo_precision")
  if (length(setdiff(need, names(a)))) stop("G: ACLED file lacks columns: ", paste(setdiff(need, names(a)), collapse = ", "))
  if ("country" %in% names(a)) a <- a[a$country == "Nigeria", ]
  a <- a[a$event_type %in% acled_event_types & a$geo_precision <= acled_max_precision &
         !is.na(a$latitude) & !is.na(a$longitude), ]
  d <- as.Date(a$event_date, format = "%Y-%m-%d")
  if (all(is.na(d))) d <- as.Date(a$event_date, format = "%d %B %Y")
  a$cmc <- cmc_from_date(d)
  a <- a[!is.na(a$cmc), ]
  cat(sprintf("G: %d ACLED events kept (%s to %s)\n", nrow(a), cmc_label(min(a$cmc)), cmc_label(max(a$cmc))))
  near <- lapply(seq_len(nrow(clusters)), function(i) {
    dk <- haversine_km(clusters$lat[i], clusters$lon[i], a$latitude, a$longitude)
    j <- which(dk <= conflict_radius_km)
    if (length(j)) data.frame(cl_key = clusters$cl_key[i], cmc = a$cmc[j], fat = a$fatalities[j]) else NULL
  })
  near <- do.call(rbind, near)
  Mf <- make_panel(near$cl_key, near$cmc, near$fat, clusters$cl_key, cmc_range, fill = 0)
  Me <- make_panel(near$cl_key, near$cmc, rep(1, nrow(near)), clusters$cl_key, cmc_range, fill = 0)
  out_cov <- as.integer(colnames(Mf)) < min(a$cmc) | as.integer(colnames(Mf)) > max(a$cmc)
  Mf[, out_cov] <- NA; Me[, out_cov] <- NA       # months ACLED does not cover
  list(fat = Mf, ev = Me)
}

acled <- if (file.exists(acled_file)) tryCatch(build_acled(), error = function(e) { message(conditionMessage(e)); NULL }) else {
  message("G: no ACLED file in ", dirname(acled_file), "; ACLED conflict skipped"); NULL }

if (!is.null(acled) && any(grepl("^conf_", x_main))) {
  add_windows(acled$fat, "acledf", log1p)
  add_windows(acled$ev,  "aclede", log1p)
  for (m in list(c("acledf", "fatalities"), c("aclede", "events"))) {
    xa <- sub("^conf_", paste0(m[1], "_"), x_main)
    pa <- sub("^conf_", paste0(m[1], "_"), x_pre)
    if (!all(sapply(c(terms_for(m[1]), paste0(m[1], "_pre")), has))) {
      message("G: ACLED ", m[2], " cover less than 80% of children in a round; check the ACLED dates (2011-2025 needed)"); next }
    fit_and_store(paste0("G. ACLED conflict ", m[2], " in place of UCDP (HAZ)"), "haz", xa)
    fit_and_store(paste0("G. ACLED conflict ", m[2], ", placebo before conception (HAZ)"), "haz", c(xa, pa))
    for (v in c(terms_for(m[1]), paste0(m[1], "_pre")))
      summ[[v]] <- data.frame(measure = v, round = names(tapply(ch[[v]], ch$round, mean, na.rm = TRUE)),
                              mean = as.vector(tapply(ch[[v]], ch$round, mean, na.rm = TRUE)),
                              share_any = as.vector(tapply(ch[[v]] > 0, ch$round, mean, na.rm = TRUE)))
  }
}


# ---- H. Severe stunting -------------------------------------------------------------------
ch$severe <- ifelse(is.na(ch$haz), NA, as.numeric(ch$haz < -3))
fit_and_store("H. All shocks (severe stunting, linear probability)", "severe", x_main)
d <- ch[complete.cases(ch[, c("severe", x_main, "wt")]), ]
prev <- data.frame(round = sort(unique(d$round)),
                   severe_pct = sapply(sort(unique(d$round)), function(r) 100 * wmean(d$severe[d$round == r], d$wt[d$round == r])),
                   stunted_pct = sapply(sort(unique(d$round)), function(r) 100 * wmean(d$stunted[d$round == r], d$wt[d$round == r])),
                   n = as.vector(table(d$round)))
write.csv(prev, file.path(out_dir, "15_severe_prevalence.csv"), row.names = FALSE)
cat("\nH. Severe stunting (HAZ below -3) among children in the shock models, weighted:\n"); print(prev, digits = 3, row.names = FALSE)


# ---- Save and refresh the false discovery rate ----------------------------------------------
tab <- do.call(rbind, results)
write.csv(tab, file.path(out_dir, "15_added_models.csv"), row.names = FALSE)
if (length(summ)) write.csv(do.call(rbind, summ), file.path(out_dir, "15_exposure_summary.csv"), row.names = FALSE)
show <- tab[grepl("^(gflood|acledf|aclede)_", tab$term) | grepl("^H\\.", tab$model), ]
cat("\nAdded exposures and severe stunting (HAZ in SD; stunting and severe stunting as proportions):\n")
print(show[, c("model", "term", "estimate", "lower", "upper", "p_value", "n")], digits = 3, row.names = FALSE)
if (file.exists(file.path(out_dir, "15_flood_contribution.csv"))) {
  cat("\nFlood contribution to the change, 2018 to 2023-24:\n")
  print(read.csv(file.path(out_dir, "15_flood_contribution.csv")), digits = 3, row.names = FALSE)
}
step_done("15 done: floods, ACLED and severe stunting saved; rerunning step 14")
source("14_multiple_testing.R")
