# =============================================================================
#  make_sample_data.R: a small simulated dataset for illustration
#
#  The survey microdata cannot be redistributed. This script builds simulated
#  files with the same names and variables, so that readers without the data can
#  run steps 21 and 22 and see what they produce. No real record is used, and the
#  numbers mean nothing about Nigeria.
#
#  How to use it: put it in the folder with the other scripts, set that folder as
#  the working directory, and run source("make_sample_data.R"). It creates the
#  folder sample_project, writes everything there, and touches nothing else.
#  Then run, one at a time (about 1 minute in all):
#     setwd("sample_project")
#     source("21_frame_tests.R")
#     source("22_state_growth.R")
#
#  What is built in: 444 clusters of 12 households in each of 2013, 2018 and
#  2023-24, and a simulated 2021 malaria survey. Northern states hold the same
#  share of households in 2013 and 2018 and a larger share from 2021, as if a new
#  sampling frame had been introduced. Stunting changes little within states.
#  Households are selected for measurement at random.
#  Needs the packages haven, foreign and survey; step 22 also needs metafor.
# =============================================================================

stopifnot(file.exists("00_functions.R"), file.exists("00_settings.R"),
          file.exists("21_frame_tests.R"), file.exists("22_state_growth.R"))
suppressPackageStartupMessages({ library(haven); library(foreign) })
fun <- new.env(); sys.source("00_functions.R", envir = fun)       # state names and zones only
zone_of <- fun$zone_of_state; states <- names(zone_of); north <- grepl("^north", zone_of)
out <- "sample_project"
if (dir.exists(out)) stop("The folder sample_project already exists; delete or rename it first")
dir.create(file.path(out, "data/dhs"), recursive = TRUE); dir.create(file.path(out, "output"))

# ---- Copies of the scripts, with sample_project as the project folder -----------
file.copy(c("00_functions.R", "21_frame_tests.R", "22_state_growth.R"), out)
s <- readLines("00_settings.R", warn = FALSE)
i <- grep("^project_dir <- ", s); stopifnot(length(i) == 1)
s[i] <- sprintf('project_dir <- "%s"', normalizePath(out, winslash = "/"))
writeLines(s, file.path(out, "00_settings.R"))

# ---- What is true in the simulated country ---------------------------------------
set.seed(2024)
zone_code <- c(northcentral = 1, northeast = 2, northwest = 3, southeast = 4, southsouth = 5, southwest = 6)
old   <- runif(37, 0.7, 1.4)                                       # households by state, old frame
new   <- old * ifelse(north, 1.27, 1)                             # and under the new frame
share <- lapply(list("2013" = old, "2018" = old, "2021" = new, "2024" = new), function(x) x / sum(x))
kids  <- list("2013" = ifelse(north, 1.05, 0.60), "2018" = ifelse(north, 1.01, 0.55),
              "2021" = ifelse(north, 0.95, 0.48), "2024" = ifelse(north, 0.90, 0.42))   # under 5 per household
level <- ifelse(north, 0.50, 0.22) + rnorm(37, 0, 0.05)
stunt <- list("2013" = level + 0.01, "2018" = level, "2021" = level, "2024" = level + rnorm(37, 0.005, 0.03))
month <- c("2013" = 1359, "2018" = 1425, "2021" = 1462, "2024" = 1488)                   # first interview month (CMC)

make_survey <- function(yr, phase) {
  d  <- expand.grid(j = 1:6, res = 1:2, s = 1:37); d$cl <- seq_len(nrow(d)); n <- 12
  d$cw <- exp(rnorm(nrow(d), 0, 0.3)); d$cmc <- month[[yr]] + sample(0:3, nrow(d), TRUE)
  hh <- d[rep(d$cl, each = n), ]; hh$no <- rep(seq_len(n), nrow(d))
  hh$w   <- round(1e6 * 37 * share[[yr]][hh$s] * hh$cw)
  hh$sel <- ave(runif(nrow(hh)), hh$cl, FUN = rank) <= n / 3                             # one in three, at random
  many <- function(mean) hh[rep(seq_len(nrow(hh)), rpois(nrow(hh), mean)), ]
  kid <- many(kids[[yr]][hh$s]); kid$age <- sample(0:59, nrow(kid), TRUE)
  kid$st <- runif(nrow(kid)) < pmin(pmax(stunt[[yr]][kid$s] + ifelse(kid$res == 2, 0.04, -0.04), 0.05), 0.9)
  older <- many(0.9); older$age <- sample(60:119, nrow(older), TRUE)
  adult <- rbind(hh, many(2)[, names(hh)]); adult$age <- 12 * sample(15:64, nrow(adult), TRUE)
  yes <- function(p_north, p_south) runif(nrow(kid)) < ifelse(north[kid$s], p_north, p_south)
  state <- function(x) labelled(as.numeric(x), setNames(1:37, states))
  zone  <- function(x) labelled(as.numeric(zone_code[zone_of[x]]), setNames(1:6, names(zone_code)))
  design <- function(x, p) setNames(data.frame(x$cl, x$no, x$w, x$cmc, x$cl, (x$s - 1) * 2 + x$res, x$res),
                                    paste0(p, c("001", "002", "005", "008", "021", "022", "025")))
  year <- function(x) 1900 + (x$cmc - 1) %/% 12
  # Children's recode
  K <- design(kid, "v"); K$v042 <- as.numeric(kid$sel); K$b3 <- kid$cmc - kid$age; K$b5 <- 1; K$b9 <- 0
  K$hw70 <- ifelse(kid$sel, ifelse(kid$st, -260, -120), NA); K$hw71 <- ifelse(kid$sel, K$hw70 + 40, NA)
  K$hw72 <- ifelse(kid$sel, sample(c(-250, 0), nrow(kid), TRUE, c(0.08, 0.92)), NA)
  K$h11  <- 2 * yes(0.15, 0.10); K$h3 <- as.numeric(yes(0.50, 0.85)); K$h51 <- NA_real_
  K$m15  <- ifelse(yes(0.75, 0.25), 11, 21); K$v106 <- ifelse(yes(0.60, 0.08), 0, 2); K$v116 <- ifelse(yes(0.28, 0.22), 31, 12)
  K[[if (yr == "2024") "sstate1" else "sstate"]] <- state(kid$s)
  # Household recode and household member recode
  zv <- if (yr == "2024") "shzone" else "hv024"
  H <- design(hh, "hv"); H$hv007 <- year(hh); H$hv042 <- as.numeric(hh$sel); H$shstate <- state(hh$s); H[[zv]] <- zone(hh$s)
  m <- rbind(kid[, c(names(hh), "age")], older, adult)
  M <- design(m, "hv"); M$hv007 <- year(m); M$hv104 <- sample(1:2, nrow(m), TRUE); M$hv105 <- m$age %/% 12; M[[zv]] <- zone(m$s)
  dir <- file.path(out, "data/dhs", paste0("simulated_", phase)); dir.create(dir)
  write_dta(M, file.path(dir, sprintf("NGPR%sFL.dta", phase)))
  if (yr != "2021") {
    write_dta(K, file.path(dir, sprintf("NGKR%sFL.dta", phase)))
    write_dta(H, file.path(dir, sprintf("NGHR%sFL.dta", phase)))
    write.dbf(data.frame(DHSCLUST = d$cl), file.path(dir, sprintf("NGGE%sFL.dbf", phase)))
  }
  cat(sprintf("%s: %d clusters, %d households, %d children under 5\n", yr, nrow(d), nrow(hh), nrow(kid)))
  x <- K[kid$sel, ]; g <- factor(kid$s[kid$sel], levels = 1:37)
  p <- as.vector(tapply(x$hw70 < -200, g, mean)); k <- as.vector(table(g))
  data.frame(p = p, se = sqrt(pmax(p * (1 - p), 0.05) / k), n = k)
}
make_survey("2013", "6S"); a <- make_survey("2018", "7S"); make_survey("2021", "81"); b <- make_survey("2024", "8S")

# ---- Stand-in for the table that step 11 writes and step 22 reads -----------------
w <- data.frame(state = states, zone = fun$zone_display[zone_of], stunted_2018 = a$p, se_2018 = a$se, stunted_2024 = b$p,
                se_2024 = b$se, change_pp = 100 * (b$p - a$p), row.names = NULL)
w$change_lower <- w$change_pp - 196 * sqrt(a$se^2 + b$se^2); w$change_upper <- w$change_pp + 196 * sqrt(a$se^2 + b$se^2)
write.csv(w, file.path(out, "output/11_state_stunting.csv"), row.names = FALSE)
cat("\nSimulated files are in sample_project. Next: setwd(\"sample_project\"), then steps 21 and 22.\n")
