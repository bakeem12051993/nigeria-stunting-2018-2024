# =============================================================================
#  17_summary_figure.R: summary figure, where the rise in stunting came from
#  One axis, percentage points of stunting, 95% confidence intervals:
#    the rise          change in stunting, 2018 to 2023-24 (step 02)
#    where children    Kitagawa by zone: composition and within zones (step 02)
#    live
#    survey design     the rise with both rounds on the 2018 household
#                      distribution across states (step 02)
#    shocks            contribution of each shock in the first 1,000 days to the
#                      change (Equation 4; step 13, floods from step 15)
#  The groups are separate analyses, not parts of one sum, so they are drawn as
#  estimates with intervals, not as a waterfall.
#  Reads output/04_shift_share.csv, 04b_frame_constant.csv,
#  13c_contribution_bounds.csv and, if present, 15_flood_contribution.csv.
#  Writes output/figures/fig8_summary.png (600 dpi, 174 mm wide), then reruns
#  step 12 so that Figure3.png joins the submission figures.
# =============================================================================

source("00_settings.R"); source("00_functions.R")
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) {
  p <- file.path(out_dir, f)
  if (!file.exists(p)) skip_step(paste0("17: ", f, " not found; run steps 02 and 13 first"))
  read.csv(p)
}
ss <- rd("04_shift_share.csv")
fc <- rd("04b_frame_constant.csv")
cb <- rd("13c_contribution_bounds.csv")
ff <- file.path(out_dir, "15_flood_contribution.csv")
fl <- if (file.exists(ff)) read.csv(ff) else NULL

pick <- function(d, a, t) unlist(100 * d[d$analysis == a & d$term == t, c("estimate", "lower", "upper")][1, ])
shock <- function(dom) {                     # already in percentage points
  r <- cb[grepl("^Stunting", cb$outcome) & cb$domain == dom, ]
  c(estimate = r$contribution, lower = r$lower, upper = r$upper)
}

items <- list(
  list(head = "The rise"),
  list(lab = "Change in stunting, 2018 to 2023-24", v = pick(ss, "Stunting, by zone", "total"), grp = "rise"),
  list(head = "Where children live (Kitagawa, by zone)"),
  list(lab = "More children in high-stunting zones", v = pick(ss, "Stunting, by zone", "composition"), grp = "place"),
  list(lab = "Change within zones", v = pick(ss, "Stunting, by zone", "within"), grp = "place"),
  list(head = "Survey design"),
  list(lab = "Rise with the 2018 household distribution", v = pick(fc, "stunted: both rounds on the 2018 household distribution", "rise"), grp = "design"),
  list(head = "Shocks in the first 1,000 days (contribution)"),
  list(lab = "Conflict", v = shock("conflict"), grp = "shock"),
  list(lab = "Food inflation", v = shock("food"), grp = "shock"),
  list(lab = "Climate (heat, drought, very wet months)", v = shock("climate"), grp = "shock"))
if (!is.null(fl)) {
  r <- fl[grepl("^Stunting", fl$outcome), ]
  items <- c(items, list(list(lab = "River floods", v = c(estimate = r$contribution, lower = r$lower, upper = r$upper), grp = "shock")))
}
items <- c(items, list(list(lab = "Conflict, food inflation, and climate together", v = shock("All shocks"), grp = "shock")))

# ---- Style (as in 10_figures.R) ------------------------------------------------------------
col_a <- "#2a78d6"; col_b <- "#eb6834"; col_c <- "#1baf7a"
ink <- "#0b0b0b"; ink2 <- "#52514e"; grid_col <- "#e1e0d9"; axis_col <- "#c3c2b7"
grp_col <- c(rise = ink, place = col_a, design = col_c, shock = col_b)
width_in <- 174 / 25.4
fmt <- function(v) {
  d <- if (max(abs(v[c("lower", "upper")])) < 1) 2 else 1
  f <- function(x) formatC(x, format = "f", digits = d)
  paste0(ifelse(v[["estimate"]] >= 0, "+", ""), f(v[["estimate"]]), " (", f(v[["lower"]]), " to ", f(v[["upper"]]), ")")
}

# ---- Draw -------------------------------------------------------------------------------
n <- length(items)
y <- rev(seq_len(n))
is_head <- vapply(items, function(it) !is.null(it$head), TRUE)
vals <- do.call(rbind, lapply(items[!is_head], `[[`, "v"))
xl <- range(c(vals, 0)); xl <- c(floor(xl[1] - 0.5), ceiling(xl[2] + 0.5))
rise <- items[[2]]$v[["estimate"]]

png(file.path(fig_dir, "fig8_summary.png"), width = width_in, height = 3.9, units = "in",
    res = 600, bg = "white", type = "cairo")
par(family = "sans", col.axis = ink2, col.lab = ink, fg = axis_col, cex = 0.8,
    mgp = c(2, 0.45, 0), tcl = -0.25, las = 1, cex.axis = 0.85, mai = c(0.55, 2.75, 0.35, 1.45))
plot(NA, xlim = xl, ylim = c(0.5, n + 0.6), axes = FALSE, xlab = "", ylab = "", yaxs = "i")
abline(v = seq(xl[1], xl[2], 1), col = grid_col, lwd = 0.6)
abline(v = 0, col = axis_col, lwd = 1)
abline(v = rise, col = ink2, lwd = 0.9, lty = 2)
text(rise, n + 0.45, "Observed rise", cex = 0.72, col = ink2, adj = c(0.5, 0), xpd = NA)
upi <- diff(par("usr")[1:2]) / par("pin")[1]           # user units per inch
x_lab <- par("usr")[1] - 2.68 * upi
x_val <- par("usr")[2] + 0.08 * upi
k <- 0
for (i in seq_len(n)) {
  it <- items[[i]]
  if (!is.null(it$head)) {
    text(x_lab, y[i], it$head, adj = c(0, 0.5), font = 2, cex = 0.82, col = ink, xpd = NA)
    next
  }
  cl <- grp_col[[it$grp]]
  # Interval with end caps drawn over the dot, so intervals narrower than the
  # dot (shift between zones, conflict, floods) still show
  segments(it$v[["lower"]], y[i], it$v[["upper"]], y[i], col = cl, lwd = 1.4, lend = 1)
  points(it$v[["estimate"]], y[i], pch = 21, bg = cl, col = "white", cex = 1.1, lwd = 0.8)
  segments(c(it$v[["lower"]], it$v[["upper"]]), y[i] - 0.3, c(it$v[["lower"]], it$v[["upper"]]), y[i] + 0.3,
           col = cl, lwd = 1.4, lend = 1)
  text(x_lab + 0.12 * upi, y[i], it$lab, adj = c(0, 0.5), cex = 0.8, col = ink, xpd = NA)
  text(x_val, y[i], fmt(it$v), adj = c(0, 0.5), cex = 0.78, col = ink, xpd = NA)
}
text(x_val, n + 0.45, "Points (95% CI)", adj = c(0, 0), cex = 0.72, col = ink2, xpd = NA)
axis(1, at = seq(xl[1], xl[2], if (diff(xl) > 8) 2 else 1), col = axis_col)
mtext("Percentage points of stunting", side = 1, line = 1.7, cex = 0.68, col = ink)
dev.off()

cat("Summary figure values (percentage points):\n")
print(data.frame(row = vapply(items[!is_head], `[[`, "", "lab"), round(vals, 2), row.names = NULL), row.names = FALSE)
step_done("17 done: output/figures/fig8_summary.png; rerunning step 12")
source("12_submission_figures.R")
