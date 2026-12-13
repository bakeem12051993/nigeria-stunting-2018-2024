# =============================================================================
#  14_multiple_testing.R: false discovery rate across the shock estimates
#  Specified before running (written analysis plan, 22 November 2026).
#  Benjamini-Hochberg q-values in two families:
#    Primary    the 15 main-model HAZ coefficients (5 shock measures x 3 windows)
#    Secondary  every shock coefficient estimated in steps 07, 13, 15 and 16 (all
#               models, terms and outcomes, placebo and interaction terms included).
#    Added      the step 15 analyses specified on 22 November 2026: the flood and
#               ACLED coefficients, and every coefficient of the severe-stunting
#               model (only when step 15 has run).
#    Acute      the step 16 analyses specified on 23 November 2026: every recent-window and placebo coefficient of the diet
#               and acute-outcome models (only when step 16 has run).
#               Household characteristics entered as main effects (livestock,
#               farmland) and the step 16 background-exposure controls (_bg) are
#               not tested and are left out; a model refit that repeats an
#               estimate already in 07 is counted once.
#  Reads output/08_models.csv, output/13a_food_near_markets.csv and, if present,
#  output/15_added_models.csv and output/16_diet_acute_models.csv.
#  Writes output/14_fdr.csv
# =============================================================================

source("00_settings.R"); source("00_functions.R")
f07 <- file.path(out_dir, "08_models.csv")
f13 <- file.path(out_dir, "13a_food_near_markets.csv")
for (f in c(f07, f13)) if (!file.exists(f)) skip_step(paste0("14: ", basename(f), " not found; run steps 07 and 13 first"))

m07 <- read.csv(f07); m07$step <- "07"
m13 <- read.csv(f13); m13$step <- "13"
cols <- c("step", "model", "term", "estimate", "se", "lower", "upper", "p_value", "n", "clusters")
all <- rbind(m07[, cols], m13[, cols])
f15 <- file.path(out_dir, "15_added_models.csv")
if (file.exists(f15)) { m15 <- read.csv(f15); m15$step <- "15"; all <- rbind(all, m15[, cols]) }
f16 <- file.path(out_dir, "16_diet_acute_models.csv")
if (file.exists(f16)) { m16 <- read.csv(f16); m16$step <- "16"; all <- rbind(all, m16[, cols]) }

shock <- "^(conf|conf10|conf50|food|heat|temp|dry|wet|hotdry|gflood|acledf|aclede)_"
all <- all[grepl(shock, all$term) & !grepl("_bg$", all$term), ]   # _bg: step 16 controls
# The same estimate from a refit in step 13 is the same test: count it once
key <- paste(signif(all$estimate, 10), signif(all$se, 10))
all <- all[!duplicated(key), ]

primary <- all$step == "07" & all$model == "B. All shocks (HAZ)" &
           grepl("^(conf|food|heat|dry|wet)_(preg|y1|y2)$", all$term)
if (sum(primary) != 15) warning("14: expected 15 main-model coefficients, found ", sum(primary))

all$q_primary   <- NA
all$q_primary[primary] <- p.adjust(all$p_value[primary], method = "BH")
all$q_secondary <- p.adjust(all$p_value, method = "BH")
all$in_primary  <- primary
added <- all$step == "15" & (grepl("^(gflood|acledf|aclede)_", all$term) | grepl("^H\\.", all$model))
all$q_added <- NA
if (any(added)) all$q_added[added] <- p.adjust(all$p_value[added], method = "BH")
acute <- all$step == "16"
all$q_acute <- NA
if (any(acute)) all$q_acute[acute] <- p.adjust(all$p_value[acute], method = "BH")
write.csv(all, file.path(out_dir, "14_fdr.csv"), row.names = FALSE)

cat("\nPrimary family (main model, HAZ):", sum(primary), "coefficients;",
    sum(all$p_value[primary] < 0.05), "with p < 0.05;",
    sum(all$q_primary[primary] < 0.05, na.rm = TRUE), "with q < 0.05\n")
print(all[primary, c("term", "estimate", "p_value", "q_primary")], digits = 3, row.names = FALSE)

cat("\nSecondary family (every shock coefficient in steps 07, 13, 15 and 16):", nrow(all), "coefficients;",
    sum(all$p_value < 0.05), "with p < 0.05;", sum(all$q_secondary < 0.05), "with q < 0.05\n")
sig <- all[all$p_value < 0.05, c("model", "term", "estimate", "p_value", "q_secondary")]
print(sig[order(sig$p_value), ], digits = 3, row.names = FALSE)

if (any(added)) {
  cat("\nAdded family (step 15: floods, ACLED, severe stunting):", sum(added), "coefficients;",
      sum(all$p_value[added] < 0.05), "with p < 0.05;", sum(all$q_added[added] < 0.05), "with q < 0.05\n")
  print(all[added, c("model", "term", "estimate", "p_value", "q_added", "q_secondary")], digits = 3, row.names = FALSE)
}

if (any(acute)) {
  cat("\nAcute family (step 16: diet and acute outcomes):", sum(acute), "coefficients;",
      sum(all$p_value[acute] < 0.05), "with p < 0.05;", sum(all$q_acute[acute] < 0.05), "with q < 0.05\n")
  sa <- all[acute & all$p_value < 0.05, c("model", "term", "estimate", "p_value", "q_acute", "q_secondary")]
  if (nrow(sa)) print(sa[order(sa$p_value), ], digits = 3, row.names = FALSE)
}

step_done("14 done: false discovery rate saved")
