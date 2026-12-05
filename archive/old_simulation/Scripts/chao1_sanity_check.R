#!/usr/bin/env Rscript
# =============================================================================
# chao1_sanity_check.R
#
# Sanity-check Option A: per-library Chao1 extrapolation.
#
# Computes, for every PCR in fullps_nopool:
#   - native depth
#   - observed richness (S_obs)
#   - singletons (f1) and doubletons (f2)
#   - Chao1 estimate of asymptotic richness
#   - chao1_gap = Chao1 - S_obs  (= "new OTUs you'd find with infinite reads")
#
# Then asks the key question:
#
#   How does chao1_gap COMPARE to the v2 canonical-curve prediction?
#
# If Chao1 says most PCRs have only ~5-20 unobserved OTUs, while the v2
# canonical curve says ~150 new OTUs would appear, then per-library Chao1
# is the more honest signal and Option A is the right call.
#
# Also reports the per-library Chao1 stratified by depth bin -- if the
# pattern is "high-depth PCRs already saturated, low-depth PCRs have rare
# tail left" that's exactly the biology we want the simulation to follow.
#
# Expected runtime: ~5 seconds
#
# USAGE (from repo root):
#   Rscript Scripts/chao1_sanity_check.R
# =============================================================================

suppressPackageStartupMessages({ library(phyloseq); library(dplyr) })

ps <- readRDS("Processed_data/fullps_nopool.rds")
sd <- as(sample_data(ps), "data.frame")
is_root <- !is.na(sd$root_rep_num)
X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
X <- X[is_root, ]
sd <- sd[is_root, ]

# Compute Chao1 per PCR
chao1_table <- t(apply(X, 1, function(counts) {
  D     <- as.integer(sum(counts))
  S_obs <- as.integer(sum(counts > 0))
  f1    <- as.integer(sum(counts == 1))
  f2    <- as.integer(sum(counts == 2))
  chao1 <- if (f2 > 0) {
    S_obs + f1^2 / (2 * f2)
  } else if (f1 > 0) {
    S_obs + f1 * (f1 - 1) / 2
  } else {
    S_obs
  }
  chao1_var <- if (f2 > 0) {
    f2 * ( (1/2)*(f1/f2)^2 + (f1/f2)^3 + (1/4)*(f1/f2)^4 )
  } else {
    NA
  }
  chao1_se <- if (is.na(chao1_var)) NA else sqrt(chao1_var)
  c(depth = D, S_obs = S_obs, f1 = f1, f2 = f2,
    chao1 = chao1, chao1_se = chao1_se,
    chao1_gap = chao1 - S_obs,
    saturation_pct = 100 * S_obs / chao1)
}))
chao1_df <- as.data.frame(chao1_table)

cat("================================================================\n")
cat("  Per-PCR Chao1 sanity check\n")
cat("================================================================\n\n")

cat(sprintf("Total PCRs: %d\n\n", nrow(chao1_df)))

cat("=== Depth distribution ===\n")
print(summary(chao1_df$depth))

cat("\n=== Observed richness distribution ===\n")
print(summary(chao1_df$S_obs))

cat("\n=== Chao1 gap (predicted new OTUs at infinite sequencing) ===\n")
print(summary(chao1_df$chao1_gap))

cat("\n=== Saturation % distribution ===\n")
print(summary(chao1_df$saturation_pct))

cat("\n=== Stratified by depth bin (median values) ===\n")
chao1_df$depth_bin <- cut(chao1_df$depth,
                          breaks = c(0, 5e3, 1e4, 2e4, 5e4, 1e5, Inf),
                          labels = c("<5k", "5-10k", "10-20k", "20-50k",
                                     "50-100k", ">100k"))
bins <- chao1_df %>%
  group_by(depth_bin) %>%
  summarize(n_pcrs       = n(),
            med_depth    = as.integer(median(depth)),
            med_S_obs    = as.integer(median(S_obs)),
            med_f1       = as.integer(median(f1)),
            med_f2       = as.integer(median(f2)),
            med_chao1    = as.integer(median(chao1)),
            med_gap      = as.integer(median(chao1_gap)),
            med_satpct   = round(median(saturation_pct), 1),
            .groups = "drop")
print(bins)

cat("\n=== TOP 10 PCRs by depth (matching the v2 canonical-curve set) ===\n")
top10 <- chao1_df %>% arrange(desc(depth)) %>% slice_head(n = 10)
print(top10[, c("depth", "S_obs", "f1", "f2", "chao1", "chao1_gap",
                "saturation_pct")])

cat("\n=== KEY COMPARISON: v2 canonical curve vs Chao1 reality ===\n\n")
cat("v2 canonical curve said: at depth ~120k, mean richness ~213.8 with SD 292\n")
cat("                         which implied ~150 new OTUs per library extrapolation\n\n")
cat("Per-library Chao1 says (across all PCRs):\n")
cat(sprintf("  median chao1_gap (new OTUs at infinite reads): %.0f\n",
            median(chao1_df$chao1_gap)))
cat(sprintf("  mean chao1_gap: %.0f\n", mean(chao1_df$chao1_gap)))
cat(sprintf("  IQR: [%.0f, %.0f]\n",
            quantile(chao1_df$chao1_gap, 0.25),
            quantile(chao1_df$chao1_gap, 0.75)))
cat(sprintf("  max: %.0f\n", max(chao1_df$chao1_gap)))

cat("\nFraction of PCRs with chao1_gap < 20 OTUs:  ")
cat(sprintf("%.0f%%\n", 100 * mean(chao1_df$chao1_gap < 20)))
cat("Fraction of PCRs with chao1_gap < 50 OTUs:  ")
cat(sprintf("%.0f%%\n", 100 * mean(chao1_df$chao1_gap < 50)))
cat("Fraction of PCRs with chao1_gap > 150 OTUs (canonical curve regime): ")
cat(sprintf("%.0f%%\n", 100 * mean(chao1_df$chao1_gap > 150)))

cat("\n=== Done. If chao1_gap is mostly <50 OTUs per PCR while the v2 curve\n")
cat("    predicted ~150, that confirms Option A would be much less\n")
cat("    extrapolation-heavy than v2 -- closer to truthful biology.\n")
