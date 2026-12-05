#!/usr/bin/env Rscript
# =============================================================================
# gamma_extrapolation_audit_v3.R
# -----------------------------------------------------------------------------
# Written against the ACTUAL diagnostics objects, confirmed by structure probe:
#
#   diagnostics/gamma.rds        540,540 x 13
#     habitat, n_samples, pooled_reads, q0, q1, q2, n_plants,
#     is_point_estimate, iter, family, singletons_removed, input, rule
#     -> q0 is OBSERVED pooled Hill richness. Pre-extrapolation in the sense
#        that it is a straight count of what is in the matrix.
#
#   diagnostics/gamma_asymp.rds  2,597,712 x 12
#     habitat, q, method, value, se, n_plants, is_point_estimate, iter,
#     family, singletons_removed, input, rule
#     -> value at q == 0 is the Chao-extrapolated estimate reported in Section 6.
#
#   diagnostics/alpha.rds        6,464,076 x 16
#     sample_id, Individual_ID, habitat, site, elevation, q0, q1, q2,
#     read_depth, n_plants, is_point_estimate, iter, family,
#     singletons_removed, input, rule
#     -> read_depth confirms whether per-plant effort really was equalised.
#
# THE QUESTION
# Section 6 reports that per-root lab pooling beats full indexing on ASYMPTOTIC
# gamma. If that ordering does not hold on OBSERVED richness, the result is
# produced by the Chao1 extrapolation step rather than by biology.
#
# RUN ON ASTBURY:
#   cd ~/data/glennsdata/Metabarcoding-replication
#   Rscript Scripts/gamma_extrapolation_audit_v3.R 2>&1 | tee gamma_audit_v3.log
#
# Loads three data frames, no phyloseq, no chunk files. A few minutes.
# =============================================================================

options(stringsAsFactors = FALSE, width = 200, scipen = 6)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(tibble) })

MC   <- "Processed_data/MonteCarlo_evenLibs_v3"
DIAG <- file.path(MC, "diagnostics")
OUT  <- file.path(MC, "summaries", "tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

hr <- function(x) cat("\n", strrep("=", 90), "\n== ", x, "\n", strrep("=", 90), "\n", sep = "")

RULE_ORDER <- c("a","b","a1","b1","c","c2","d",
                "pool_1r_2p","pool_1r_3p","pool_1r_4p","pool_2r_2p","pool_2r_3p",
                "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p")
NICE <- c(a="1 root x 1 PCR", b="1 root x 2 PCRs (both-PCR filter)",
          a1="2 roots x 1 PCR each", b1="2 roots x 1 PCR each (both-root filter)",
          c="2 roots x 4 PCRs (>=2/4 filter)", c2="2 roots x 4 PCRs (>=2/8 filter)",
          d="2 roots x 4 PCRs, FULLY INDEXED",
          pool_1r_2p="1 root x 2 PCRs, pooled per plant",
          pool_1r_3p="1 root x 3 PCRs, pooled per plant",
          pool_1r_4p="1 root x 4 PCRs, pooled per plant",
          pool_2r_2p="2 roots x 2 PCRs, pooled per plant",
          pool_2r_3p="2 roots x 3 PCRs, pooled per plant",
          lpr_2r_2p="2 roots x 2 PCRs, pooled per root",
          lpr_2r_3p="2 roots x 3 PCRs, pooled per root",
          lpr_2r_4p="2 roots x 4 PCRs, pooled per root")

need <- file.path(DIAG, c("gamma.rds", "gamma_asymp.rds"))
miss <- need[!file.exists(need)]
if (length(miss)) stop("missing: ", paste(miss, collapse = ", "))

# =============================================================================
hr("1. OBSERVED gamma  (diagnostics/gamma.rds, column q0)")

g <- readRDS(file.path(DIAG, "gamma.rds"))
cat("rows:", nrow(g), "\n")
cat("n_plants levels:", paste(sort(unique(g$n_plants)), collapse = ", "), "\n")
cat("singletons_removed levels:", paste(sort(unique(g$singletons_removed)), collapse = ", "), "\n")
cat("is_point_estimate:", paste(names(table(g$is_point_estimate)), table(g$is_point_estimate),
                                collapse = "  "), "\n")
cat("inputs:", paste(sort(unique(g$input)), collapse = ", "), "\n")
cat("habitats:", paste(sort(unique(g$habitat)), collapse = ", "), "\n\n")

gobs <- g %>% filter(n_plants == 5, singletons_removed == FALSE, !is_point_estimate)

# pooled richness across habitats within an iteration, then median over iters/inputs
obs <- gobs %>%
  group_by(rule, input, iter) %>%
  summarise(q0_sum = sum(q0), q0_mean = mean(q0),
            reads  = sum(pooled_reads), nsamp = sum(n_samples), .groups = "drop") %>%
  group_by(rule) %>%
  summarise(obs_q0_sum  = median(q0_sum),
            obs_q0_mean = median(q0_mean),
            reads_med   = median(reads),
            n_iter      = n(), .groups = "drop")

obs_pt <- g %>% filter(n_plants == 5, singletons_removed == FALSE, is_point_estimate) %>%
  group_by(rule, input) %>% summarise(q0_sum = sum(q0), .groups = "drop") %>%
  group_by(rule) %>% summarise(obs_q0_point = median(q0_sum), .groups = "drop")

rm(g, gobs); invisible(gc())
print(as.data.frame(obs %>% arrange(desc(obs_q0_sum))), digits = 6)

# =============================================================================
hr("2. ASYMPTOTIC gamma  (diagnostics/gamma_asymp.rds, q == 0)")

ga <- readRDS(file.path(DIAG, "gamma_asymp.rds"))
cat("rows:", nrow(ga), "\n")
cat("method levels:", paste(sort(unique(ga$method)), collapse = ", "), "\n")
cat("q levels:", paste(sort(unique(ga$q)), collapse = ", "), "\n\n")

METH <- if ("Asymptotic" %in% ga$method) "Asymptotic" else sort(unique(ga$method))[1]
cat("using method = ", METH, "\n", sep = "")

gasy <- ga %>% filter(q == 0, method == METH, n_plants == 5,
                      singletons_removed == FALSE, !is_point_estimate)

asy <- gasy %>%
  group_by(rule, input, iter) %>%
  summarise(as_sum = sum(value, na.rm = TRUE), .groups = "drop") %>%
  group_by(rule) %>%
  summarise(asym_q0_sum = median(as_sum), .groups = "drop")

asy_pt <- ga %>% filter(q == 0, method == METH, n_plants == 5,
                        singletons_removed == FALSE, is_point_estimate) %>%
  group_by(rule, input) %>% summarise(as_sum = sum(value, na.rm = TRUE), .groups = "drop") %>%
  group_by(rule) %>% summarise(asym_q0_point = median(as_sum), .groups = "drop")

# If an Empirical/Observed method exists in this object, keep it as a cross-check
emp <- NULL
alt <- setdiff(unique(ga$method), METH)
if (length(alt)) {
  emp <- ga %>% filter(q == 0, method == alt[1], n_plants == 5,
                       singletons_removed == FALSE, !is_point_estimate) %>%
    group_by(rule, input, iter) %>% summarise(e = sum(value, na.rm = TRUE), .groups = "drop") %>%
    group_by(rule) %>% summarise(emp_q0 = median(e), .groups = "drop")
  cat("cross-check method available: ", alt[1], "\n", sep = "")
}
rm(ga, gasy); invisible(gc())

# =============================================================================
hr("3. SIDE BY SIDE")

tab <- obs %>%
  left_join(asy, by = "rule") %>%
  left_join(obs_pt, by = "rule") %>%
  left_join(asy_pt, by = "rule")
if (!is.null(emp)) tab <- tab %>% left_join(emp, by = "rule")

tab <- tab %>%
  mutate(inflation   = round(asym_q0_sum / obs_q0_sum, 3),
         added_otus  = round(asym_q0_sum - obs_q0_sum, 0),
         rank_obs    = rank(-obs_q0_sum,  ties.method = "min"),
         rank_asym   = rank(-asym_q0_sum, ties.method = "min"),
         rank_shift  = rank_obs - rank_asym,
         design      = unname(NICE[rule])) %>%
  arrange(desc(asym_q0_sum))

print(as.data.frame(tab %>% select(design, rule, obs_q0_sum, asym_q0_sum, inflation,
                                   added_otus, rank_obs, rank_asym, rank_shift,
                                   reads_med)), digits = 6)

write.csv(tab, file.path(OUT, "06b_gamma_extrapolation_audit.csv"), row.names = FALSE)
cat("\n-> ", file.path(OUT, "06b_gamma_extrapolation_audit.csv"), "\n", sep = "")

# =============================================================================
hr("4. PER-PLANT SEQUENCING EFFORT  (alpha.rds read_depth)")

if (file.exists(file.path(DIAG, "alpha.rds"))) {
  a <- readRDS(file.path(DIAG, "alpha.rds"))
  ad <- a %>% filter(n_plants == 5, singletons_removed == FALSE, !is_point_estimate) %>%
    group_by(rule) %>%
    summarise(depth_med   = median(read_depth, na.rm = TRUE),
              depth_q25   = quantile(read_depth, .25, na.rm = TRUE),
              depth_q75   = quantile(read_depth, .75, na.rm = TRUE),
              alpha_q0    = median(q0, na.rm = TRUE), .groups = "drop") %>%
    mutate(design = unname(NICE[rule])) %>% arrange(desc(alpha_q0))
  print(as.data.frame(ad %>% select(design, rule, depth_med, depth_q25, depth_q75, alpha_q0)),
        digits = 7)
  write.csv(ad, file.path(OUT, "06c_alpha_depth_by_rule.csv"), row.names = FALSE)
  rm(a); invisible(gc())
  cat("\nIf depth_med is comparable across rules, per-plant effort really was\n")
  cat("equalised and any gamma difference is not a depth artefact.\n")
} else cat("alpha.rds not found; skipping.\n")

# =============================================================================
hr("VERDICT")

top_obs  <- tab$rule[which.max(tab$obs_q0_sum)]
top_asym <- tab$rule[which.max(tab$asym_q0_sum)]
d_obs    <- tab$rank_obs [tab$rule == "d"]
d_asym   <- tab$rank_asym[tab$rule == "d"]

cat("best on OBSERVED   gamma : ", top_obs,  " (", NICE[top_obs],  ")\n", sep = "")
cat("best on ASYMPTOTIC gamma : ", top_asym, " (", NICE[top_asym], ")\n\n", sep = "")
cat("fully indexed design ranks ", d_obs, " of 15 observed, ", d_asym, " of 15 asymptotic\n\n", sep = "")

if (d_obs < d_asym) {
  cat("*** Full indexing ranks HIGHER on observed richness than on asymptotic.\n")
  cat("*** The extrapolation step is demoting it. Section 6's ordering is an\n")
  cat("*** artefact of Chao1 extrapolation, not a biological result.\n")
} else if (d_obs > d_asym) {
  cat("Full indexing ranks LOWER on observed than asymptotic -- extrapolation\n")
  cat("favours it, and the pooled advantage in Section 6 is understated.\n")
} else {
  cat("Full indexing holds the same rank on both. The ordering is not being\n")
  cat("driven by extrapolation; the read-efficiency explanation survives.\n")
}

cat("\nInflation factor (asymptotic / observed), highest first --\n")
cat("a systematically higher value for the pooled designs means extrapolation\n")
cat("is contributing more of their richness:\n\n")
print(as.data.frame(tab %>% select(design, obs_q0_sum, asym_q0_sum, inflation, added_otus) %>%
                      arrange(desc(inflation))), digits = 6)

cat("\nRank shifts (positive = design gains position from extrapolation):\n\n")
print(as.data.frame(tab %>% select(design, rank_obs, rank_asym, rank_shift) %>%
                      arrange(rank_shift)), digits = 3)

cat("\nDone.\n")
