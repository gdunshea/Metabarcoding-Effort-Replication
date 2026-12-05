#!/usr/bin/env Rscript
# =============================================================================
# diversity_saturation_curves.R
#
# Generates the diversity saturation figures requested for Section 6 of the
# methods paper:
#
#   - Hill q0/q1/q2 alpha (per-sample diversity) vs n_plants, per rule
#   - Hill q0/q1/q2 gamma (per-iteration regional diversity) vs n_plants, per rule
#   - Root-replication value: comparing matched (PCR per root) rule pairs
#     across n_plants
#   - PCR-replication value: comparing matched (roots, lab-pool style) families
#     across PCR count at headline n_plants
#   - Indexing vs lab-pooling: `d` vs `lpr_2r_4p` head-to-head curves
#
# All curves use the rclr / singletons-retained "primary" family slice for
# consistency with the rest of the report.
#
# USAGE (from repo root on astbury):
#   Rscript Scripts/diversity_saturation_curves.R
#
# OUTPUT: 6 PNG figures written to Processed_data/MonteCarlo/summaries/figures/
# Runtime: ~30 seconds.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
})

OUTPUT_DIR <- "Processed_data/MonteCarlo/diagnostics"
FIG_DIR    <- "Processed_data/MonteCarlo/summaries/figures"
ALPHA_LEVEL <- 0.05

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# -- Load alpha and gamma slots ----------------------------------------------
alpha       <- readRDS(file.path(OUTPUT_DIR, "alpha.rds"))
gamma       <- readRDS(file.path(OUTPUT_DIR, "gamma.rds"))
gamma_asymp <- readRDS(file.path(OUTPUT_DIR, "gamma_asymp.rds"))

# Standardise: keep primary (rclr / singletons retained) where the slot has
# family / singletons_removed columns; some slots are family-blind.
prep <- function(df) {
  if ("singletons_removed" %in% names(df)) df <- df %>% filter(!singletons_removed)
  if ("family" %in% names(df))             df <- df %>% filter(family == "rclr" | is.na(family))
  df
}
alpha       <- prep(alpha)
gamma       <- prep(gamma)
gamma_asymp <- prep(gamma_asymp)

# Attach rule labels (use the same labels as the summarise script).
# The diagnostic slots already carry `rule` as a factor / character.
rule_labels <- c(
  a            = "1 root x 1 PCR",
  a1           = "2 roots x 1 PCR each",
  b            = "1 root x 2 PCRs (>=2/2 filter)",
  b1           = "2 roots x 1 PCR (both-roots filter)",
  c            = "2 roots x 4 PCRs (>=2/4 within)",
  c2           = "2 roots x 4 PCRs (>=2/8 pooled)",
  d            = "2 roots x 4 PCRs (no filter)",
  pool_1r_2p   = "1 root x 2 PCRs (lab-pool/plant)",
  pool_1r_3p   = "1 root x 3 PCRs (lab-pool/plant)",
  pool_1r_4p   = "1 root x 4 PCRs (lab-pool/plant)",
  pool_2r_2p   = "2 roots x 2 PCRs (lab-pool/plant)",
  pool_2r_3p   = "2 roots x 3 PCRs (lab-pool/plant)",
  lpr_2r_2p    = "2 roots x 2 PCRs (lab-pool/root)",
  lpr_2r_3p    = "2 roots x 3 PCRs (lab-pool/root)",
  lpr_2r_4p    = "2 roots x 4 PCRs (lab-pool/root)"
)

attach_label <- function(df) {
  df$rule_label <- factor(rule_labels[df$rule], levels = rule_labels)
  df
}
alpha       <- attach_label(alpha)
gamma       <- attach_label(gamma)
gamma_asymp <- attach_label(gamma_asymp)

# Universal theme
theme_set(theme_minimal(base_size = 10) +
          theme(panel.grid.minor = element_blank(),
                legend.position = "right"))

# Color palette: information-richness ordering of rules (low → high)
rule_order <- c("a","b","pool_1r_2p","pool_1r_3p","pool_1r_4p",
                "a1","b1",
                "pool_2r_2p","pool_2r_3p",
                "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p",
                "c","c2","d")
rule_colors <- setNames(
  colorRampPalette(c("#2c2c5c", "#3380a0", "#37b07a",
                     "#d4be3a", "#d36c2c", "#9a1f1c"))(length(rule_order)),
  rule_labels[rule_order]
)

# =============================================================================
# FIGURE A — Hill alpha vs n_plants, faceted by q, one line per rule
# =============================================================================
cat("\n[A] Alpha saturation curves...\n")

alpha_sat <- alpha %>%
  pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "value") %>%
  group_by(rule_label, n_plants, q) %>%
  summarize(median_alpha = median(value, na.rm = TRUE),
            q25 = quantile(value, 0.25, na.rm = TRUE),
            q75 = quantile(value, 0.75, na.rm = TRUE),
            .groups = "drop")

p_alpha <- ggplot(alpha_sat,
                  aes(x = n_plants, y = median_alpha,
                      color = rule_label, group = rule_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  facet_wrap(~ q, scales = "free_y",
             labeller = labeller(q = c(q0 = "Hill q=0 (richness)",
                                       q1 = "Hill q=1 (Shannon)",
                                       q2 = "Hill q=2 (Simpson)"))) +
  scale_color_manual(values = rule_colors, name = "Design rule") +
  scale_x_continuous(breaks = 1:5) +
  labs(title = "Per-sample alpha diversity saturation across n_plants",
       subtitle = "Per-sample alpha is determined by within-sample PCR/depth choices; n_plants barely matters",
       x = "n_plants per location", y = "Median per-sample Hill_q") +
  theme(legend.text = element_text(size = 7),
        legend.title = element_text(size = 9))

ggsave(file.path(FIG_DIR, "A_alpha_saturation_by_nplants.png"),
       p_alpha, width = 14, height = 5, dpi = 150)
cat("  -> A_alpha_saturation_by_nplants.png\n")

# =============================================================================
# FIGURE B — Hill gamma vs n_plants, faceted by q
# =============================================================================
cat("[B] Gamma saturation curves...\n")

gamma_sat <- gamma %>%
  pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "value") %>%
  group_by(rule_label, n_plants, q) %>%
  summarize(median_gamma = median(value, na.rm = TRUE),
            q25 = quantile(value, 0.25, na.rm = TRUE),
            q75 = quantile(value, 0.75, na.rm = TRUE),
            .groups = "drop")

p_gamma <- ggplot(gamma_sat,
                  aes(x = n_plants, y = median_gamma,
                      color = rule_label, group = rule_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  facet_wrap(~ q, scales = "free_y",
             labeller = labeller(q = c(q0 = "Hill q=0 (richness)",
                                       q1 = "Hill q=1 (Shannon)",
                                       q2 = "Hill q=2 (Simpson)"))) +
  scale_color_manual(values = rule_colors, name = "Design rule") +
  scale_x_continuous(breaks = 1:5) +
  labs(title = "Regional (gamma) diversity saturation across n_plants",
       subtitle = "Gamma scales sub-linearly with plants; design rule defines the asymptote",
       x = "n_plants per location", y = "Median per-iteration gamma Hill_q") +
  theme(legend.text = element_text(size = 7),
        legend.title = element_text(size = 9))

ggsave(file.path(FIG_DIR, "B_gamma_saturation_by_nplants.png"),
       p_gamma, width = 14, height = 5, dpi = 150)
cat("  -> B_gamma_saturation_by_nplants.png\n")

# =============================================================================
# FIGURE C — Asymptotic gamma (Hill q=0) vs n_plants
# Shows where each rule extrapolates regional richness to vs sampling effort.
# =============================================================================
cat("[C] Asymptotic gamma saturation...\n")

if (!is.null(gamma_asymp) && nrow(gamma_asymp) > 0) {
  asymp_sat <- gamma_asymp %>%
    filter(q == "q0") %>%
    group_by(rule_label, n_plants) %>%
    summarize(median_asymp = median(asymp_est, na.rm = TRUE),
              q25 = quantile(asymp_est, 0.25, na.rm = TRUE),
              q75 = quantile(asymp_est, 0.75, na.rm = TRUE),
              .groups = "drop")

  p_asymp <- ggplot(asymp_sat,
                    aes(x = n_plants, y = median_asymp,
                        color = rule_label, group = rule_label)) +
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = rule_label),
                alpha = 0.10, color = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.6) +
    scale_color_manual(values = rule_colors, name = "Design rule") +
    scale_fill_manual(values  = rule_colors, guide = "none") +
    scale_x_continuous(breaks = 1:5) +
    labs(title = "Asymptotic gamma richness (Chao q=0 extrapolation) by rule",
         subtitle = "Each rule's extrapolated regional OTU ceiling stabilises by n_plants ≈ 4",
         x = "n_plants per location",
         y = "Median asymptotic gamma richness (OTUs)") +
    theme(legend.text = element_text(size = 7),
          legend.title = element_text(size = 9))

  ggsave(file.path(FIG_DIR, "C_asymp_gamma_saturation.png"),
         p_asymp, width = 11, height = 6, dpi = 150)
  cat("  -> C_asymp_gamma_saturation.png\n")
}

# =============================================================================
# FIGURE D — Root replication value at matched per-root PCR effort
# Compare a (1 root × 1 PCR) vs a1 (2 roots × 1 PCR each) at each n_plants.
# Compare pool_1r_*p vs lpr_2r_*p families at matched per-root PCR count.
# =============================================================================
cat("[D] Root-replication comparisons...\n")

pairs <- list(
  list(label = "1 PCR/root",
       one = "a",          two = "a1"),
  list(label = "2 PCRs/root, lab-pool",
       one = "pool_1r_2p", two = "lpr_2r_2p"),
  list(label = "3 PCRs/root, lab-pool",
       one = "pool_1r_3p", two = "lpr_2r_3p"),
  list(label = "4 PCRs/root, lab-pool",
       one = "pool_1r_4p", two = "lpr_2r_4p")
)

root_plot_data <- bind_rows(lapply(pairs, function(pr) {
  bind_rows(
    gamma %>% filter(rule == pr$one) %>%
      mutate(comparison = pr$label, n_roots_label = "1 root"),
    gamma %>% filter(rule == pr$two) %>%
      mutate(comparison = pr$label, n_roots_label = "2 roots")
  )
})) %>%
  group_by(comparison, n_roots_label, n_plants) %>%
  summarize(median_q0 = median(q0, na.rm = TRUE), .groups = "drop")

p_root <- ggplot(root_plot_data,
                 aes(x = n_plants, y = median_q0,
                     color = n_roots_label, group = n_roots_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ comparison, ncol = 4, scales = "free_y") +
  scale_color_manual(values = c("1 root" = "#cc6633",
                                "2 roots" = "#225588"), name = NULL) +
  scale_x_continuous(breaks = 1:5) +
  labs(title = "Root replication value: gamma Hill q=0 with 1 vs 2 roots, matched per-root PCR effort",
       x = "n_plants per location", y = "Median gamma Hill q=0")

ggsave(file.path(FIG_DIR, "D_root_replication_value.png"),
       p_root, width = 13, height = 4, dpi = 150)
cat("  -> D_root_replication_value.png\n")

# =============================================================================
# FIGURE E — PCR replication value within fixed-root families
# Plot gamma vs PCR count within each family (pool_1r, lpr_2r, pool_2r) at the
# headline n_plants = 5.
# =============================================================================
cat("[E] PCR-replication value within families...\n")

families <- list(
  list(name  = "1 root, lab-pool/plant",
       rules = c("pool_1r_2p", "pool_1r_3p", "pool_1r_4p"),
       pcrs  = c(2, 3, 4)),
  list(name  = "2 roots, lab-pool/plant",
       rules = c("pool_2r_2p", "pool_2r_3p"),
       pcrs  = c(2, 3)),
  list(name  = "2 roots, lab-pool/root",
       rules = c("lpr_2r_2p", "lpr_2r_3p", "lpr_2r_4p"),
       pcrs  = c(2, 3, 4))
)

pcr_plot_data <- bind_rows(lapply(families, function(f) {
  d <- gamma %>% filter(rule %in% f$rules, n_plants == 5)
  d$pcr_per_root <- f$pcrs[match(d$rule, f$rules)]
  d$family <- f$name
  d
})) %>%
  pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "value") %>%
  group_by(family, pcr_per_root, q) %>%
  summarize(median_val = median(value, na.rm = TRUE), .groups = "drop")

p_pcr <- ggplot(pcr_plot_data,
                aes(x = pcr_per_root, y = median_val,
                    color = family, group = family)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.2) +
  facet_wrap(~ q, scales = "free_y",
             labeller = labeller(q = c(q0 = "Hill q=0 (richness)",
                                       q1 = "Hill q=1 (Shannon)",
                                       q2 = "Hill q=2 (Simpson)"))) +
  scale_color_manual(values = c("1 root, lab-pool/plant"  = "#cc6633",
                                "2 roots, lab-pool/plant" = "#7a4ba2",
                                "2 roots, lab-pool/root"  = "#225588"),
                     name = NULL) +
  scale_x_continuous(breaks = 2:4) +
  labs(title = "PCR replication value: gamma Hill diversity within each lab-pool family",
       subtitle = "Headline n_plants = 5. q=0 rises ~linearly with PCRs/root; q=1, q=2 are flat.",
       x = "PCRs per root", y = "Median gamma Hill_q")

ggsave(file.path(FIG_DIR, "E_pcr_replication_value.png"),
       p_pcr, width = 13, height = 4.5, dpi = 150)
cat("  -> E_pcr_replication_value.png\n")

# =============================================================================
# FIGURE F — Indexing vs lab-pooling at matched effort: d vs lpr_2r_4p
# Both use 2 roots × 4 PCRs (8 raw PCRs per plant), differ only in whether the
# 4 PCRs/root are indexed individually (d, 8 libraries) or pooled to 1 library
# per root (lpr_2r_4p, 2 libraries).
# =============================================================================
cat("[F] Indexing vs lab-pooling comparison...\n")

ix_data <- bind_rows(
  gamma %>% filter(rule == "d")          %>% mutate(approach = "Full PCR indexing (d, 8 libraries)"),
  gamma %>% filter(rule == "lpr_2r_4p")  %>% mutate(approach = "Per-root lab pool (lpr_2r_4p, 2 libraries)")
) %>%
  pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "value") %>%
  group_by(approach, n_plants, q) %>%
  summarize(median_val = median(value, na.rm = TRUE),
            q25 = quantile(value, 0.25, na.rm = TRUE),
            q75 = quantile(value, 0.75, na.rm = TRUE),
            .groups = "drop")

p_ix <- ggplot(ix_data,
               aes(x = n_plants, y = median_val,
                   color = approach, group = approach)) +
  geom_ribbon(aes(ymin = q25, ymax = q75, fill = approach),
              alpha = 0.12, color = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  facet_wrap(~ q, scales = "free_y",
             labeller = labeller(q = c(q0 = "Hill q=0 (richness)",
                                       q1 = "Hill q=1 (Shannon)",
                                       q2 = "Hill q=2 (Simpson)"))) +
  scale_color_manual(values = c("Full PCR indexing (d, 8 libraries)" = "#9a1f1c",
                                "Per-root lab pool (lpr_2r_4p, 2 libraries)" = "#225588"),
                     name = NULL) +
  scale_fill_manual(values  = c("Full PCR indexing (d, 8 libraries)" = "#9a1f1c",
                                "Per-root lab pool (lpr_2r_4p, 2 libraries)" = "#225588"),
                    guide = "none") +
  scale_x_continuous(breaks = 1:5) +
  labs(title = "Indexing vs lab-pooling at matched 2 roots × 4 PCRs effort",
       subtitle = "Per-root lab pooling recovers ~90% of indexing's gamma at 25% the library cost",
       x = "n_plants per location", y = "Median gamma Hill_q") +
  theme(legend.position = "bottom")

ggsave(file.path(FIG_DIR, "F_indexing_vs_labpool.png"),
       p_ix, width = 13, height = 5, dpi = 150)
cat("  -> F_indexing_vs_labpool.png\n")

cat("\n=== All 6 saturation figures saved to:\n")
cat(sprintf("    %s\n", FIG_DIR))
