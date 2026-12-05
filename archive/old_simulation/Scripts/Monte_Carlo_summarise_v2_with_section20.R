# =============================================================================
# Monte_Carlo_summarise.R
#
# Tables and figures for the methods paper.  Structured around the four
# contributions identified in chat:
#
#   1. Hierarchical variance partitioning (which level of replication --
#      PCR / root / plant / site -- matters most for which question)
#   2. Bioinformatic x sampling interaction (3 DADA2 strategies x with/without
#      soil x 15 design rules)
#   3. Inference as the response variable (matrix of design rule x ecological
#      hypothesis cells)
#   4. Disagreement / flip rates between rules (paired across iterations
#      thanks to the paired plant draw in Monte_Carlo_Generation.R)
#
# Plus supporting plots: per-hypothesis detection curves, effect-size
# distributions, indicator-list overlap, detection consistency, soil-root
# contrast, asymptotic gamma diversity.
#
# *** Family x singleton expansion (post-2026-05 refactor) ***
# Community-level diagnostic frames now carry `family` (rclr / rarefied) and
# `singletons_removed` (TRUE / FALSE) columns; diversity/indicator frames
# carry singleton_removed.  Sections 1-11 use the PRIMARY combination
# (defined at the top of the file).  Section 12 explicitly compares the four
# (family, singleton) combinations on headline detection metrics so we can
# report sensitivity in the paper.
#
# Sangulo-style analyses (added 2026-05):
#   - Section 13: Centroid turnover (Sangulo 4.3)
#   - Section 14: Hill parallelism (Sangulo 5.3)
#   - Section 15: Lineage beta regression (Sangulo 6.1)
#
# Inputs : <DIAG_DIR>/<slot>.rds    (per-frame summaries from diagnostics)
# Outputs: <OUT_DIR>/tables/*.csv   (csv tables)
#          <OUT_DIR>/figures/*.png  (figures)
#
# Rule names are replaced by descriptive labels everywhere
# (e.g. "1 root x 1 PCR" instead of "a") in both tables and figures.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})

# Optional packages -- script gracefully skips dependent sections
.has_pkg <- function(p) requireNamespace(p, quietly = TRUE)

# ---- USER PARAMETERS --------------------------------------------------------
DIAG_DIR <- "Processed_data/MonteCarlo_evenLibs_v3/diagnostics"
OUT_DIR  <- "Processed_data/MonteCarlo_evenLibs_v3/summaries"
TAB_DIR  <- file.path(OUT_DIR, "tables")
FIG_DIR  <- file.path(OUT_DIR, "figures")
ALPHA_LEVEL <- 0.05               # significance threshold for "detection"
HEADLINE_NPLANTS <- 5             # n_plants used for the headline tables
DPI      <- 200

# Family x singleton primary combination.
# The "primary" combination is what every existing section uses for its
# headline output -- the family/singleton combo whose results most directly
# answer the paper's main inference questions.  Choices:
#   PRIMARY_FAMILY     : "rclr" (depth-invariant Aitchison) or "rarefied"
#                        (Bray-Curtis on rarefied counts).
#   PRIMARY_SINGLETONS : FALSE (keep singletons) or TRUE (remove singletons).
# Section 12 below explicitly compares all 4 combinations on the headline
# metrics so we can report sensitivity to these choices.
PRIMARY_FAMILY     <- "rclr"
PRIMARY_SINGLETONS <- FALSE

dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- Rule design table (continuous design covariates per rule) --------------

rule_design <- data.frame(
  rule = c("a","a1","b","b1","c","c2","d",
           "pool_1r_2p","pool_1r_3p","pool_1r_4p","pool_2r_2p","pool_2r_3p",
           "lpr_2r_2p","lpr_2r_3p","lpr_2r_4p"),
  rule_label = c(
    "1 root x 1 PCR",
    "2 roots x 1 PCR each",
    "1 root x 2 PCRs (>=2/2 filter)",
    "2 roots x 1 PCR each (both-roots filter)",
    "2 roots x 4 PCRs (>=2/4 within-root)",
    "2 roots x 4 PCRs (>=2/8 pooled)",
    "2 roots x 4 PCRs (no filter)",
    "1 root x 2 PCRs (lab-pooled, 1/plant)",
    "1 root x 3 PCRs (lab-pooled, 1/plant)",
    "1 root x 4 PCRs (lab-pooled, 1/plant)",
    "2 roots x 2 PCRs each (lab-pooled, 1/plant)",
    "2 roots x 3 PCRs each (lab-pooled, 1/plant)",
    "2 roots x 2 PCRs each (lab-pooled, 1/root)",
    "2 roots x 3 PCRs each (lab-pooled, 1/root)",
    "2 roots x 4 PCRs each (lab-pooled, 1/root)"
  ),
  n_roots       = c(1,2,1,2,2,2,2, 1,1,1,2,2, 2,2,2),
  pcrs_per_rt   = c(1,1,2,1,4,4,4, 2,3,4,2,3, 2,3,4),
  total_pcrs    = c(1,2,2,2,8,8,8, 2,3,4,4,6, 4,6,8),
  filter        = c("none","none","min2_within_root","all_roots_present",
                    "min2_within_root","min2_across_roots","none",
                    "none","none","none","none","none",
                    "none","none","none"),
  lab_pool      = c(F,F,F,F,F,F,F, T,T,T,T,T, T,T,T),
  lab_pool_unit = c(NA,NA,NA,NA,NA,NA,NA,
                    "plant","plant","plant","plant","plant",
                    "root","root","root"),
  stringsAsFactors = FALSE
)
# Order rules logically: 1 root first, then 2 roots; within each, by total PCRs;
# within each PCR count, no-filter -> filtered -> pooled-per-plant -> pooled-per-root.
rule_design <- rule_design %>%
  mutate(group_root = ifelse(n_roots == 1, "1 root", "2 roots"),
         filter_rank = case_when(
           filter == "none" & !lab_pool                     ~ 1L,
           filter != "none"                                  ~ 2L,
           lab_pool & lab_pool_unit == "plant"               ~ 3L,
           lab_pool & lab_pool_unit == "root"                ~ 4L)) %>%
  arrange(n_roots, total_pcrs, filter_rank)
rule_design$rule_label <- factor(rule_design$rule_label,
                                 levels = rule_design$rule_label)

# ---- Input design table -----------------------------------------------------

input_design <- data.frame(
  input = c("fullps_nopool", "fullps_pool", "fullps_pspool",
            "fullps_nopool_withsoil", "fullps_pool_withsoil",
            "fullps_pspool_withsoil"),
  pooling = c("nopool","pool","pspool","nopool","pool","pspool"),
  has_soil = c(F,F,F,T,T,T),
  stringsAsFactors = FALSE
)
input_design$pooling <- factor(input_design$pooling,
                               levels = c("nopool","pool","pspool"))

# ---- Loader helpers ---------------------------------------------------------

# load_slot: returns rows filtered to the PRIMARY (family, singletons)
# combination if those columns exist.  This is what every existing section
# uses, so all the headline outputs are computed from a single, defensible
# combination.  Tree-based / cwr / ccr slots (no family/singleton variation)
# pass through unchanged.
load_slot <- function(slot) {
  fp <- file.path(DIAG_DIR, paste0(slot, ".rds"))
  if (!file.exists(fp)) {
    cat(sprintf("  [missing] %s\n", basename(fp))); return(NULL)
  }
  df <- readRDS(fp)
  if (is.null(df) || nrow(df) == 0) return(NULL)

  # Exclude point-estimate rows from stochastic aggregations.  The
  # `is_point_estimate = TRUE` rows are single deterministic runs at n=5
  # meant to be displayed alongside the 200-iteration detection rate as the
  # paper-analogue reference point; downstream sections that aggregate over
  # iterations should see only the 200 stochastic rows.  Use load_slot_pt()
  # to retrieve the point estimate for headline tables.
  if ("is_point_estimate" %in% names(df)) {
    df <- df[is.na(df$is_point_estimate) | !df$is_point_estimate, ,
             drop = FALSE]
  }

  # Filter to primary combination where the columns are present.
  if ("family" %in% names(df)) {
    fams <- unique(df$family)
    if (PRIMARY_FAMILY %in% fams) {
      df <- df[df$family == PRIMARY_FAMILY, , drop = FALSE]
    } else if (any(is.na(fams)) && length(fams) == 1L) {
      # only NA family present -- analysis doesn't vary on family axis, keep all
    } else {
      df <- df[is.na(df$family), , drop = FALSE]  # fall back to non-family rows
    }
  }
  if ("singletons_removed" %in% names(df)) {
    sings <- unique(df$singletons_removed)
    if (PRIMARY_SINGLETONS %in% sings) {
      df <- df[!is.na(df$singletons_removed) &
               df$singletons_removed == PRIMARY_SINGLETONS, , drop = FALSE]
    }
    # else (e.g. only NA singletons): pass through unchanged
  }
  if (nrow(df) == 0) return(NULL)

  df %>%
    left_join(rule_design,  by = "rule") %>%
    left_join(input_design, by = "input")
}

# load_slot_all: returns rows WITHOUT family/singleton filtering, for the
# sensitivity section that compares across combinations.  Also excludes
# point-estimate rows -- retrieved separately via load_slot_pt().
load_slot_all <- function(slot) {
  fp <- file.path(DIAG_DIR, paste0(slot, ".rds"))
  if (!file.exists(fp)) return(NULL)
  df <- readRDS(fp)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  if ("is_point_estimate" %in% names(df)) {
    df <- df[is.na(df$is_point_estimate) | !df$is_point_estimate, ,
             drop = FALSE]
  }
  df %>%
    left_join(rule_design,  by = "rule") %>%
    left_join(input_design, by = "input")
}

# load_slot_pt: returns ONLY the is_point_estimate = TRUE rows (single
# deterministic runs at n_plants=5), scoped to the primary family/singleton
# combination used by the headline inference matrix.  These are the direct
# paper-analogue p-values -- one realization per (input, rule) reflecting
# what a single analysis of the actual 60-plant data under this design
# would produce, with all random components fixed (median per-plant budget,
# deterministic PCR selection, mean Chao1 gap, top-weight tier sampling).
load_slot_pt <- function(slot) {
  fp <- file.path(DIAG_DIR, paste0(slot, ".rds"))
  if (!file.exists(fp)) return(NULL)
  df <- readRDS(fp)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  if (!("is_point_estimate" %in% names(df))) return(NULL)
  df <- df[!is.na(df$is_point_estimate) & df$is_point_estimate, , drop = FALSE]
  if (nrow(df) == 0) return(NULL)
  if ("family" %in% names(df) && PRIMARY_FAMILY %in% unique(df$family)) {
    df <- df[df$family == PRIMARY_FAMILY, , drop = FALSE]
  }
  if ("singletons_removed" %in% names(df) &&
      PRIMARY_SINGLETONS %in% unique(df$singletons_removed)) {
    df <- df[!is.na(df$singletons_removed) &
             df$singletons_removed == PRIMARY_SINGLETONS, , drop = FALSE]
  }
  df %>%
    left_join(rule_design,  by = "rule") %>%
    left_join(input_design, by = "input")
}

cat(sprintf("Loading diagnostic frames... (primary: family=%s, singletons_removed=%s)\n",
            PRIMARY_FAMILY, PRIMARY_SINGLETONS))
permanova_full         <- load_slot("permanova_full")
permanova_marg_habitat <- load_slot("permanova_marg_habitat")
permanova_marg_site    <- load_slot("permanova_marg_site")
permanova_marg_elev    <- load_slot("permanova_marg_elev")
permanova_pairwise     <- load_slot("permanova_pairwise")
dbrda_habitat_site     <- load_slot("dbrda_habitat_site")
dbrda_elev_site        <- load_slot("dbrda_elev_site")
betadisper_habitat     <- load_slot("betadisper_habitat")
betadisper_site        <- load_slot("betadisper_site")
mantel_elev            <- load_slot("mantel_elev")
nmds_stress            <- load_slot("nmds_stress")
betadiv_baselga        <- load_slot("betadiv_baselga")
centroid_lm            <- load_slot("centroid_lm")
centroid_turnover      <- load_slot("centroid_turnover")
alpha_df               <- load_slot("alpha")
gamma_df               <- load_slot("gamma")
gamma_asymp            <- load_slot("gamma_asymp")
hill_parallelism       <- load_slot("hill_parallelism")
lineage_beta_reg       <- load_slot("lineage_beta_reg")
gllvm_habitat          <- load_slot("gllvm_habitat")
soil_root_permanova    <- load_slot("soil_root_permanova")
soil_alpha             <- load_slot("soil_alpha")
indicator              <- load_slot("indicator")
indicator_summary      <- load_slot("indicator_summary")
cwr                    <- load_slot("cwr")
ccr                    <- load_slot("ccr")
dropped                <- load_slot("dropped")

# ---- Theme & helpers --------------------------------------------------------

theme_paper <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = NA),
          plot.title = element_text(face = "bold", size = base_size + 1),
          legend.position = "right")
}
save_fig <- function(p, name, w = 9, h = 6) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")),
         p, width = w, height = h, dpi = DPI, bg = "white")
}
save_tab <- function(df, name) {
  write.csv(df, file.path(TAB_DIR, paste0(name, ".csv")), row.names = FALSE)
}

# Compute per-(input, rule, n_plants) detection rate (fraction p < ALPHA)
detect_rate <- function(df, p_col = "p", group_extra = character(0)) {
  if (is.null(df)) return(NULL)
  grp <- c("input","pooling","has_soil","rule","rule_label",
           "n_roots","pcrs_per_rt","total_pcrs","filter","lab_pool",
           "n_plants", group_extra)
  df %>% group_by(across(all_of(grp))) %>%
    summarize(n_iter = n(),
              p_lt_alpha = mean(.data[[p_col]] < ALPHA_LEVEL, na.rm = TRUE),
              mean_R2 = if ("R2" %in% names(df))   mean(R2, na.rm = TRUE) else NA_real_,
              median_R2 = if ("R2" %in% names(df)) median(R2, na.rm = TRUE) else NA_real_,
              mean_F  = if ("F_stat" %in% names(df)) mean(F_stat, na.rm = TRUE) else NA_real_,
              .groups = "drop")
}

# =============================================================================
# SECTION 1 - HEADLINE INFERENCE MATRIX
# (Contribution 3: Inference as the response variable)
# Rows = rule.  Columns = ecological hypothesis.  Cells = detection rate
# at HEADLINE_NPLANTS, averaged across the 6 input pipelines.
# =============================================================================

cat("\n=== SECTION 1: Inference matrix ===\n")

build_hypothesis_col <- function(df, term_filter, label) {
  if (is.null(df)) return(NULL)
  if (!is.null(term_filter)) df <- df %>% filter(term %in% term_filter)
  if (nrow(df) == 0) return(NULL)
  df %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule, rule_label) %>%
    summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              mean_R2   = if ("R2" %in% names(df))
                            mean(R2, na.rm = TRUE) else NA_real_,
              .groups = "drop") %>%
    mutate(hypothesis = label)
}

hypotheses <- list(
  list(df = permanova_marg_habitat, terms = "habitat",
       label = "Habitat composition (PERMANOVA)"),
  list(df = permanova_marg_site, terms = "site",
       label = "Site composition (PERMANOVA)"),
  list(df = permanova_marg_elev, terms = "elevation_num",
       label = "Elevation gradient (PERMANOVA)"),
  list(df = dbrda_habitat_site, terms = NULL,
       label = "Habitat | site (dbRDA)"),
  list(df = dbrda_elev_site, terms = NULL,
       label = "Elevation | site (dbRDA)"),
  list(df = betadisper_habitat, terms = NULL,
       label = "Habitat dispersion"),
  list(df = mantel_elev, terms = NULL,
       label = "Mantel: community ~ elevation"),
  list(df = soil_root_permanova, terms = "sample_type",
       label = "Soil vs root (PERMANOVA)")
)

inf_long <- bind_rows(lapply(hypotheses, function(h)
  build_hypothesis_col(h$df, h$terms, h$label)))

inf_long$hypothesis <- factor(inf_long$hypothesis,
                              levels = vapply(hypotheses, `[[`,
                                              character(1), "label"))
inf_long$rule_label <- factor(inf_long$rule_label,
                              levels = levels(rule_design$rule_label))

inf_wide <- inf_long %>%
  select(rule_label, hypothesis, detection) %>%
  pivot_wider(names_from = hypothesis, values_from = detection)

save_tab(inf_wide, "01_inference_matrix")
cat(sprintf("  -> tables/01_inference_matrix.csv (%d rules x %d hypotheses)\n",
            nrow(inf_wide), ncol(inf_wide) - 1))

p_inf <- ggplot(inf_long,
                aes(x = hypothesis, y = rule_label, fill = detection)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f", 100 * detection)),
            size = 3, colour = "black") +
  scale_fill_gradient(low = "white", high = "steelblue",
                      name = "Detection\nrate (%)",
                      labels = function(x) sprintf("%.0f", 100 * x),
                      limits = c(0, 1)) +
  scale_y_discrete(limits = rev) +
  labs(title = sprintf("Inference matrix: detection rate at n_plants = %d",
                       HEADLINE_NPLANTS),
       subtitle = "Fraction of iterations with p < 0.05 (averaged across 6 inputs)",
       x = NULL, y = NULL) +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p_inf, "01_inference_matrix", w = 11, h = 6)
cat("  -> figures/01_inference_matrix.png\n")

# -----------------------------------------------------------------------------
# Section 1b: Point-estimate inference matrix
# -----------------------------------------------------------------------------
# One deterministic p-value per (input, rule, hypothesis) at n_plants = 5,
# using all 60 plants with fixed within-plant randomness (median per-plant
# budget, canonical-order PCR selection, mean Chao1 gap, top-weight tier
# sampling).  Cells = fraction of the 6 inputs where the point estimate is
# significant.  This is the direct paper-analogue: what a single analysis of
# the real 60-plant data under each rule would produce.
# -----------------------------------------------------------------------------

cat("\n=== SECTION 1b: Point-estimate inference matrix ===\n")

# Load point-estimate rows for each hypothesis slot
pt_slots <- list(
  list(slot = "permanova_marg_habitat", terms = "habitat",
       label = "Habitat composition (PERMANOVA)"),
  list(slot = "permanova_marg_site", terms = "site",
       label = "Site composition (PERMANOVA)"),
  list(slot = "permanova_marg_elev", terms = "elevation_num",
       label = "Elevation gradient (PERMANOVA)"),
  list(slot = "dbrda_habitat_site", terms = NULL,
       label = "Habitat | site (dbRDA)"),
  list(slot = "dbrda_elev_site", terms = NULL,
       label = "Elevation | site (dbRDA)"),
  list(slot = "betadisper_habitat", terms = NULL,
       label = "Habitat dispersion"),
  list(slot = "mantel_elev", terms = NULL,
       label = "Mantel: community ~ elevation"),
  list(slot = "soil_root_permanova", terms = "sample_type",
       label = "Soil vs root (PERMANOVA)")
)

build_pt_col <- function(slot, term_filter, label) {
  df <- load_slot_pt(slot)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  if (!is.null(term_filter)) df <- df %>% filter(term %in% term_filter)
  if (nrow(df) == 0) return(NULL)
  # One point-estimate row per (input, rule) after slot filtering.  Cell
  # value = fraction of inputs where the point p < ALPHA_LEVEL, plus the
  # median point-estimate p across inputs.
  df %>%
    group_by(rule, rule_label) %>%
    summarize(pt_sig_frac = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              pt_median_p = median(p, na.rm = TRUE),
              n_inputs    = n(),
              .groups = "drop") %>%
    mutate(hypothesis = label)
}

pt_long <- bind_rows(lapply(pt_slots, function(h)
  build_pt_col(h$slot, h$terms, h$label)))

if (nrow(pt_long) > 0) {
  pt_long$hypothesis <- factor(pt_long$hypothesis,
                                levels = vapply(pt_slots, `[[`,
                                                character(1), "label"))
  pt_long$rule_label <- factor(pt_long$rule_label,
                                levels = levels(rule_design$rule_label))

  # Wide: rows = rule, cols = hypothesis, cells = pt_sig_frac
  pt_wide <- pt_long %>%
    select(rule_label, hypothesis, pt_sig_frac) %>%
    pivot_wider(names_from = hypothesis, values_from = pt_sig_frac)
  save_tab(pt_wide, "01b_point_estimate_matrix")
  cat(sprintf("  -> tables/01b_point_estimate_matrix.csv (%d rules x %d hypotheses)\n",
              nrow(pt_wide), ncol(pt_wide) - 1))

  # Long-form with median p as well, for readers who want the exact number
  pt_detail <- pt_long %>%
    select(rule_label, hypothesis, pt_sig_frac, pt_median_p, n_inputs) %>%
    arrange(hypothesis, rule_label)
  save_tab(pt_detail, "01b_point_estimate_detail")
  cat("  -> tables/01b_point_estimate_detail.csv\n")

  # Heatmap
  p_pt <- ggplot(pt_long,
                  aes(x = hypothesis, y = rule_label, fill = pt_sig_frac)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * pt_sig_frac)),
              size = 3, colour = "black") +
    scale_fill_gradient(low = "white", high = "steelblue",
                        name = "Point-est.\nsig. across\ninputs (%)",
                        labels = function(x) sprintf("%.0f", 100 * x),
                        limits = c(0, 1)) +
    scale_y_discrete(limits = rev) +
    labs(title = sprintf("Point-estimate inference matrix at n_plants = %d",
                          HEADLINE_NPLANTS),
         subtitle = paste("Fraction of the 6 input pipelines where the single",
                          "deterministic p-value is < 0.05"),
         x = NULL, y = NULL) +
    theme_paper() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p_pt, "01b_point_estimate_matrix", w = 11, h = 6)
  cat("  -> figures/01b_point_estimate_matrix.png\n")

  # Combined side-by-side: for each (rule, hypothesis), point-estimate
  # significance rate AND 200-iter stochastic detection rate -- gives
  # readers the paper analogue plus its sensitivity in one table.
  combined <- inf_long %>%
    select(rule_label, hypothesis, stochastic_detect_rate = detection) %>%
    left_join(pt_long %>% select(rule_label, hypothesis,
                                  point_sig_frac = pt_sig_frac,
                                  point_median_p = pt_median_p),
              by = c("rule_label", "hypothesis")) %>%
    arrange(hypothesis, rule_label)
  save_tab(combined, "01c_point_vs_stochastic")
  cat("  -> tables/01c_point_vs_stochastic.csv\n")
} else {
  cat("  (no point-estimate rows found; ensure MC files include the point_estimate slot)\n")
}

# Per-input version (each cell = (rule x hypothesis x input))
inf_per_input <- bind_rows(lapply(hypotheses, function(h) {
  df <- h$df
  if (is.null(df)) return(NULL)
  if (!is.null(h$terms)) df <- df %>% filter(term %in% h$terms)
  if (nrow(df) == 0) return(NULL)
  df %>% filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(input, pooling, has_soil, rule, rule_label) %>%
    summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(hypothesis = h$label)
}))
save_tab(inf_per_input, "01_inference_matrix_per_input")

# =============================================================================
# SECTION 2 - HIERARCHICAL VARIANCE PARTITIONING
# (Contribution 1: which level of replication matters)
# Treat detection rate as a function of continuous design covariates.
# =============================================================================

cat("\n=== SECTION 2: Hierarchical variance partitioning ===\n")

# Per-iteration "is this iteration significant?" outcome -- use the full data
# with iter as random effect.
build_iter_outcome <- function(df, term_filter, label) {
  if (is.null(df)) return(NULL)
  if (!is.null(term_filter)) df <- df %>% filter(term %in% term_filter)
  if (nrow(df) == 0) return(NULL)
  if (!"R2" %in% names(df)) df$R2 <- NA_real_
  df %>% mutate(detected = as.integer(p < ALPHA_LEVEL),
                hypothesis = label) %>%
    select(input, pooling, has_soil, rule, rule_label,
           n_roots, pcrs_per_rt, total_pcrs, lab_pool,
           n_plants, iter, detected, R2, hypothesis)
}
iter_long <- bind_rows(lapply(hypotheses, function(h)
  build_iter_outcome(h$df, h$terms, h$label)))
iter_long$hypothesis <- factor(iter_long$hypothesis,
                               levels = vapply(hypotheses, `[[`,
                                               character(1), "label"))

# Linear model per hypothesis: detected ~ design covariates
var_part <- iter_long %>%
  group_by(hypothesis) %>%
  group_modify(function(d, key) {
    if (nrow(d) < 30 || sd(d$detected) == 0) return(tibble())
    fit <- lm(detected ~ total_pcrs + n_roots + n_plants + lab_pool,
              data = d)
    a <- anova(fit)
    ss_total <- sum(a$`Sum Sq`)
    tibble(term = rownames(a),
           SS = a$`Sum Sq`,
           pct_var = 100 * a$`Sum Sq` / ss_total,
           F_stat = a$`F value`,
           p = a$`Pr(>F)`)
  }) %>% ungroup()
save_tab(var_part, "02_variance_partition_anova")
cat("  -> tables/02_variance_partition_anova.csv\n")

# Bar chart of % variance explained per hypothesis
p_var <- ggplot(var_part %>% filter(term != "Residuals"),
                aes(x = hypothesis, y = pct_var, fill = term)) +
  geom_col(position = "stack") +
  scale_fill_brewer(palette = "Set2", name = "Design term") +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = "Variance in detection rate explained by each design level",
       subtitle = "Linear model SS decomposition; residual = unexplained iteration noise",
       x = NULL, y = "% variance (excl. residual)") +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p_var, "02_variance_partition", w = 10, h = 6)
cat("  -> figures/02_variance_partition.png\n")

# Mixed model with random iter slope: gives proper variance components
if (.has_pkg("lme4")) {
  vc <- iter_long %>%
    group_by(hypothesis) %>%
    group_modify(function(d, key) {
      if (nrow(d) < 50) return(tibble())
      d$total_pcrs_z <- scale(d$total_pcrs)[, 1]
      d$n_roots_z   <- scale(d$n_roots)[, 1]
      d$n_plants_z  <- scale(d$n_plants)[, 1]
      fit <- tryCatch(lme4::lmer(
        detected ~ total_pcrs_z + n_roots_z + n_plants_z + (1 | input),
        data = d), error = function(e) NULL)
      if (is.null(fit)) return(tibble())
      cf <- summary(fit)$coefficients
      tibble(term = rownames(cf), estimate = cf[,1], se = cf[,2],
             t = cf[,3])
    }) %>% ungroup()
  save_tab(vc, "02_variance_partition_lmer_coefs")
  cat("  -> tables/02_variance_partition_lmer_coefs.csv\n")
} else {
  cat("  [skipped lmer fits: lme4 not installed]\n")
}

# Replication-axis curves: detection rate vs each design dimension at fixed
# values of the others.
detection_by_dim <- function(df, term_filter, label, x_var) {
  if (is.null(df)) return(NULL)
  if (!is.null(term_filter)) df <- df %>% filter(term %in% term_filter)
  if (nrow(df) == 0) return(NULL)
  df %>% group_by(.data[[x_var]], rule_label, hypothesis = label) %>%
    summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              .groups = "drop")
}

curves_n_plants <- bind_rows(lapply(hypotheses, function(h)
  detection_by_dim(h$df, h$terms, h$label, "n_plants")))
curves_n_plants$hypothesis <- factor(curves_n_plants$hypothesis,
  levels = vapply(hypotheses, `[[`, character(1), "label"))

p_curves <- ggplot(curves_n_plants,
                   aes(x = n_plants, y = detection, colour = rule_label)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.2) +
  facet_wrap(~ hypothesis, ncol = 3) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_viridis_d(name = "Design", option = "turbo") +
  labs(title = "Detection rate vs plant count, per ecological hypothesis",
       x = "n_plants per location",
       y = "Fraction of iterations with p < 0.05") +
  theme_paper(base_size = 10) +
  theme(legend.text = element_text(size = 7),
        legend.key.height = grid::unit(0.4, "cm"))
save_fig(p_curves, "02_detection_curves_by_hypothesis", w = 14, h = 8)
cat("  -> figures/02_detection_curves_by_hypothesis.png\n")

# =============================================================================
# SECTION 3 - PIPELINE x SAMPLING INTERACTION
# (Contribution 2: does pipeline rescue thin sampling?)
# =============================================================================

cat("\n=== SECTION 3: Pipeline x sampling interaction ===\n")

# Per (rule x pooling) detection rate at HEADLINE_NPLANTS, for each hypothesis
pip_interact <- bind_rows(lapply(hypotheses, function(h) {
  df <- h$df
  if (is.null(df)) return(NULL)
  if (!is.null(h$terms)) df <- df %>% filter(term %in% h$terms)
  if (nrow(df) == 0) return(NULL)
  df %>% filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil) %>%
    summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              n = n(), .groups = "drop") %>%
    mutate(hypothesis = h$label)
}))
pip_interact$hypothesis <- factor(pip_interact$hypothesis,
  levels = vapply(hypotheses, `[[`, character(1), "label"))
save_tab(pip_interact, "03_pipeline_x_design_table")

# Interaction tests: lm(detected ~ rule * pooling) per hypothesis
pip_anova <- iter_long %>%
  group_by(hypothesis) %>%
  group_modify(function(d, key) {
    d$pooling <- factor(d$pooling, levels = c("nopool","pool","pspool"))
    if (nrow(d) < 60 || sd(d$detected) == 0) return(tibble())
    fit <- lm(detected ~ rule_label * pooling + n_plants, data = d)
    a <- anova(fit)
    tibble(term = rownames(a), Df = a$Df,
           SS = a$`Sum Sq`, F_stat = a$`F value`, p = a$`Pr(>F)`)
  }) %>% ungroup()
save_tab(pip_anova, "03_pipeline_x_design_anova")
cat("  -> tables/03_pipeline_x_design_table.csv\n")
cat("  -> tables/03_pipeline_x_design_anova.csv\n")

# Heatmap: rule x pooling -> detection rate, faceted by (hypothesis, soil)
pip_interact <- pip_interact %>%
  mutate(soil_lab = ifelse(has_soil, "with soil", "no soil"))
p_pip <- ggplot(pip_interact,
                aes(x = pooling, y = rule_label, fill = detection)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f", 100 * detection)),
            size = 2.6, colour = "black") +
  scale_fill_gradient(low = "white", high = "steelblue",
                      name = "Detection\nrate (%)",
                      labels = function(x) sprintf("%.0f", 100 * x),
                      limits = c(0, 1)) +
  scale_y_discrete(limits = rev) +
  facet_grid(soil_lab ~ hypothesis) +
  labs(title = sprintf("Pipeline x sampling design (n_plants = %d)",
                       HEADLINE_NPLANTS),
       x = "DADA2 pooling strategy", y = NULL) +
  theme_paper(base_size = 9) +
  theme(strip.text.x = element_text(size = 7))
save_fig(p_pip, "03_pipeline_x_design_heatmap", w = 16, h = 9)
cat("  -> figures/03_pipeline_x_design_heatmap.png\n")

# =============================================================================
# SECTION 4 - PAIRED FLIP RATES BETWEEN RULES
# (the direct route - now properly paired thanks to paired plant draws)
# =============================================================================

cat("\n=== SECTION 4: Paired flip rates between rules ===\n")

flip_for <- function(df, term_filter, label) {
  if (is.null(df)) return(NULL)
  if (!is.null(term_filter)) df <- df %>% filter(term %in% term_filter)
  if (nrow(df) == 0) return(NULL)
  df %>% transmute(input, n_plants, iter, rule, rule_label,
                   sig = as.integer(p < ALPHA_LEVEL),
                   hypothesis = label)
}
flip_long <- bind_rows(lapply(hypotheses, function(h)
  flip_for(h$df, h$terms, h$label)))
flip_long$hypothesis <- factor(flip_long$hypothesis,
  levels = vapply(hypotheses, `[[`, character(1), "label"))

flip_pairs <- function(d) {
  rules_present <- unique(d$rule)
  pairs <- expand.grid(rule_X = rules_present, rule_Y = rules_present,
                       stringsAsFactors = FALSE)
  pairs <- pairs %>% filter(rule_X != rule_Y)
  result <- vector("list", nrow(pairs))
  d_wide <- d %>% select(input, iter, rule, sig) %>%
    pivot_wider(names_from = rule, values_from = sig)
  for (i in seq_len(nrow(pairs))) {
    rx <- pairs$rule_X[i]; ry <- pairs$rule_Y[i]
    sub <- d_wide[!is.na(d_wide[[rx]]) & !is.na(d_wide[[ry]]), ]
    if (nrow(sub) == 0) next
    x <- sub[[rx]]; y <- sub[[ry]]
    result[[i]] <- data.frame(
      rule_X = rx, rule_Y = ry, n_pairs = length(x),
      both_sig    = mean(x == 1 & y == 1),
      X_only_sig  = mean(x == 1 & y == 0),
      Y_only_sig  = mean(x == 0 & y == 1),
      neither_sig = mean(x == 0 & y == 0),
      disagree    = mean(x != y),
      stringsAsFactors = FALSE)
  }
  bind_rows(result)
}

flip_results <- flip_long %>%
  filter(n_plants %in% c(2, HEADLINE_NPLANTS)) %>%
  group_by(hypothesis, n_plants) %>%
  group_modify(function(d, key) flip_pairs(d)) %>%
  ungroup() %>%
  left_join(rule_design %>% select(rule, rule_label_X = rule_label),
            by = c("rule_X" = "rule")) %>%
  left_join(rule_design %>% select(rule, rule_label_Y = rule_label),
            by = c("rule_Y" = "rule"))
save_tab(flip_results, "04_flip_rates_pairwise")
cat(sprintf("  -> tables/04_flip_rates_pairwise.csv (%d pairs)\n",
            nrow(flip_results)))

# Heatmap: flip rate (disagree) between rule pairs, focused on habitat
# composition at HEADLINE_NPLANTS
flip_focus <- flip_results %>%
  filter(hypothesis == "Habitat composition (PERMANOVA)",
         n_plants == HEADLINE_NPLANTS)
flip_focus$rule_label_X <- factor(flip_focus$rule_label_X,
                                  levels = levels(rule_design$rule_label))
flip_focus$rule_label_Y <- factor(flip_focus$rule_label_Y,
                                  levels = levels(rule_design$rule_label))
p_flip <- ggplot(flip_focus,
                 aes(x = rule_label_X, y = rule_label_Y, fill = disagree)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f", 100 * disagree)),
            size = 2.5) +
  scale_fill_gradient(low = "white", high = "firebrick",
                      name = "Disagree\n(%)",
                      labels = function(x) sprintf("%.0f", 100 * x),
                      limits = c(0, 1)) +
  scale_y_discrete(limits = rev) +
  labs(title = sprintf("Pairwise flip rates: habitat composition at n_plants=%d",
                       HEADLINE_NPLANTS),
       subtitle = "Same plant draw, different design rule applied",
       x = NULL, y = NULL) +
  theme_paper(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p_flip, "04_flip_rates_habitat", w = 11, h = 9)
cat("  -> figures/04_flip_rates_habitat.png\n")

# =============================================================================
# SECTION 5 - PER-HYPOTHESIS DETECTION CURVES (already in section 2 figure)
# Effect-size (R^2) distributions at HEADLINE_NPLANTS
# =============================================================================

cat("\n=== SECTION 5: Effect-size distributions ===\n")

if (!is.null(permanova_marg_habitat)) {
  R2_hab <- permanova_marg_habitat %>%
    filter(term == "habitat", n_plants == HEADLINE_NPLANTS)
  R2_hab$rule_label <- factor(R2_hab$rule_label,
                              levels = levels(rule_design$rule_label))

  p_R2 <- ggplot(R2_hab, aes(x = rule_label, y = R2, fill = rule_label)) +
    geom_violin(trim = FALSE, alpha = 0.6) +
    geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.6) +
    scale_fill_viridis_d(option = "turbo", guide = "none") +
    facet_wrap(~ pooling + ifelse(has_soil, "with soil", "no soil"),
               nrow = 2) +
    labs(title = sprintf("PERMANOVA R^2 (habitat term) at n_plants = %d",
                         HEADLINE_NPLANTS),
         x = NULL, y = expression(R^2)) +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
  save_fig(p_R2, "05_effect_size_R2_habitat", w = 14, h = 8)
  cat("  -> figures/05_effect_size_R2_habitat.png\n")

  R2_summary <- R2_hab %>% group_by(rule_label, pooling, has_soil) %>%
    summarize(median_R2 = median(R2, na.rm = TRUE),
              q25_R2    = quantile(R2, 0.25, na.rm = TRUE),
              q75_R2    = quantile(R2, 0.75, na.rm = TRUE),
              .groups = "drop")
  save_tab(R2_summary, "05_effect_size_R2_summary")
}

# =============================================================================
# SECTION 6 - ALPHA / GAMMA DIVERSITY ACROSS RULES
# =============================================================================

cat("\n=== SECTION 6: Alpha and gamma diversity across rules ===\n")

if (!is.null(alpha_df)) {
  alpha_summ <- alpha_df %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, habitat) %>%
    summarize(median_q0 = median(q0, na.rm = TRUE),
              median_q1 = median(q1, na.rm = TRUE),
              median_q2 = median(q2, na.rm = TRUE),
              median_depth = median(read_depth, na.rm = TRUE),
              n = n(), .groups = "drop")
  save_tab(alpha_summ, "06_alpha_summary")

  p_alpha <- ggplot(alpha_df %>% filter(n_plants == HEADLINE_NPLANTS),
                    aes(x = rule_label, y = q0, fill = habitat)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
    scale_y_log10() +
    scale_fill_brewer(palette = "Set2") +
    facet_grid(ifelse(has_soil, "with soil", "no soil") ~ pooling) +
    labs(title = sprintf("Alpha richness (q0) per sample at n_plants = %d",
                         HEADLINE_NPLANTS),
         x = NULL, y = "Hill q0 (richness, log scale)") +
    theme_paper(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))
  save_fig(p_alpha, "06_alpha_q0_by_rule_habitat", w = 14, h = 8)
  cat("  -> figures/06_alpha_q0_by_rule_habitat.png\n")
}

if (!is.null(gamma_df)) {
  gamma_summ <- gamma_df %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, habitat) %>%
    summarize(median_q0 = median(q0, na.rm = TRUE),
              median_q1 = median(q1, na.rm = TRUE),
              median_q2 = median(q2, na.rm = TRUE),
              .groups = "drop")
  save_tab(gamma_summ, "06_gamma_summary")
}

# Asymptotic gamma (loaded if available; may be empty while post-hoc still runs)
if (!is.null(gamma_asymp)) {
  asy_summ <- gamma_asymp %>%
    filter(n_plants == HEADLINE_NPLANTS,
           grepl("symp|stim", method, ignore.case = TRUE)) %>%
    group_by(rule_label, pooling, has_soil, habitat, q) %>%
    summarize(median_value = median(value, na.rm = TRUE),
              q25 = quantile(value, 0.25, na.rm = TRUE),
              q75 = quantile(value, 0.75, na.rm = TRUE),
              .groups = "drop")
  save_tab(asy_summ, "06_gamma_asymp_summary")
  cat("  -> tables/06_gamma_asymp_summary.csv\n")

  p_asy <- ggplot(asy_summ %>% filter(q == 0),
                  aes(x = rule_label, y = median_value, colour = habitat)) +
    geom_pointrange(aes(ymin = q25, ymax = q75),
                    position = position_dodge(width = 0.5), size = 0.3) +
    scale_y_log10() +
    facet_grid(ifelse(has_soil, "with soil", "no soil") ~ pooling) +
    labs(title = sprintf("Asymptotic Hill q=0 per habitat at n_plants = %d",
                         HEADLINE_NPLANTS),
         x = NULL, y = "Asymptotic richness (median +/- IQR)") +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))
  save_fig(p_asy, "06_gamma_asymp_q0", w = 14, h = 8)
  cat("  -> figures/06_gamma_asymp_q0.png\n")
}

# =============================================================================
# SECTION 7 - INDICATOR-LIST OVERLAP ACROSS RULES
# =============================================================================

cat("\n=== SECTION 7: Indicator-list overlap ===\n")

if (!is.null(indicator)) {
  ind_focus <- indicator %>% filter(n_plants == HEADLINE_NPLANTS, p < ALPHA_LEVEL)
  if (nrow(ind_focus) > 0) {
    # Top set of OTUs per (rule x habitat) per iteration; compute Jaccard
    # across rule pairs averaged over iterations, separately per habitat.
    jacc_pairs <- ind_focus %>%
      group_by(input, n_plants, iter, habitat, rule, rule_label) %>%
      summarize(otu_set = list(unique(otu)), .groups = "drop")

    rules_present <- unique(jacc_pairs$rule)
    pairs <- expand.grid(rule_X = rules_present, rule_Y = rules_present,
                         stringsAsFactors = FALSE) %>%
      filter(rule_X < rule_Y)

    j_rows <- list()
    for (k in seq_len(nrow(pairs))) {
      rx <- pairs$rule_X[k]; ry <- pairs$rule_Y[k]
      a <- jacc_pairs %>% filter(rule == rx) %>%
        select(input, n_plants, iter, habitat, otu_set_X = otu_set)
      b <- jacc_pairs %>% filter(rule == ry) %>%
        select(input, n_plants, iter, habitat, otu_set_Y = otu_set)
      m <- inner_join(a, b, by = c("input","n_plants","iter","habitat"))
      if (nrow(m) == 0) next
      m$jaccard <- mapply(function(A, B) {
        u <- length(union(A, B)); if (u == 0) NA_real_ else length(intersect(A, B)) / u
      }, m$otu_set_X, m$otu_set_Y)
      j_rows[[k]] <- m %>% group_by(habitat) %>%
        summarize(rule_X = rx, rule_Y = ry,
                  median_jaccard = median(jaccard, na.rm = TRUE),
                  mean_jaccard   = mean(jaccard,   na.rm = TRUE),
                  n = n(), .groups = "drop")
    }
    j_df <- bind_rows(j_rows)
    if (nrow(j_df) > 0) {
      j_df <- j_df %>%
        left_join(rule_design %>% select(rule, rule_label_X = rule_label),
                  by = c("rule_X" = "rule")) %>%
        left_join(rule_design %>% select(rule, rule_label_Y = rule_label),
                  by = c("rule_Y" = "rule"))
      save_tab(j_df, "07_indicator_jaccard")
      cat(sprintf("  -> tables/07_indicator_jaccard.csv (%d pairs)\n",
                  nrow(j_df)))

      p_j <- ggplot(j_df,
                    aes(x = rule_label_X, y = rule_label_Y, fill = mean_jaccard)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sprintf("%.2f", mean_jaccard)),
                  size = 2.5) +
        scale_fill_gradient(low = "white", high = "darkgreen",
                            name = "Mean\nJaccard",
                            limits = c(0, 1)) +
        scale_y_discrete(limits = rev) +
        facet_wrap(~ habitat) +
        labs(title = sprintf("Indicator-OTU list overlap (Jaccard) at n_plants = %d",
                             HEADLINE_NPLANTS),
             x = NULL, y = NULL) +
        theme_paper(base_size = 9) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7))
      save_fig(p_j, "07_indicator_jaccard", w = 14, h = 8)
      cat("  -> figures/07_indicator_jaccard.png\n")
    }
  }
}

if (!is.null(indicator_summary)) {
  ind_count <- indicator_summary %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, habitat) %>%
    summarize(med_n_sig_05 = median(n_significant_05, na.rm = TRUE),
              med_n_sig_01 = median(n_significant_01, na.rm = TRUE),
              .groups = "drop")
  save_tab(ind_count, "07_indicator_counts")
}

# =============================================================================
# SECTION 8 - DETECTION CONSISTENCY (rule d only)
# How often is an OTU seen in 1 / 2 / 3 / 4 PCRs of a single root?
# =============================================================================

cat("\n=== SECTION 8: Detection consistency (rule d) ===\n")

if (!is.null(cwr)) {
  cwr_summ <- cwr %>%
    group_by(habitat, n_pcrs_total, bin) %>%
    summarize(mean_n_otus = mean(n_otus, na.rm = TRUE),
              total_n_otus = sum(n_otus, na.rm = TRUE),
              .groups = "drop") %>%
    group_by(habitat, n_pcrs_total) %>%
    mutate(pct = 100 * total_n_otus / sum(total_n_otus)) %>%
    ungroup()
  save_tab(cwr_summ, "08_consistency_within_root")

  p_cwr <- ggplot(cwr_summ,
                  aes(x = factor(bin), y = pct, fill = habitat)) +
    geom_col(position = "dodge") +
    scale_fill_brewer(palette = "Set2") +
    labs(title = "Within-root detection consistency (rule d)",
         subtitle = "Of OTUs detected in a root, % seen in N of 4 PCRs",
         x = "PCR replicates the OTU was detected in",
         y = "% of detected OTUs") +
    theme_paper()
  save_fig(p_cwr, "08_consistency_within_root", w = 9, h = 6)
  cat("  -> figures/08_consistency_within_root.png\n")
}

if (!is.null(ccr)) {
  ccr_summ <- ccr %>%
    group_by(habitat, n_roots_total, bin) %>%
    summarize(total_n_otus = sum(n_otus, na.rm = TRUE), .groups = "drop") %>%
    group_by(habitat, n_roots_total) %>%
    mutate(pct = 100 * total_n_otus / sum(total_n_otus)) %>%
    ungroup()
  save_tab(ccr_summ, "08_consistency_cross_root")

  p_ccr <- ggplot(ccr_summ,
                  aes(x = factor(bin), y = pct, fill = habitat)) +
    geom_col(position = "dodge") +
    scale_fill_brewer(palette = "Set2") +
    labs(title = "Cross-root detection consistency (rule d)",
         subtitle = "Of OTUs detected in a plant, % seen in N of 2 roots",
         x = "Root samples the OTU was detected in",
         y = "% of detected OTUs") +
    theme_paper()
  save_fig(p_ccr, "08_consistency_cross_root", w = 9, h = 6)
  cat("  -> figures/08_consistency_cross_root.png\n")
}

# =============================================================================
# SECTION 9 - SOIL-VS-ROOT CONTRAST
# =============================================================================

cat("\n=== SECTION 9: Soil-vs-root contrast ===\n")

if (!is.null(soil_root_permanova)) {
  sr <- soil_root_permanova %>%
    filter(term == "sample_type", n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling) %>%
    summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              median_R2 = median(R2, na.rm = TRUE),
              .groups = "drop")
  save_tab(sr, "09_soil_root_summary")
  cat("  -> tables/09_soil_root_summary.csv\n")

  p_sr <- ggplot(sr, aes(x = rule_label, y = median_R2, fill = pooling)) +
    geom_col(position = "dodge") +
    scale_fill_brewer(palette = "Set1") +
    labs(title = sprintf("Soil-vs-root R^2 (PERMANOVA) at n_plants = %d",
                         HEADLINE_NPLANTS),
         x = NULL, y = "Median R^2",
         fill = "DADA2 pooling") +
    theme_paper() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p_sr, "09_soil_root_R2", w = 11, h = 6)
  cat("  -> figures/09_soil_root_R2.png\n")
}

# =============================================================================
# SECTION 10 - DROPPED-SAMPLE BOOKKEEPING
# =============================================================================

cat("\n=== SECTION 10: Dropped-sample diagnostics ===\n")

if (!is.null(dropped)) {
  drop_summ <- dropped %>%
    group_by(rule_label, n_plants, pooling, has_soil) %>%
    summarize(mean_input = mean(n_root_input),
              mean_kept  = mean(n_kept),
              mean_dropped = mean(n_dropped),
              pct_dropped = 100 * mean(n_dropped / pmax(1, n_root_input)),
              .groups = "drop")
  save_tab(drop_summ, "10_dropped_summary")

  p_drop <- ggplot(drop_summ,
                   aes(x = n_plants, y = pct_dropped,
                       colour = rule_label,
                       group = interaction(rule_label, pooling, has_soil))) +
    geom_line(linewidth = 0.5) + geom_point(size = 1) +
    facet_wrap(~ pooling + ifelse(has_soil, "with soil", "no soil"),
               ncol = 3) +
    scale_colour_viridis_d(option = "turbo", name = "Design") +
    labs(title = "% of root samples dropped during prep (zero reads after filtering)",
         x = "n_plants per location", y = "% dropped") +
    theme_paper(base_size = 9) +
    theme(legend.text = element_text(size = 6),
          legend.key.height = grid::unit(0.4, "cm"))
  save_fig(p_drop, "10_dropped_pct", w = 14, h = 8)
  cat("  -> figures/10_dropped_pct.png\n")
}

# =============================================================================
# SECTION 11 - NMDS STRESS ACROSS DESIGNS
# =============================================================================

cat("\n=== SECTION 11: NMDS stress diagnostics ===\n")

if (!is.null(nmds_stress)) {
  nmds_summ <- nmds_stress %>%
    group_by(rule_label, n_plants, pooling, has_soil) %>%
    summarize(median_stress = median(stress, na.rm = TRUE),
              q25 = quantile(stress, 0.25, na.rm = TRUE),
              q75 = quantile(stress, 0.75, na.rm = TRUE),
              n = n(), .groups = "drop")
  save_tab(nmds_summ, "11_nmds_stress")

  p_nmds <- ggplot(nmds_summ,
                   aes(x = n_plants, y = median_stress, colour = rule_label,
                       group = rule_label)) +
    geom_hline(yintercept = c(0.1, 0.2), linetype = "dashed",
               colour = "grey60") +
    geom_line(linewidth = 0.5) + geom_point(size = 1) +
    facet_wrap(~ pooling + ifelse(has_soil, "with soil", "no soil"),
               ncol = 3) +
    scale_colour_viridis_d(option = "turbo", name = "Design") +
    labs(title = "NMDS stress (k=2) by design and plant count",
         subtitle = "Dashed lines: 0.1 (good) and 0.2 (acceptable) Kruskal thresholds",
         x = "n_plants per location", y = "Median stress") +
    theme_paper(base_size = 9) +
    theme(legend.text = element_text(size = 6),
          legend.key.height = grid::unit(0.4, "cm"))
  save_fig(p_nmds, "11_nmds_stress", w = 14, h = 8)
  cat("  -> figures/11_nmds_stress.png\n")
}

# =============================================================================
# SECTION 12 - FAMILY x SINGLETON SENSITIVITY
# (Contribution 4: how do the headline conclusions depend on the distance
#  family choice and the singleton-removal toggle?)
# For each ecological hypothesis, compute the detection rate at HEADLINE_NPLANTS
# under all four (family, singletons_removed) combinations.  Then quantify how
# rule rankings and detection rates change across combinations.
# =============================================================================

cat("\n=== SECTION 12: Family x singleton sensitivity ===\n")

# Load the community-level frames WITHOUT primary filtering, for cross-combo
# comparison.
ph_all  <- load_slot_all("permanova_marg_habitat")
ps_all  <- load_slot_all("permanova_marg_site")
pe_all  <- load_slot_all("permanova_marg_elev")
dh_all  <- load_slot_all("dbrda_habitat_site")
de_all  <- load_slot_all("dbrda_elev_site")
mn_all  <- load_slot_all("mantel_elev")

# Build a combined sensitivity table: one row per (hypothesis, family, sing,
# rule, n_plants) with detection rate averaged over inputs.
hypotheses_all <- list(
  list(df = ph_all, terms = "habitat",
       label = "Habitat composition (PERMANOVA)"),
  list(df = ps_all, terms = "site",
       label = "Site composition (PERMANOVA)"),
  list(df = pe_all, terms = "elevation_num",
       label = "Elevation gradient (PERMANOVA)"),
  list(df = dh_all, terms = NULL, label = "Habitat | site (dbRDA)"),
  list(df = de_all, terms = NULL, label = "Elevation | site (dbRDA)"),
  list(df = mn_all, terms = NULL, label = "Mantel: community ~ elevation")
)

build_sens_table <- function(df, term_filter, label) {
  if (is.null(df)) return(NULL)
  if (!"family"             %in% names(df)) return(NULL)
  if (!"singletons_removed" %in% names(df)) return(NULL)
  if (!is.null(term_filter)) df <- df %>% filter(term %in% term_filter)
  if (nrow(df) == 0) return(NULL)
  df %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(family, singletons_removed, rule, rule_label) %>%
    summarize(detection = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              median_R2 = if ("R2" %in% names(df))
                           median(R2, na.rm = TRUE) else NA_real_,
              n_iter    = n(),
              .groups = "drop") %>%
    mutate(hypothesis = label)
}

sens_long <- bind_rows(lapply(hypotheses_all, function(h)
  build_sens_table(h$df, h$terms, h$label)))

if (!is.null(sens_long) && nrow(sens_long) > 0) {
  sens_long$hypothesis <- factor(sens_long$hypothesis,
    levels = vapply(hypotheses_all, `[[`, character(1), "label"))
  sens_long$combo <- with(sens_long, sprintf(
    "%s_sing%s", family, ifelse(singletons_removed, "Y", "N")))
  sens_long$combo <- factor(sens_long$combo,
                            levels = c("rclr_singN","rclr_singY",
                                       "rarefied_singN","rarefied_singY"))
  save_tab(sens_long, "12_sensitivity_detection_long")

  # Wide format: one row per (hypothesis, rule), columns for each combo
  sens_wide <- sens_long %>%
    select(hypothesis, rule, rule_label, combo, detection) %>%
    pivot_wider(names_from = combo, values_from = detection,
                names_prefix = "det_")
  save_tab(sens_wide, "12_sensitivity_detection_wide")

  # Per (hypothesis, rule) "max - min detection across combos" gives a
  # combo-sensitivity score: how much the conclusion changes with the choice.
  sens_summary <- sens_long %>%
    group_by(hypothesis, rule, rule_label) %>%
    summarize(min_detection = min(detection, na.rm = TRUE),
              max_detection = max(detection, na.rm = TRUE),
              range         = max(detection, na.rm = TRUE) -
                              min(detection, na.rm = TRUE),
              .groups = "drop") %>%
    arrange(desc(range))
  save_tab(sens_summary, "12_sensitivity_per_rule_range")

  # Plot: detection rate by combo, faceted by hypothesis, lines = rules
  p_sens <- ggplot(sens_long, aes(x = combo, y = detection,
                                   group = rule_label, colour = rule_label)) +
    geom_line(linewidth = 0.5, alpha = 0.7) +
    geom_point(size = 1.3) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_colour_viridis_d(option = "turbo", name = "Design") +
    facet_wrap(~ hypothesis, ncol = 3) +
    labs(title = sprintf("Detection rate sensitivity to family x singleton choice (n_plants=%d)",
                         HEADLINE_NPLANTS),
         subtitle = "Each line = one design rule across the 4 (family, singleton) combinations",
         x = NULL, y = "Detection rate") +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          legend.text = element_text(size = 6),
          legend.key.height = grid::unit(0.4, "cm"))
  save_fig(p_sens, "12_sensitivity_by_combo", w = 14, h = 8)
  cat("  -> figures/12_sensitivity_by_combo.png\n")

  # Inference matrix per combo (each cell = detection rate)
  inf_mat <- sens_long %>%
    group_by(combo, rule_label, hypothesis) %>%
    summarize(detection = mean(detection, na.rm = TRUE), .groups = "drop")
  p_inf <- ggplot(inf_mat,
                  aes(x = rule_label, y = hypothesis, fill = detection)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * detection)),
              size = 2.4) +
    scale_fill_gradient2(low = "white", mid = "lightgoldenrod",
                         high = "darkred", midpoint = 0.5,
                         limits = c(0, 1),
                         name = "Detection (%)",
                         labels = function(x) sprintf("%.0f", 100 * x)) +
    facet_wrap(~ combo, ncol = 2) +
    labs(title = sprintf("Inference matrix across family x singleton combos (n_plants=%d)",
                         HEADLINE_NPLANTS),
         x = NULL, y = NULL) +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7))
  save_fig(p_inf, "12_inference_matrix_by_combo", w = 16, h = 10)
  cat("  -> figures/12_inference_matrix_by_combo.png\n")
}

# =============================================================================
# SECTION 13 - CENTROID MODEL (Sangulo 4.3, paper formulation)
# distance-to-site-centroid ~ habitat * site, all individual plants.
# Paper found: habitat F=14.7,p<0.001; site F=3.6,p=0.020;
# habitat:site F=1.28,p=0.29 (the parallelism null finding).
# =============================================================================

cat("\n=== SECTION 13: Centroid model (Sangulo 4.3, paper formulation) ===\n")

if (!is.null(centroid_turnover)) {
  # Habitat x site interaction = parallelism test.  LOW p<0.05 rate =
  # MC supports parallelism (consistently fails to reject the null).
  ct_interaction <- centroid_turnover %>%
    filter(term == "habitat:site") %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, family) %>%
    summarize(p_interaction_rejected = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              iterations_supporting_parallelism =
                mean(p >= ALPHA_LEVEL, na.rm = TRUE),
              median_F = median(F_stat, na.rm = TRUE),
              n_iter = n(), .groups = "drop")
  save_tab(ct_interaction, "13_centroid_interaction")
  cat("  -> tables/13_centroid_interaction.csv\n")

  # Habitat main effect.  Paper found F=14.7, p<0.001.
  ct_habitat <- centroid_turnover %>%
    filter(term == "habitat") %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, family) %>%
    summarize(p_habitat_detected = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              median_F = median(F_stat, na.rm = TRUE),
              n_iter = n(), .groups = "drop")
  save_tab(ct_habitat, "13_centroid_habitat_main")
  cat("  -> tables/13_centroid_habitat_main.csv\n")

  # Site main effect.  Paper found F=3.6, p=0.020.
  ct_site <- centroid_turnover %>%
    filter(term == "site") %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, family) %>%
    summarize(p_site_detected = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              median_F = median(F_stat, na.rm = TRUE),
              n_iter = n(), .groups = "drop")
  save_tab(ct_site, "13_centroid_site_main")

  # Combined bar chart for primary family only.
  ct_plot <- bind_rows(
    ct_habitat    %>% rename(detection = p_habitat_detected) %>%
      mutate(test = "Habitat main (paper p<0.001)"),
    ct_site       %>% rename(detection = p_site_detected) %>%
      mutate(test = "Site main (paper p=0.020)"),
    ct_interaction %>% rename(detection = p_interaction_rejected) %>%
      mutate(test = "Interaction REJECTED (paper p=0.29 = parallelism)")
  ) %>%
    filter(is.na(family) | family == PRIMARY_FAMILY)

  p_ct <- ggplot(ct_plot,
                 aes(x = rule_label, y = detection, fill = pooling)) +
    geom_col(position = "dodge") +
    scale_fill_brewer(palette = "Set1") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    facet_wrap(~ test, ncol = 1) +
    labs(title = sprintf("Sangulo 4.3 centroid model (n_plants=%d)",
                         HEADLINE_NPLANTS),
         subtitle = "Low interaction-rejection = MC supports parallelism finding",
         x = NULL, y = "Detection / rejection rate", fill = "DADA2 pooling") +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p_ct, "13_centroid_detection", w = 12, h = 10)
  cat("  -> figures/13_centroid_detection.png\n")
}

# =============================================================================
# SECTION 14 - HILL PARALLELISM (Sangulo 5.3, paper formulation)
# Hill_q ~ habitat * site, q in {0,1,2}.  Paper headline is q=1.
# Paper found TD: habitat F=4.39,p=0.017; habitat:site p=0.21.
# Paper found PD (separate model): habitat p=0.057; habitat:site p=0.31.
# Parallelism = non-significant habitat:site interaction.
# =============================================================================

cat("\n=== SECTION 14: Hill parallelism (Sangulo 5.3, paper formulation) ===\n")

if (!is.null(hill_parallelism)) {
  hp_detect <- hill_parallelism %>%
    filter(term %in% c("habitat", "site", "habitat:site")) %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(q, term, rule_label, pooling, has_soil) %>%
    summarize(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              iterations_above_alpha  = mean(p >= ALPHA_LEVEL, na.rm = TRUE),
              median_F = median(F_stat, na.rm = TRUE),
              n_iter = n(), .groups = "drop") %>%
    mutate(paper_finding = case_when(
      term == "habitat"      & q == "q1" ~ "p=0.017 (TD), p=0.057 (PD)",
      term == "habitat:site"             ~ "p=0.21 (TD), p=0.31 (PD) -- PARALLELISM",
      term == "site"                     ~ "p>0.05 in paper",
      TRUE                               ~ "supplementary"
    ))
  save_tab(hp_detect, "14_hill_parallelism_detection")
  cat("  -> tables/14_hill_parallelism_detection.csv\n")

  # Focused plot on the paper's headline q=1.
  hp_q1 <- hp_detect %>%
    filter(q == "q1") %>%
    mutate(term = factor(term,
                         levels = c("habitat", "site", "habitat:site"),
                         labels = c("Habitat main (paper p=0.017)",
                                    "Site main (paper p>0.05)",
                                    "Interaction REJECTED (paper p=0.21 = parallelism)")))
  p_hp <- ggplot(hp_q1,
                 aes(x = rule_label, y = detection_p_below_alpha, fill = pooling)) +
    geom_col(position = "dodge") +
    scale_fill_brewer(palette = "Set1") +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    facet_wrap(~ term, ncol = 1) +
    labs(title = sprintf("Sangulo 5.3 Hill q=1 parallelism (n_plants=%d)",
                         HEADLINE_NPLANTS),
         subtitle = "Low interaction-rejection = MC supports parallelism finding",
         x = NULL, y = "Detection / rejection rate", fill = "DADA2 pooling") +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p_hp, "14_hill_parallelism_q1", w = 12, h = 10)
  cat("  -> figures/14_hill_parallelism_q1.png\n")
}

# =============================================================================
# SECTION 15 - LINEAGE BETA REGRESSION (Sangulo 6.1, paper formulation)
# Per-ORDER logit(rel_abund) ~ elevation across all samples.
# Paper found Helotiales +10.1%/100m, p=0.016.
# Paper found Sebacinales -10%/100m, p=0.033.
# Eight other abundant orders: non-significant.
# =============================================================================

cat("\n=== SECTION 15: Lineage beta regression (Sangulo 6.1, paper formulation) ===\n")

if (!is.null(lineage_beta_reg)) {
  # Per-order detection rate across rules.
  lin_by_order <- lineage_beta_reg %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, lineage) %>%
    summarize(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              pct_positive_slope = mean(slope > 0, na.rm = TRUE),
              median_slope = median(slope, na.rm = TRUE),
              q25_slope    = quantile(slope, 0.25, na.rm = TRUE),
              q75_slope    = quantile(slope, 0.75, na.rm = TRUE),
              n_iter = n(), .groups = "drop")
  save_tab(lin_by_order, "15_lineage_by_order")
  cat("  -> tables/15_lineage_by_order.csv\n")

  # Headline focus: Helotiales (paper p=0.016, slope +) and Sebacinales
  # (paper p=0.033, slope -).
  helot <- lin_by_order %>%
    filter(grepl("Helotiales", lineage, ignore.case = TRUE))
  sebac <- lin_by_order %>%
    filter(grepl("Sebacinales", lineage, ignore.case = TRUE))
  save_tab(helot, "15_lineage_helotiales")
  save_tab(sebac, "15_lineage_sebacinales")
  cat(sprintf("  -> Helotiales matched %d row(s); Sebacinales matched %d row(s)\n",
              nrow(helot), nrow(sebac)))

  # Heatmap of significant orders across rules (>20% detection).
  top_orders <- lin_by_order %>%
    group_by(lineage) %>%
    summarize(max_detection = max(detection_p_below_alpha, na.rm = TRUE)) %>%
    filter(max_detection > 0.20) %>%
    pull(lineage)

  if (length(top_orders) > 0) {
    p_lin <- ggplot(lin_by_order %>% filter(lineage %in% top_orders),
                    aes(x = rule_label, y = lineage,
                        fill = detection_p_below_alpha)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.0f", 100 * detection_p_below_alpha)),
                size = 2.5) +
      scale_fill_gradient2(low = "white", mid = "lightgoldenrod",
                           high = "darkred", midpoint = 0.5,
                           limits = c(0, 1),
                           name = "Detection (%)",
                           labels = function(x) sprintf("%.0f", 100 * x)) +
      labs(title = sprintf("Sangulo 6.1 per-order elevation regression (n_plants=%d)",
                           HEADLINE_NPLANTS),
           subtitle = sprintf("Orders with >20%% detection in at least one rule (%d shown)",
                              length(top_orders)),
           x = NULL, y = NULL) +
      theme_paper(base_size = 9) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    save_fig(p_lin, "15_lineage_by_order_heatmap",
             w = 12, h = max(6, length(top_orders) * 0.3))
    cat("  -> figures/15_lineage_by_order_heatmap.png\n")
  }
}

# =============================================================================
# SECTION 16 - GLLVM HABITAT ENRICHMENT (Sangulo Fig 4C, paper formulation)
# Negative-binomial GLLVM with log library size offset, habitat as fixed
# effect, random intercepts for site and plant_id, num.lv = 1.  Per-genus
# coefficients for habitatparamo (vs forest) and habitatsubparamo (vs forest)
# with standard errors and Wald-z p-values.
#
# Paper Fig 4C highlights:
#   Strongest paramo enrichment: Acephala, Hyaloscypha, Pezicula (Helotiales).
#   Strongest subparamo enrichment: Meliniomyces, Lachnum, Leohumicola
#     (Helotiales) and Serendipita (Sebacinales).
# =============================================================================

cat("\n=== SECTION 16: GLLVM habitat enrichment (Sangulo Fig 4C) ===\n")

if (!is.null(gllvm_habitat)) {
  # Per-(genus, term) detection rate across rules at HEADLINE_NPLANTS.
  # Direction-aware: detection of POSITIVE significant enrichment vs
  # NEGATIVE significant depletion, plus overall significance.
  gl_detect <- gllvm_habitat %>%
    filter(n_plants == HEADLINE_NPLANTS) %>%
    group_by(rule_label, pooling, has_soil, term, lineage) %>%
    summarize(detection_p_below_alpha = mean(p < ALPHA_LEVEL, na.rm = TRUE),
              detection_pos_sig       = mean(p < ALPHA_LEVEL & estimate > 0, na.rm = TRUE),
              detection_neg_sig       = mean(p < ALPHA_LEVEL & estimate < 0, na.rm = TRUE),
              pct_positive_estimate   = mean(estimate > 0, na.rm = TRUE),
              median_estimate         = median(estimate, na.rm = TRUE),
              q25_estimate            = quantile(estimate, 0.25, na.rm = TRUE),
              q75_estimate            = quantile(estimate, 0.75, na.rm = TRUE),
              n_iter                  = n(),
              .groups = "drop")
  save_tab(gl_detect, "16_gllvm_per_genus")
  cat("  -> tables/16_gllvm_per_genus.csv\n")

  # Headline focus: paper-flagged genera under each habitat contrast.
  # Names match what UNITE / DADA2 typically returns; use grepl to be
  # tolerant to prefix variation (e.g., g__Acephala).
  paramo_genera <- c("Acephala", "Hyaloscypha", "Pezicula")
  subpar_genera <- c("Meliniomyces", "Lachnum", "Leohumicola", "Serendipita")

  paramo_term <- "habitatparamo"     # adjust if factor coding differs
  subpar_term <- "habitatsubparamo"

  gl_paper_paramo <- gl_detect %>%
    filter(term == paramo_term) %>%
    filter(grepl(paste(paramo_genera, collapse = "|"), lineage,
                 ignore.case = TRUE))
  gl_paper_subpar <- gl_detect %>%
    filter(term == subpar_term) %>%
    filter(grepl(paste(subpar_genera, collapse = "|"), lineage,
                 ignore.case = TRUE))
  save_tab(gl_paper_paramo, "16_gllvm_paper_paramo_genera")
  save_tab(gl_paper_subpar, "16_gllvm_paper_subparamo_genera")
  cat(sprintf("  -> paper paramo genera matched: %d row(s); subparamo: %d row(s)\n",
              nrow(gl_paper_paramo), nrow(gl_paper_subpar)))

  # Per-rule summary: number of significantly enriched genera per habitat
  # contrast, with rule comparison.
  gl_rule_summary <- gl_detect %>%
    group_by(rule_label, pooling, has_soil, term) %>%
    summarize(n_genera_tested     = n(),
              n_pos_significant   = sum(detection_pos_sig >= 0.5,
                                        na.rm = TRUE),  # majority-iter sig
              n_neg_significant   = sum(detection_neg_sig >= 0.5,
                                        na.rm = TRUE),
              .groups = "drop")
  save_tab(gl_rule_summary, "16_gllvm_rule_summary")
  cat("  -> tables/16_gllvm_rule_summary.csv\n")

  # Heatmap of detection rate per (genus, rule) for the paper-flagged
  # paramo genera under the paramo term.
  if (nrow(gl_paper_paramo) > 0) {
    p_gl <- ggplot(gl_paper_paramo,
                   aes(x = rule_label, y = lineage,
                       fill = detection_pos_sig)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.0f",
                                    100 * detection_pos_sig)),
                size = 2.5) +
      scale_fill_gradient2(low = "white", mid = "lightgoldenrod",
                           high = "darkgreen", midpoint = 0.5,
                           limits = c(0, 1),
                           name = "Pos-sig detection (%)",
                           labels = function(x) sprintf("%.0f", 100 * x)) +
      labs(title = "Sangulo Fig 4C: paramo-enriched Helotiales genera",
           subtitle = "Detection of positive significant habitatparamo coefficient",
           x = NULL, y = NULL) +
      theme_paper(base_size = 9) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
    save_fig(p_gl, "16_gllvm_paramo_genera", w = 11, h = 4)
    cat("  -> figures/16_gllvm_paramo_genera.png\n")
  }
}

# =============================================================================
# SECTION 20 - Reduced-contrast scenarios + genus-level differential abundance
# =============================================================================
# Reads Processed_data/MonteCarlo_evenLibs_v3/scenarios/scenarios_all.rds
# (produced by Monte_Carlo_scenarios.R) and produces:
#   20_scenario_detection.csv     : detection rate per (rule, scenario, test)
#                                    -- 200-iter stochastic view
#   20_scenario_pointest.csv      : point-estimate significance per
#                                    (rule, scenario, test), aggregated
#                                    across the 6 input pipelines
#   20_genus_da_summary.csv       : n significant genera per (rule, scenario)
#                                    -- both stochastic median and point est.
#   20_genus_da_jaccard.csv       : cross-rule Jaccard on the significant-
#                                    genus set within each scenario (point est)
#   20_scenario_detection.png     : matrix showing how design priorities shift
#                                    across scenarios (rows) and rules (cols)
#   20_genus_da_bars.png          : n significant genera per rule per scenario
#   20_genus_da_jaccard.png       : heatmap of cross-rule genus-set agreement
# =============================================================================

cat("\n=== SECTION 20: Reduced-contrast scenarios + genus DA ===\n")

SCENARIOS_FILE <- file.path(dirname(DIAG_DIR), "scenarios", "scenarios_all.rds")

if (!file.exists(SCENARIOS_FILE)) {
  cat(sprintf("  (missing %s -- run Monte_Carlo_scenarios.R first)\n",
              SCENARIOS_FILE))
} else {
  scen <- readRDS(SCENARIOS_FILE)
  cat(sprintf("  loaded %d rows from %s\n", nrow(scen), SCENARIOS_FILE))

  # Attach rule_label for pretty labels
  scen <- scen %>%
    left_join(rule_design[, c("rule", "rule_label")], by = "rule")

  # Order scenarios consistently
  scen_order <- c("full", "forest_only", "subparamo_only",
                  "dom_only", "nv_only")
  scen$scenario <- factor(scen$scenario,
                          levels = intersect(scen_order,
                                              unique(scen$scenario)))

  # ---- 20a: stochastic detection rate per (rule, scenario, test) ----------
  stoch <- scen %>% filter(!is_point_estimate)
  det <- stoch %>%
    group_by(rule, rule_label, scenario, test) %>%
    summarize(detection = mean(!is.na(p) & p < ALPHA_LEVEL, na.rm = TRUE),
              n_iters   = n(),
              .groups = "drop")
  save_tab(det, "20_scenario_detection")
  cat(sprintf("  -> tables/20_scenario_detection.csv (%d rows)\n", nrow(det)))

  # Matrix figure: scenario x test facets, rule on y-axis, cell = detection
  det$rule_label <- factor(det$rule_label,
                            levels = levels(rule_design$rule_label))
  det$test       <- factor(det$test,
                            levels = c("permanova_habitat", "permanova_site",
                                        "permanova_elev",
                                        "dbrda_habitat_site", "dbrda_elev_site",
                                        "dbrda_elev_habitat",
                                        "betadisper_habitat", "betadisper_site",
                                        "mantel_elev",
                                        "genus_da_habitat", "genus_da_site"))
  p_det <- ggplot(det, aes(x = test, y = rule_label, fill = detection)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * detection)),
              size = 2.5, colour = "black") +
    scale_fill_gradient(low = "white", high = "steelblue",
                        limits = c(0, 1),
                        labels = function(x) sprintf("%.0f%%", 100 * x),
                        name = "Detection\nrate") +
    scale_y_discrete(limits = rev) +
    facet_wrap(~ scenario, ncol = 1, scales = "free_x",
                labeller = label_wrap_gen(width = 40)) +
    labs(title = "Detection rates across reduced-contrast scenarios",
         subtitle = "200-iter stochastic view; grey = test not applicable to scenario",
         x = NULL, y = NULL) +
    theme_paper(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p_det, "20_scenario_detection", w = 12, h = 14)
  cat("  -> figures/20_scenario_detection.png\n")

  # ---- 20b: point-estimate significance fraction across inputs ------------
  pt <- scen %>% filter(is_point_estimate)
  det_pt <- pt %>%
    group_by(rule, rule_label, scenario, test) %>%
    summarize(pt_sig_frac = mean(!is.na(p) & p < ALPHA_LEVEL, na.rm = TRUE),
              pt_median_p = median(p, na.rm = TRUE),
              n_inputs    = n(),
              .groups = "drop")
  save_tab(det_pt, "20_scenario_pointest")
  cat(sprintf("  -> tables/20_scenario_pointest.csv (%d rows)\n",
              nrow(det_pt)))

  # ---- 20c: genus-level DA summary ---------------------------------------
  gen_stoch <- stoch %>%
    filter(test %in% c("genus_da_habitat", "genus_da_site"))
  gen_pt <- pt %>%
    filter(test %in% c("genus_da_habitat", "genus_da_site"))

  if (nrow(gen_stoch) > 0L || nrow(gen_pt) > 0L) {
    gen_summary <- gen_stoch %>%
      group_by(rule, rule_label, scenario, test) %>%
      summarize(stoch_median_n_sig  = median(n_sig_genera, na.rm = TRUE),
                stoch_q25_n_sig     = quantile(n_sig_genera, 0.25, na.rm = TRUE),
                stoch_q75_n_sig     = quantile(n_sig_genera, 0.75, na.rm = TRUE),
                .groups = "drop") %>%
      full_join(
        gen_pt %>%
          group_by(rule, rule_label, scenario, test) %>%
          summarize(pt_median_n_sig  = median(n_sig_genera, na.rm = TRUE),
                    pt_n_inputs      = n(),
                    .groups = "drop"),
        by = c("rule", "rule_label", "scenario", "test"))
    save_tab(gen_summary, "20_genus_da_summary")
    cat(sprintf("  -> tables/20_genus_da_summary.csv (%d rows)\n",
                nrow(gen_summary)))

    # Bar chart: n significant genera per rule per scenario
    if (nrow(gen_summary) > 0L) {
      gen_summary$rule_label <- factor(gen_summary$rule_label,
                                        levels = levels(rule_design$rule_label))
      p_gd <- ggplot(gen_summary,
                     aes(x = rule_label, y = stoch_median_n_sig,
                         fill = test)) +
        geom_col(position = position_dodge(width = 0.9)) +
        geom_errorbar(aes(ymin = stoch_q25_n_sig, ymax = stoch_q75_n_sig),
                      width = 0.3, position = position_dodge(width = 0.9)) +
        geom_point(aes(y = pt_median_n_sig), size = 2, shape = 18,
                   position = position_dodge(width = 0.9),
                   colour = "black", show.legend = FALSE) +
        facet_wrap(~ scenario, scales = "free_y", ncol = 1) +
        labs(title = "Genus-level differential abundance across scenarios",
             subtitle = paste("Bars = median (IQR) n significant genera",
                              "over 200 iterations; diamonds = point estimate"),
             x = NULL, y = "Genera at FDR < 0.05",
             fill = "Test") +
        theme_paper(base_size = 9) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1))
      save_fig(p_gd, "20_genus_da_bars", w = 11, h = 10)
      cat("  -> figures/20_genus_da_bars.png\n")
    }

    # ---- 20d: cross-rule Jaccard on significant-genus set (point est) ----
    # Only for the point estimate (well-defined, single set per rule × input)
    if (nrow(gen_pt) > 0L) {
      jacc_rows <- list()
      for (scen_name in unique(gen_pt$scenario)) {
        for (tst in unique(gen_pt$test[gen_pt$scenario == scen_name])) {
          sub <- gen_pt %>%
            filter(scenario == scen_name, test == tst)
          # For each rule, union significant genera across inputs
          rule_sets <- split(sub$sig_genera_ids, sub$rule)
          rule_sets <- lapply(rule_sets, function(v) {
            unique(unlist(strsplit(paste(v, collapse = ";"), ";")))
          })
          # Empty strings -> character(0)
          rule_sets <- lapply(rule_sets, function(v) v[nzchar(v)])
          rules <- names(rule_sets)
          if (length(rules) < 2L) next
          for (i in seq_along(rules)[-length(rules)]) {
            for (j in (i + 1L):length(rules)) {
              a <- rule_sets[[rules[i]]]
              b <- rule_sets[[rules[j]]]
              union_sz <- length(union(a, b))
              j_val <- if (union_sz == 0L) NA_real_
                       else length(intersect(a, b)) / union_sz
              jacc_rows[[length(jacc_rows) + 1L]] <- data.frame(
                scenario = scen_name, test = tst,
                rule_a = rules[i], rule_b = rules[j],
                jaccard = j_val,
                n_sig_a = length(a), n_sig_b = length(b),
                n_common = length(intersect(a, b)),
                stringsAsFactors = FALSE)
            }
          }
        }
      }
      if (length(jacc_rows) > 0L) {
        jacc <- dplyr::bind_rows(jacc_rows) %>%
          left_join(rule_design[, c("rule", "rule_label")],
                    by = c("rule_a" = "rule")) %>%
          rename(rule_a_label = rule_label) %>%
          left_join(rule_design[, c("rule", "rule_label")],
                    by = c("rule_b" = "rule")) %>%
          rename(rule_b_label = rule_label)
        save_tab(jacc, "20_genus_da_jaccard")
        cat(sprintf("  -> tables/20_genus_da_jaccard.csv (%d pairs)\n",
                    nrow(jacc)))

        # Heatmap (symmetric): make one facet per (scenario, test)
        # Build a symmetric long frame
        jacc_sym <- rbind(
          jacc %>% select(scenario, test,
                          rule_a = rule_a_label, rule_b = rule_b_label,
                          jaccard),
          jacc %>% select(scenario, test,
                          rule_a = rule_b_label, rule_b = rule_a_label,
                          jaccard)
        )
        jacc_sym$rule_a <- factor(jacc_sym$rule_a,
                                   levels = levels(rule_design$rule_label))
        jacc_sym$rule_b <- factor(jacc_sym$rule_b,
                                   levels = levels(rule_design$rule_label))
        p_j <- ggplot(jacc_sym,
                      aes(x = rule_a, y = rule_b, fill = jaccard)) +
          geom_tile(colour = "white") +
          scale_fill_gradient(low = "white", high = "darkgreen",
                              name = "Jaccard",
                              limits = c(0, 1), na.value = "grey90") +
          scale_y_discrete(limits = rev) +
          facet_grid(scenario ~ test,
                      labeller = label_wrap_gen(width = 20)) +
          labs(title = "Cross-rule agreement on FDR-significant genus set",
               subtitle = "Jaccard(sig genera in rule A, sig genera in rule B); union across inputs",
               x = NULL, y = NULL) +
          theme_paper(base_size = 8) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1))
        save_fig(p_j, "20_genus_da_jaccard", w = 14, h = 12)
        cat("  -> figures/20_genus_da_jaccard.png\n")
      }
    }
  } else {
    cat("  (no genus_da rows found in scenarios file)\n")
  }
}

# =============================================================================
# Final report
# =============================================================================

cat("\n=== Done ===\n")
cat(sprintf("Tables  in: %s\n", TAB_DIR))
cat(sprintf("Figures in: %s\n", FIG_DIR))
n_tab <- length(list.files(TAB_DIR, pattern = "\\.csv$"))
n_fig <- length(list.files(FIG_DIR, pattern = "\\.png$"))
cat(sprintf("%d csv tables, %d png figures\n", n_tab, n_fig))
